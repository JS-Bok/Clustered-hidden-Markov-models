cll_marks <- c("H3K4me3", "H3K27ac", "H3K36me3")
cll_chromosomes <- paste0("chr", c(1:22, "X"))
cll_bins <- c(248956422,242193529,198295559,190214555,181538259,170805979,
              159345973,145138636,138394717,133797422,135086622,133275309,
              114364328,107043718,101991189,90338345,83257441,80373285,
              58617616,64444167,46709983,50818468,156040895) %/% 200

# Pack three observed bits per donor as an exact 39-bit base-2 integer in a double.
read_cll_keys <- function(panel, root) {
  read_one <- function(path, sid, chr, n, md5) {
    if (!file.exists(path) || !identical(unname(tools::md5sum(path)), md5))
      stop("Missing or incorrect input; run the downloader: ", path)
    con <- gzfile(path, "rb")
    on.exit(close(con))
    headers <- strsplit(readLines(con, n = 2L, warn = FALSE), "\t", fixed = TRUE)
    stopifnot(identical(headers[[1L]], c(sid, chr)), length(headers[[2L]]) == 6L)
    columns <- match(cll_marks, headers[[2L]])
    stopifnot(!anyNA(columns), !anyDuplicated(headers[[2L]]))
    raw <- readBin(con, "raw", n = 12L * n + 1L)
    stopifnot(length(raw) == 12L * n)
    starts <- seq.int(1L, length(raw), by = 12L)
    key <- integer(n)
    for (j in columns) {
      bit <- as.integer(raw[starts + 2L * (j - 1L)]) - 48L
      stopifnot(all(bit == 0L | bit == 1L))
      key <- 2L * key + bit
    }
    key
  }
  ans <- vector("list", length(cll_chromosomes))
  for (i in seq_along(ans)) {
    chr <- cll_chromosomes[i]
    key <- numeric(cll_bins[i])
    for (j in seq_len(nrow(panel))) {
      sid <- panel$epigenome[j]
      path <- file.path(root, sid, paste0(sid, "_", chr, "_binary.txt.gz"))
      key <- 8 * key + read_one(path, sid, chr, cll_bins[i], panel[[chr]][j])
    }
    ans[[i]] <- key
  }
  setNames(ans, cll_chromosomes)
}

unpack_cll <- function(keys, features) {
  # Using bitwShiftR here would truncate a donor stack to 32 bits.
  bits <- matrix(0L, length(keys), length(features), dimnames = list(NULL, features))
  for (j in rev(seq_along(features))) {
    bits[, j] <- as.integer(keys %% 2)
    keys <- floor(keys / 2)
  }
  stopifnot(all(keys == 0))
  bits
}

cll_initialization <- function(keys, features) {
  runs <- lapply(keys, function(k) {
    r <- rle(k)
    take <- r$values != 0 & r$lengths >= 2L
    data.frame(key = r$values[take], bins = r$lengths[take])
  })
  run <- do.call(rbind, runs)
  unique_key <- sort(unique(run$key))
  freq <- as.numeric(rowsum(run$bins, match(run$key, unique_key), reorder = TRUE))
  ranked <- order(-freq, unique_key, method = "radix")
  k <- which(cumsum(freq[ranked]) * 10 >= 9 * sum(freq))[1L]
  if (!length(k) || is.na(k)) stop("No repeated positive pattern in these chromosomes.")
  chosen <- ranked[seq_len(k)]
  selected <- c(0, unique_key[chosen])
  run_bins <- c(0, freq[chosen]) # state 1 is outside the positive-run denominator
  m <- length(selected)
  transitions <- matrix(0, m, m)
  occurrences <- outgoing <- numeric(m)
  for (chr in keys) {
    state <- match(chr, selected)
    n <- length(state)
    occurrences <- occurrences + tabulate(state, m)
    if (n < 2L) next
    from <- state[-n]
    to <- state[-1L]
    outgoing <- outgoing + tabulate(from, m)
    transitions <- transitions + matrix(tabulate(from + m * (to - 1L), m*m), m)
  }
  retained <- rowSums(transitions)
  A <- transitions / pmax(1, retained)
  A[retained == 0, ] <- 1 / m
  A <- 0.98 * A + 0.02 / m
  bits <- unpack_cll(selected, features)
  states <- data.frame(state = seq_len(m), pattern = apply(bits, 1L, paste0, collapse = ""),
                       positive_run_bins = run_bins, all_occurrences = occurrences,
                       outgoing = outgoing, retained = retained, excluded = outgoing - retained)
  p <- lapply(seq_len(m), function(i) list(prob = ifelse(bits[i, ] == 1L, 0.90, 0.01)))
  stopifnot(max(abs(rowSums(A) - 1)) < 1e-12, all(A > 0), !anyDuplicated(selected))
  list(A = A, parameter = p, states = states, transitions = transitions, features = features,
       positive_run_bins = sum(freq), selected_run_bins = sum(run_bins), n_positive_seeds = k,
       bins = sum(lengths(keys)), positive_bins = sum(vapply(keys, function(x) sum(x > 0), 0.0)))
}
