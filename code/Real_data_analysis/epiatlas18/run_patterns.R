# From the CHMMs root: Rscript code/Real_data_analysis/epiatlas18/run_patterns.R --jobs 6 --cores 8
positive_coverage <- 0.995
uniform_weight <- 0.02
emission_on <- 0.90
emission_off <- 0.01

read_pattern_bins <- function(info) {
  read_one <- function(path) {
    input <- path
    if (endsWith(path, ".gz")) {
      input <- tempfile()
      on.exit(unlink(input), add = TRUE)
      con <- gzfile(path, "rb")
      tryCatch({
        dest <- file(input, "wb")
        tryCatch(repeat {
          chunk <- readBin(con, "raw", 1024L * 1024L)
          if (!length(chunk)) break
          writeBin(chunk, dest)
        }, finally = close(dest))
      }, finally = close(con))
    }
    tab <- withCallingHandlers(data.table::fread(file = input, sep = "\t", skip = 2L,
      header = FALSE, colClasses = "integer", nThread = 1L, showProgress = FALSE),
      warning = function(w) stop(conditionMessage(w), call. = FALSE))
    y <- as.matrix(tab)
    if (!is.integer(y) || !nrow(y) || ncol(y) != length(info$marks) ||
        anyNA(y) || min(y) < 0L || max(y) > 2L) stop("Invalid binary data in ", path)
    colnames(y) <- info$marks
    y
  }
  lapply(info$files, read_one)
}

pattern_initialization <- function(y, coverage = positive_coverage) {
  stopifnot(is.finite(coverage), coverage > 0, coverage <= 1,
            uniform_weight > 0, uniform_weight <= 1,
            emission_off > 0, emission_on > emission_off, emission_on < 1)
  marks <- colnames(y[[1L]])
  stopifnot(length(marks) == 6L)
  # Indices 1:64 label 000000 through 111111; 65 marks an incomplete observation.
  incomplete <- 65L
  counts <- numeric(incomplete)
  pairs <- matrix(0, incomplete, incomplete)
  for (chr in y) {
    n <- nrow(chr)
    id <- integer(n)
    observed <- rep(TRUE, n)
    for (j in seq_along(marks)) {
      bit <- chr[, j]
      observed <- observed & !is.na(bit) & bit != 2L
      id <- 2L * id + bit
    }
    id <- id + 1L
    id[!observed] <- incomplete
    counts <- counts + tabulate(id, nbins = incomplete)
    if (n > 1L) {
      pair_index <- id[-n] + incomplete * (id[-1L] - 1L)
      pairs <- pairs + matrix(tabulate(pair_index, nbins = incomplete^2L), nrow = incomplete)
    }
  }
  positive <- which(counts[2:64] > 0) + 1L
  if (!length(positive)) stop("No fully observed positive bins to initialize a multi-state CHMM.")
  # Ties are resolved by binary pattern in the input mark order.
  ranked <- positive[order(-counts[positive], positive)]
  positive_bins <- sum(counts[ranked])
  k <- which(cumsum(counts[ranked]) >= coverage * positive_bins)[1L]
  selected <- c(1L, ranked[seq_len(k)])
  m <- length(selected)
  transitions <- pairs[selected, selected, drop = FALSE]
  retained <- rowSums(transitions)
  outgoing <- rowSums(pairs[selected, , drop = FALSE])
  A <- transitions / pmax(retained, 1)
  A[retained == 0, ] <- 1 / m
  A <- (1 - uniform_weight) * A + uniform_weight / m

  bits <- vapply(rev(seq_along(marks) - 1L), function(j)
    bitwAnd(bitwShiftR(selected - 1L, j), 1L), integer(m))
  colnames(bits) <- marks
  labels <- apply(bits, 1L, paste0, collapse = "")
  parameter <- lapply(seq_len(m), function(i)
    list(prob = ifelse(bits[i, ] == 1L, emission_on, emission_off)))
  states <- data.frame(state = seq_len(m), pattern = labels, bins = counts[selected],
    outgoing = outgoing, retained = retained, excluded = outgoing - retained,
    excluded_fraction = ifelse(outgoing > 0, (outgoing - retained) / outgoing, NA_real_))
  dimnames(transitions) <- list(labels, labels)
  list(A = A, parameter = parameter, states = states, transitions = transitions,
       target_coverage = coverage, achieved_coverage = sum(counts[selected[-1L]]) / positive_bins,
       positive_bins = positive_bins, incomplete_bins = counts[incomplete], marks = marks)
}

# Delegate cohort membership, input checksums, scheduling, worker locks and summary
# collection to the existing runner. This script also serves as its sample worker.
pattern_batch <- function(args, script, repo) {
  shared <- file.path(dirname(script), "run.R")
  sys.source(shared, envir = environment())
  locked <- identical(args[1L], "--batch-locked")
  if (locked) args <- args[-1L]
  opts <- parse_options(c("--jobs", "6", "--cores", "8", "--results",
                          file.path(repo, "results/epiatlas_patterns_all23"), args), repo)
  dir.create(opts$results, recursive = TRUE, showWarnings = FALSE)
  opts$results <- normalizePath(opts$results, winslash = "/", mustWork = TRUE)
  opts$data <- normalizePath(opts$data, winslash = "/", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  flock <- unname(Sys.which("flock"))
  if (!nzchar(flock)) stop("The batch launcher requires Linux flock.")
  if (locked) {
    method_key <- function(repo) {
      paths <- c(script, shared, sort(list.files(file.path(repo, "code/Functions"),
                                                 "[.]R$", full.names = TRUE), method = "radix"))
      hashes <- vapply(paths, function(f) sha256(readBin(f, "raw", n = file.size(f))), "")
      sha256(paste(c("epiatlas_patterns_all23", chromosomes, unname(hashes)), collapse = "\n"))
    }
    return(run_batch(repo, opts, script, rscript, flock))
  }
  proc <- processx::run(flock, c("-n", "-E", "73", "-F", file.path(opts$results, ".batch.lock"),
                                 rscript, script, "--batch-locked", args),
                        stdout = "", stderr = "2>&1", error_on_status = FALSE)
  if (proc$status == 73L) message("Another batch owns this results directory.")
  proc$status
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(args %in% c("-h", "--help"))) {
    cat("Rscript code/Real_data_analysis/epiatlas18/run_patterns.R [--jobs 6] [--cores 8]\n",
        "  [--sample ID ...] [--data DIR] [--results DIR]\n",
        "Default output: results/epiatlas_patterns_all23\n", sep = "")
    quit(status = 0L)
  }
  if (!identical(args, "--check") && (!length(args) || startsWith(args[1L], "--"))) {
    script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]),
                            winslash = "/", mustWork = TRUE)
    repo <- dirname(dirname(dirname(dirname(script))))
    quit(status = pattern_batch(args, script, repo))
  }

  source("code/Functions/EM_MPLE.R")
  source("code/Functions/Roadmap_preprocessing.R")
  if (identical(args, "--check")) {
    stopifnot(requireNamespace("data.table", quietly = TRUE))
    quit(status = 0L)
  }
  stopifnot(length(args) == 4L)
  input <- args[1L]
  out <- args[2L]
  key <- args[3L]
  cores <- as.integer(args[4L])

  atomic_write <- function(path, writer) {
    tmp <- tempfile(tmpdir = dirname(path))
    on.exit(unlink(tmp))
    writer(tmp)
    if (!file.rename(tmp, path)) stop("Could not publish ", path)
  }
  save_fit <- function(x, path) atomic_write(path, function(tmp) saveRDS(x, tmp))
  write_table <- function(x, path) atomic_write(path, function(tmp)
    write.table(x, tmp, sep = "\t", row.names = FALSE, quote = FALSE))

  info <- .roadmap_headers(input, basename(input))
  expected <- paste0("chr", c(1:22, "X"))
  marks <- c("H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3")
  stopifnot(identical(names(info$files), expected), setequal(info$marks, marks), cores >= 1L)
  keyfile <- file.path(out, "run.key")
  if (file.exists(keyfile)) {
    if (!identical(readLines(keyfile), key)) stop("Input or model code changed. Choose a new --results directory.")
  } else {
    atomic_write(keyfile, function(tmp) writeLines(key, tmp))
  }
  if (file.exists(file.path(out, "summary.tsv"))) quit(status = 0L)

  # Keep original stopping criteria and optimizer. Record the same values they return.
  diag_state <- new.env()
  reset_diag <- function() {
    diag_state$checks <- 0L
    diag_state$change <- NA_real_
    diag_state$last_admm_steps <- NA_integer_
  }
  original_change <- em_relative_change
  em_relative_change <- function(previous, current, penalized = FALSE) {
    value <- original_change(previous, current, penalized)
    diag_state$checks <- diag_state$checks + 1L
    diag_state$change <- value
    value
  }
  original_transition <- mple_transition
  mple_transition <- function(...) {
    res <- original_transition(...)
    diag_state$last_admm_steps <- res$ADMM_step
    res
  }
  diagnostics <- function(tol) list(iterations = diag_state$checks + 1L,
    relative_change = diag_state$change, converged = isTRUE(diag_state$change <= tol),
    last_admm_steps = diag_state$last_admm_steps)

  y <- read_pattern_bins(info)
  stopifnot(identical(names(y), expected))
  init <- pattern_initialization(y)
  m <- nrow(init$A)
  message(sprintf("%s: M=%d, %d positive bins, %.4f%% covered", info$sample, m,
                  init$positive_bins, 100 * init$achieved_coverage))
  save_fit(init, file.path(out, "initialization.rds"))
  write_table(init$states, file.path(out, "initial_patterns.tsv"))
  hmm_file <- file.path(out, sprintf("HMM%d.rds", m))
  if (file.exists(hmm_file)) {
    hmm <- readRDS(hmm_file)
  } else {
    reset_diag()
    # EM_MLE defaults to the stationary distribution of the smoothed initial A.
    hmm <- EM_MLE(y, A = init$A, dist_class = "mvbern", parameter = init$parameter,
                  Estep_parallel_core = cores)
    hmm$observation <- NULL
    hmm$diagnostics <- diagnostics(em_mle_control$tol)
    hmm$BIC <- BICscore(y, hmm$transition, "mvbern", hmm$par, iLH = hmm$LH)
    stopifnot(is.finite(hmm$LH), is.finite(hmm$BIC))
    save_fit(hmm, hmm_file)
  }

  # EM_MPLE owns the lambda order, cutoff, BIC selection and fallback. Cache each
  # completed call, so an interrupted grid can be replayed without refitting it.
  grid <- em_mple_control$lambda_grid
  base_fit_lambda <- em_mple_lambda_fit
  attempts <- list()
  errors <- character()
  em_mple_lambda_fit <- function(..., Lambda, tol) {
    i <- match(Lambda, grid)
    cache <- file.path(out, sprintf("lambda_%02d.rds", i))
    tryCatch({
      if (file.exists(cache)) {
        v <- readRDS(cache)
      } else {
        reset_diag()
        v <- base_fit_lambda(..., Lambda = Lambda, tol = tol, return_y = FALSE)
        v$diagnostics <- diagnostics(tol)
        stopifnot(is.finite(v$BIC), is.finite(v$LH), identical(v$Lambda, Lambda))
        save_fit(v, cache)
      }
      attempts[[as.character(i)]] <<- data.frame(index = i, lambda = Lambda,
        groups = length(cf(v$transition)$index), loglik = v$LH, BIC = v$BIC,
        admitted = abs(v$LH - hmm$LH) <= em_mple_likelihood_cutoff(em_sample_size(y, "mvbern"), m),
        em_converged = v$diagnostics$converged, em_iterations = v$diagnostics$iterations,
        last_admm_steps = v$diagnostics$last_admm_steps)
      v
    }, error = function(e) {
      errors <<- c(errors, sprintf("lambda %d (%g): %s", i, Lambda, conditionMessage(e)))
      stop(e)
    })
  }
  chmm <- EM_MPLE(y, dist_class = "mvbern", initial_hmm = hmm, Estep_parallel_core = cores)
  if (length(attempts)) write_table(do.call(rbind, attempts), file.path(out, "lambda_path.tsv"))
  if (length(errors)) stop("Incomplete lambda path. Rerun after investigating:\n", paste(errors, collapse = "\n"))
  chmm$observation <- NULL
  fallback <- identical(as.numeric(chmm$Lambda), 0)
  groups <- cf(chmm$transition)$index
  g <- length(groups)
  chmm$fit_status <- if (fallback) "hmm_fallback" else if (g < m) "clustered" else "no_fusion"
  save_fit(chmm, file.path(out, sprintf("CHMM%d.rds", m)))

  group_id <- integer(m)
  for (j in seq_along(groups)) group_id[groups[[j]]] <- j
  emissions <- function(model) {
    p <- do.call(rbind, lapply(model$par, "[[", "prob"))
    colnames(p) <- info$marks
    p
  }
  profiles <- data.frame(state = seq_len(m), group = group_id, emissions(chmm))
  write_table(profiles, file.path(out, "groups.tsv"))
  ij <- t(combn(m, 2L))
  distances <- function(a) sqrt(rowSums((a[ij[, 1], , drop = FALSE] - a[ij[, 2], , drop = FALSE])^2))
  write_table(data.frame(i = ij[, 1], j = ij[, 2], hmm_l2 = distances(hmm$transition),
    chmm_l2 = distances(chmm$transition)), file.path(out, "row_distances.tsv"))
  summary <- data.frame(sample = info$sample, status = chmm$fit_status, M = m, groups = g,
    positive_coverage = init$target_coverage, achieved_coverage = init$achieved_coverage,
    lambda = chmm$Lambda, hmm_train_BIC = hmm$BIC, chmm_train_BIC = chmm$BIC,
    train_chromosomes = length(y), train_bins = sum(vapply(y, nrow, integer(1))),
    hmm_train_loglik = hmm$LH, chmm_train_loglik = chmm$LH, hmm_converged = hmm$diagnostics$converged,
    chmm_converged = if (fallback) NA else chmm$diagnostics$converged)
  write_table(summary, file.path(out, "summary.tsv")) # Published last; sample is complete.
}
