# In mvbern, each sequence is bins x marks. Columns share the same order.
# 0 and 1 are observed; 2 and NA both mean unobserved.
bern_patterns <- function(y) {
  if (inherits(y, "chmm_packed_bern")) return(y)
  if (!is.list(y)) y <- list(y)
  if (!length(y)) stop("Supply at least one sequence.")
  marks <- NCOL(y[[1L]])
  mark_names <- colnames(y[[1L]])
  encode <- function(obs) {
    obs <- as.matrix(obs)
    if ((!is.numeric(obs) && !is.logical(obs)) || !nrow(obs) ||
        !marks || ncol(obs) != marks || !identical(colnames(obs), mark_names))
      stop("mvbern sequences require nonempty matrices with matching mark columns.")
    # Up to 30 ternary digits are exact in a double. Join chunks for wider panels.
    chunks <- lapply(seq.int(1L, marks, by = 30L), function(first) {
      key <- numeric(nrow(obs))
      for (j in seq.int(first, min(marks, first + 29L))) {
        v <- obs[, j]
        v[is.na(v)] <- 2L
        if (any(v != 0 & v != 1 & v != 2)) stop("mvbern values must be 0, 1, 2 or NA.")
        key <- 3 * key + v
      }
      key
    })
    key <- if (length(chunks) == 1L) chunks[[1L]] else
      do.call(paste, c(lapply(chunks, function(k) sprintf("%.0f", k)), sep = "/"))
    first <- !duplicated(key)
    list(keys = key[first], rows = obs[first, , drop = FALSE], id = match(key, key[first]))
  }
  local <- lapply(y, encode)
  keys <- unlist(lapply(local, "[[", "keys"), use.names = FALSE)
  patterns <- do.call(rbind, lapply(local, "[[", "rows"))[!duplicated(keys), , drop = FALSE]
  patterns[is.na(patterns)] <- 2L
  keys <- unique(keys)
  ids <- lapply(local, function(s) match(s$keys, keys)[s$id])
  list(ids = ids, one = (patterns == 1) * 1, observed = (patterns != 2) * 1)
}

bern_initial <- function(patterns, m) {
  if (inherits(patterns, "chmm_packed_bern"))
    stop("Supply initial emission probabilities for packed Bernoulli sequences.")
  counts <- Reduce("+", lapply(patterns$ids, tabulate, nbins = nrow(patterns$one)))
  observed <- drop(crossprod(counts, patterns$observed))
  baseline <- (drop(crossprod(counts, patterns$one)) + .5) / (observed + 1)
  # Deterministic, interior starting values. Frequent patterns provide state profiles.
  anchors <- rep(order(counts, decreasing = TRUE), length.out = m)
  lapply(seq_len(m), function(i) {
    k <- anchors[i]
    profile <- ifelse(patterns$observed[k, ] == 1, patterns$one[k, ], baseline)
    weight <- .25 + .5 * i / (m + 1)
    list(prob = (1 - weight) * baseline + weight * profile)
  })
}

em_bern_probabilities <- function(parameter, d) {
  do.call(rbind, lapply(parameter, function(s) {
    p <- s$prob
    if (!is.numeric(p) || length(p) != d || any(!is.finite(p) | p < 0 | p > 1))
      stop("Each mvbern state needs one probability in [0, 1] per mark.")
    p
  }))
}

bern_log_table <- function(patterns, parameter) {
  prob <- em_bern_probabilities(parameter, ncol(patterns$one))
  zero <- patterns$observed - patterns$one
  yes <- log(prob)
  no <- log1p(-prob)
  yes[prob == 0] <- 0
  no[prob == 1] <- 0
  out <- tcrossprod(yes, patterns$one) + tcrossprod(no, zero)
  for (i in which(rowSums(prob == 0 | prob == 1) > 0)) {
    impossible <- rowSums(patterns$one[, prob[i, ] == 0, drop = FALSE]) > 0 |
                  rowSums(zero[, prob[i, ] == 1, drop = FALSE]) > 0
    out[i, impossible] <- -Inf
  }
  out
}

em_sample_size <- function(y, dist_class) {
  if (inherits(y, "chmm_packed_bern")) return(attr(y, "bins"))
  if (!is.list(y)) y <- list(y)
  if (dist_class %in% c("mvnorm", "mvbern")) sum(vapply(y, NROW, integer(1)))
  else sum(lengths(y))
}

em_prob_cache <- function(y, x, dist_class, parameter, patterns = NULL) {
  if (dist_class != "mvbern") return(lapply(y, em_prob_mat, x = x,
                                           dist_class = dist_class, parameter = parameter))
  if (is.null(patterns)) patterns <- bern_patterns(y)
  if (inherits(patterns, "chmm_packed_bern")) {
    prob <- em_bern_probabilities(parameter, attr(patterns, "marks"))
    return(structure(list(prob = unname(prob)), class = "chmm_packed_cache"))
  }
  logs <- bern_log_table(patterns, parameter)
  shift <- apply(logs, 2L, max)
  shift[!is.finite(shift)] <- 0
  centered <- sweep(logs, 2L, shift, "-")
  structure(list(value = exp(centered), shift = shift, ids = patterns$ids,
                 log_value = centered), class = "chmm_bern_cache")
}

# Log-domain fallback for underflow or an impossible path, including exact
# Bernoulli endpoints. Normal sequences use the scaled block calculation below.
em_log_fb <- function(A, x, log_em, id, expectations) {
  lse <- function(z) {
    peak <- max(z)
    if (peak == -Inf) return(-Inf)
    peak + log(sum(exp(z - peak)))
  }
  n <- length(id)
  k <- nrow(A)
  log_A <- log(A)
  f <- log(x) + log_em[, id[1L]]
  if (expectations) forward <- matrix(0, k, n)
  ll <- 0
  for (t in seq_len(n)) {
    if (t > 1L) f <- apply(log_A + f, 2L, lse) + log_em[, id[t]]
    scale <- lse(f)
    if (scale == -Inf) {
      if (expectations) stop("The sequence has zero probability under the current parameters.")
      return(list(ll = -Inf))
    }
    ll <- ll + scale
    f <- f - scale
    if (expectations) forward[, t] <- f
  }
  if (!expectations) return(list(ll = ll))
  gamma <- matrix(0, k, n)
  gamma[, n] <- exp(f)
  V <- matrix(0, k, k)
  b <- numeric(k)
  for (t in rev(seq_len(n - 1L))) {
    v <- log_em[, id[t+1L]] + b
    joint <- sweep(log_A, 2L, v, "+") + forward[, t]
    xi <- exp(joint - lse(joint))
    V <- V + xi
    gamma[, t] <- rowSums(xi)
    b <- apply(sweep(log_A, 2L, v, "+"), 1L, lse)
    b <- b - max(b)
  }
  list(ll = ll, U = gamma, V = V)
}

# Build only when a centred log-emission table is used. The R fallback keeps
# standalone use possible when the compiler or native module is unavailable.
em_fb_backend <- local({
  # Pass the source text to Rcpp so the build only uses temporary paths,
  # even when the repository path cannot be represented in the current locale.
  file <- "code/Functions/EM_FB.cpp"
  cpp <- if (file.exists(file)) paste(readLines(file, warn = FALSE), collapse = "\n")
  backend <- NULL
  function() {
    if (is.null(backend)) {
      backend <<- tryCatch({
        ns <- new.env(parent = globalenv())
        if (is.null(cpp)) stop("Cannot read ", file)
        info <- Rcpp::sourceCpp(code = cpp, env = ns, embeddedR = FALSE)
        script <- file.path(info$buildDirectory, paste0(basename(info$cppSourcePath), ".R"))
        stopifnot(is.function(ns$em_fb_hybrid_cpp), file.exists(script))
        list(run = ns$em_fb_hybrid_cpp, script = script, lib = dirname(find.package("Rcpp")))
      }, error = function(e) {
        warning("Using the R forward-backward implementation: ", conditionMessage(e))
        list(run = NULL)
      })
    }
    backend
  }
})

# PSOCK processes cannot share native pointers. Load the master's compiled
# library via the generated Rcpp binding, once per local worker, without a build.
em_fb_worker <- function(script, lib) {
  ns <- new.env(parent = globalenv())
  if (!is.null(script)) {
    loadNamespace("Rcpp", lib.loc = lib)
    sys.source(script, envir = ns)
    stopifnot(is.function(ns$em_fb_hybrid_cpp))
  }
  # Even a function sourced in a private environment may carry a serialized
  # (invalid) native pointer. Always pick up the worker's own binding instead.
  assign(".chmm_worker_fb", list(run = ns$em_fb_hybrid_cpp), envir = globalenv())
  NULL
}

# One sequence. Each column of E is an emission profile, indexed by id.
# Only the forward lattice and the posterior need sequence-length storage.
em_sequence_fb <- function(A, x, E, id, expectations, log_E = NULL, block = 1024L) {
  x <- as.numeric(x)
  n <- length(id)
  k <- length(x)
  if (!n || nrow(E) != k || k != nrow(A)) stop("Inconsistent sequence or state dimensions.")
  log_fallback <- function() em_log_fb(A, x, if (is.null(log_E)) log(E) else log_E, id, expectations)
  if (!is.null(log_E)) {
    backend <- get0(".chmm_worker_fb", envir = globalenv(), inherits = FALSE)
    if (is.null(backend)) backend <- em_fb_backend()
    if (!is.null(backend$run)) return(backend$run(A, x, E, id, expectations, log_E, block))
    # Do not switch a sequence to log space for patterns it never visits.
    used <- unique(id)
    if (any(is.finite(log_E[, used, drop = FALSE]) &
            E[, used, drop = FALSE] < sqrt(.Machine$double.xmin))) return(log_fallback())
  }
  At <- t(A)
  f <- x * E[, id[1L]]
  if (expectations) forward <- matrix(0, k, n)
  ll <- 0
  for (t in seq_len(n)) {
    if (t > 1L) f <- drop(At %*% f) * E[, id[t]]
    total <- sum(f)
    if (!is.finite(total) || total < .Machine$double.xmin) return(log_fallback())
    f <- f / total
    ll <- ll + log(total)
    if (expectations) forward[, t] <- f
  }
  if (!expectations) return(list(ll = ll))
  gamma <- matrix(0, k, n)
  gamma[, n] <- f
  V <- matrix(0, k, k)
  b <- rep(1, k)
  end <- n - 1L
  while (end > 0L) {
    positions <- seq.int(max(1L, end - block + 1L), end)
    right <- matrix(0, k, length(positions))
    for (j in rev(seq_along(positions))) {
      t <- positions[j]
      v <- E[, id[t+1L]] * b
      max_v <- max(v)
      if (max_v < .Machine$double.xmin) return(log_fallback())
      v <- v / max_v
      back <- drop(A %*% v)
      joint <- forward[, t] * back
      scale <- sum(joint)
      if (scale < .Machine$double.xmin) return(log_fallback())
      gamma[, t] <- joint / scale
      right[, j] <- v / scale
      b <- back / max(back)
    }
    # xi_t(i,j) = A(i,j) * forward(i,t) * right(j,t).
    # Applying A before summing blocks also limits the crossproduct's range.
    piece <- tcrossprod(forward[, positions, drop = FALSE], right)
    if (any(!is.finite(piece))) return(log_fallback())
    V <- V + A * piece
    end <- positions[1L] - 1L
  }
  list(ll = ll, U = gamma, V = V)
}

# A fit owns its workers for all EM iterations (and all lambdas in a grid).
em_estep_cluster <- function(Estep_parallel_core, y, dist_class = NULL) {
  cores <- Estep_parallel_core
  if (!is.numeric(cores) || length(cores) != 1L || !is.null(dim(cores)) ||
      !is.finite(cores) || cores < 1 || cores != floor(cores) || cores > .Machine$integer.max)
    stop("parallel_core (Estep_parallel_core) must be a positive integer.")
  n <- min(cores, if (is.list(y)) length(y) else 1L)
  if (inherits(y, "chmm_packed_bern")) {
    if (!identical(dist_class, "mvbern")) stop("Packed data require dist_class = 'mvbern'.")
    return(em_packed_workers(n))
  }
  if (n <= 1L) return(NULL)
  workers <- parallel::makePSOCKcluster(n, rscript_args = "--vanilla")
  initialized <- FALSE
  on.exit(if (!initialized) parallel::stopCluster(workers))
  exports <- c("em_sequence_fb", "em_log_fb")
  if (!is.null(dist_class) && dist_class != "mvbern")
    exports <- c(exports, "LHf", "Log_f_algorithm", "logsum", "em_prob_mat", "mvnorm_inv", "inv_svd")
  parallel::clusterExport(workers, exports, envir = environment(em_estep_cluster))
  if (is.null(dist_class) || dist_class == "mvbern") {
    backend <- em_fb_backend()
    parallel::clusterCall(workers, em_fb_worker, backend$script, backend$lib)
  }
  initialized <- TRUE
  workers
}

em_sequence_expectation <- function(input, A, prior, emission, log_emission) {
  if (is.null(emission)) {
    fb <- em_sequence_fb(A, prior, input, seq_len(ncol(input)), TRUE)
    return(list(V = fb$V, start = fb$U[, 1L], posterior = fb$U))
  }
  # For Bernoulli observations transfer only the sums for patterns seen here.
  fb <- em_sequence_fb(A, prior, emission, input, TRUE, log_emission)
  list(V = fb$V, start = fb$U[, 1L], at = unique(input),
       weights = rowsum(t(fb$U), input, reorder = FALSE))
}

em_expectations <- function(y, A, x, probs, patterns = NULL, workers = NULL) {
  if (inherits(y, "chmm_packed_bern")) {
    fb <- em_packed_fb(y, A, x, probs, workers)
    return(list(V = fb$V_sum, start = list(matrix(fb$U)), mark_counts = fb$mark_counts,
                occupancy = fb$occupancy))
  }
  k <- nrow(A)
  V <- matrix(0, k, k)
  start <- numeric(k)
  if (is.null(patterns)) {
    posterior <- vector("list", length(y))
    inputs <- probs
    emission <- log_emission <- NULL
  } else {
    pattern_weight <- matrix(0, nrow(patterns$one), k)
    inputs <- patterns$ids
    emission <- probs$value
    log_emission <- probs$log_value
  }
  if (!is.null(workers)) {
    # Assign the longest remaining sequence to the least-loaded worker. Each
    # worker receives its own sequences and one copy of the shared parameters.
    sizes <- if (is.null(patterns)) vapply(inputs, ncol, integer(1)) else lengths(inputs)
    load <- numeric(length(workers))
    group <- integer(length(inputs))
    for (s in order(sizes, decreasing = TRUE)) {
      w <- which.min(load)
      group[s] <- w
      load[w] <- load[w] + sizes[s]
    }
    by_worker <- split(seq_along(inputs), group)
    chunks <- parallel::clusterApply(workers, lapply(by_worker, function(i) inputs[i]),
                                     base::lapply, FUN = em_sequence_expectation, A = A,
                                     prior = x, emission = emission, log_emission = log_emission)
    results <- vector("list", length(inputs))
    indices <- unlist(by_worker, use.names = FALSE)
    results[indices] <- unlist(chunks, recursive = FALSE, use.names = FALSE)
  }
  # Accumulate in input order on both paths. Serial fits stream one sequence at a time.
  for (s in seq_along(y)) {
    result <- if (is.null(workers)) {
      em_sequence_expectation(inputs[[s]], A, x, emission, log_emission)
    } else results[[s]]
    if (is.null(patterns)) {
      posterior[[s]] <- result$posterior
    } else {
      at <- result$at
      pattern_weight[at, ] <- pattern_weight[at, , drop = FALSE] + result$weights
    }
    V <- V + result$V
    start <- start + result$start
  }
  list(V = V, start = list(matrix(start)), posterior = if (is.null(patterns)) posterior,
       pattern_weight = if (!is.null(patterns)) pattern_weight)
}

em_emission_update <- function(y, stats, dist_class, parameter, patterns) {
  if (dist_class == "mvbern") {
    if (inherits(patterns, "chmm_packed_bern")) {
      # Packed inputs have no missing marks, so all denominators are the occupancy.
      ones <- stats$mark_counts
      observed <- matrix(stats$occupancy, nrow(ones), ncol(ones))
    } else {
      ones <- crossprod(stats$pattern_weight, patterns$one)
      observed <- crossprod(stats$pattern_weight, patterns$observed)
    }
    return(lapply(seq_along(parameter), function(i) {
      p <- parameter[[i]]$prob
      keep <- observed[i, ] > 0
      p[keep] <- pmin(1, pmax(0, ones[i, keep] / observed[i, keep]))
      list(prob = p)
    }))
  }
  data <- if (dist_class == "mvnorm") lapply(y, as.matrix) else lapply(y, as.numeric)
  lapply(seq_along(parameter), function(i) {
    w <- lapply(stats$posterior, function(u) u[i, ])
    mass <- sum(vapply(w, sum, numeric(1)))
    if (mass == 0) return(parameter[[i]])
    if (dist_class == "mvnorm") {
      mu <- Reduce("+", Map(function(a, b) crossprod(a, b), data, w)) / mass
      sigma <- Reduce("+", Map(function(a, b) {
        centered <- sweep(a, 2L, as.numeric(mu), "-")
        crossprod(centered, centered * b)
      }, data, w)) / mass
      return(list(mean = mu, sigma = sigma))
    }
    mu <- sum(mapply(function(a,b) sum(a * b), data, w)) / mass
    if (dist_class == "pois") return(list(mean = mu))
    variance <- sum(mapply(function(a,b) sum((a - mu)^2 * b), data, w)) / mass
    list(mean = mu, sd = sqrt(variance))
  })
}
