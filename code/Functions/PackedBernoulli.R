# Shared input and forward-backward support for fully observed mvbern data.
# Wrap existing pattern dictionaries and IDs for EM_MLE and EM_MPLE.
# Each raw column holds one pattern, low bit first. IDs retain all bins in order.
packed_bernoulli_sequences <- function(sequences, marks) {
  if (!is.list(sequences) || !length(sequences) || length(marks) != 1L ||
      !is.numeric(marks) || !is.finite(marks) || marks < 1 || marks != floor(marks))
    stop("Supply nonempty sequences and a positive integer number of marks.")
  width <- ceiling(marks / 8)
  sizes <- vapply(sequences, function(s) {
    p <- s$patterns
    id <- s$ids
    if (!is.matrix(p) || !is.raw(p) || nrow(p) != width || !ncol(p) ||
        !is.integer(id) || !length(id) || anyNA(id) || min(id) < 1L || max(id) > ncol(p))
      stop("Each packed sequence requires a raw pattern matrix and valid integer IDs.")
    length(id)
  }, integer(1))
  structure(sequences, class = "chmm_packed_bern", marks = as.integer(marks),
            bins = sum(sizes), fb_cache = new.env(parent = emptyenv()))
}

# The input reader and the forward-backward kernel use the same build flags.
em_compile_packed_cpp <- function(..., env) {
  old <- Sys.getenv("PKG_CXXFLAGS")
  on.exit(Sys.setenv(PKG_CXXFLAGS = old))
  avx <- file.exists("/proc/cpuinfo") &&
    any(grepl("\\bavx2\\b", readLines("/proc/cpuinfo", warn = FALSE)))
  Sys.setenv(PKG_CXXFLAGS = paste(old, "-O3 -ffp-contract=off", if (avx) "-mavx2" else ""))
  Rcpp::sourceCpp(..., env = env, embeddedR = FALSE)
}

# Compile once per R process. Native threads share the packed data and are
# never passed to a PSOCK worker. The deterministic reduction is by sequence.
em_packed_backend <- local({
  file <- "code/Functions/PackedBernoulli_FB.cpp"
  cpp <- if (file.exists(file)) paste(readLines(file, warn = FALSE), collapse = "\n")
  run <- NULL
  function() {
    if (is.null(run)) {
      if (is.null(cpp)) stop("Cannot read ", file)
      ns <- new.env(parent = globalenv())
      em_compile_packed_cpp(code = cpp, env = ns)
      run <<- ns$em_packed_fb_cpp
    }
    run
  }
})

# The grid keeps its initial HMM statistics for all lambdas. The input
# retains only the latest evaluation, so EM_MPLE can reuse EM_MLE's final
# evaluation.
em_packed_workers <- function(threads) {
  cache <- new.env(parent = emptyenv())
  cache$threads <- as.integer(threads)
  class(cache) <- c("chmm_packed_workers", "cluster")
  cache
}

# The standard EM cleanup calls parallel::stopCluster(). Native threads
# have already joined when each call returns. Only the fit's cache remains.
stopCluster.chmm_packed_workers <- function(cl) {
  cl$first <- NULL
  invisible(NULL)
}

em_packed_fb <- function(y, A, x, probs, workers = NULL) {
  if (is.null(workers)) workers <- em_packed_workers(1L)
  if (!inherits(workers, "chmm_packed_workers") || !inherits(probs, "chmm_packed_cache") ||
      ncol(probs$prob) != attr(y, "marks")) stop("Invalid packed Bernoulli inputs.")
  cache <- attr(y, "fb_cache")
  # Subset the list to compare the actual sequences without its cache attribute.
  # This shares the underlying matrices and ID vectors until a write occurs.
  key <- list(A = unname(A), pi = as.numeric(x), P = probs$prob,
              threads = workers$threads, sequences = y[seq_along(y)])
  if (identical(key, workers$first$key)) return(workers$first$stats)
  if (identical(key, cache$latest$key)) {
    if (is.null(workers$first)) workers$first <- cache$latest
    return(cache$latest$stats)
  }
  run <- em_packed_backend()
  tm <- system.time(w <- run(y, A, key$P, key$pi, workers$threads))
  n <- attr(y, "bins")
  stopifnot(w$threads == workers$threads, is.finite(w$loglik),
            abs(sum(w$V_sum) - n + length(y)) < .01, abs(sum(w$U) - length(y)) < 1e-5,
            abs(sum(w$occupancy) - n) < .01, all(is.finite(w$mark_counts)))
  cat(sprintf("\nFB: %d threads, %.1f seconds, logLik %.7f, min occupancy %.6g\n",
              w$threads, tm[3L], w$loglik, min(w$occupancy)))
  flush.console()
  cache$latest <- list(key = key, stats = w)
  if (is.null(workers$first)) workers$first <- cache$latest
  w
}
