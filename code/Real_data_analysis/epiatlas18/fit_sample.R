# One R process fits one epigenome, from the CHMMs repository root.
source("code/Functions/EM_MPLE.R")
source("code/Functions/Roadmap_preprocessing.R")
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--check")) {
  stopifnot(requireNamespace("data.table", quietly = TRUE))
  .roadmap_tools()
  .roadmap_java()
  quit(status = 0L)
}
stopifnot(length(args) == 5L)
input <- args[1L]
out <- args[2L]
key <- args[3L]
cores <- as.integer(args[4L])
held_out <- strsplit(args[5L], ",", fixed = TRUE)[[1L]]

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
stopifnot(identical(names(info$files), expected), setequal(info$marks, marks),
          !anyDuplicated(held_out), length(held_out) > 0L, all(held_out %in% expected),
          length(held_out) < length(expected), cores >= 1L)
keyfile <- file.path(out, "run.key")
if (file.exists(keyfile)) {
  if (!identical(readLines(keyfile), key)) stop("Input, split or code changed. Choose a new --results directory.")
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

train <- setdiff(expected, held_out)
training_inputs <- function() {
  stage <- tempfile("epiatlas-train-")
  if (!dir.create(stage)) stop("Cannot create training input directory.")
  on.exit(unlink(stage, recursive = TRUE))
  f <- normalizePath(info$files[train])
  dest <- file.path(stage, basename(f))
  # tmpdir can be on a separate filesystem from the data.
  if (!all(file.copy(f, dest))) stop("Could not stage training chromosomes.")
  chromhmm_initialize(stage, n_states = 18L, sample = info$sample)
}
init <- training_inputs()
stopifnot(identical(names(init$y), train))
y <- init$y
init$y <- NULL
hmm_file <- file.path(out, "HMM18.rds")
if (file.exists(hmm_file)) {
  hmm <- readRDS(hmm_file)
} else {
  reset_diag()
  hmm <- do.call(EM_MLE, c(list(y = y, Estep_parallel_core = cores), init))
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
      admitted = abs(v$LH - hmm$LH) <= em_mple_likelihood_cutoff(em_sample_size(y, "mvbern"), 18L),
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
chmm$fit_status <- if (fallback) "hmm_fallback" else if (g < 18L) "clustered" else "no_fusion"
save_fit(chmm, file.path(out, "CHMM18.rds"))

# Score each independent held-out chromosome with the stationary initial law.
score_chr <- function(chr) {
  con <- gzfile(info$files[[chr]], "rt")
  on.exit(close(con))
  vals <- scan(con, what = integer(), skip = 2L, quiet = TRUE)
  stopifnot(length(vals) > 0L, length(vals) %% 6L == 0L, all(vals %in% 0:2))
  obs <- matrix(vals, ncol = 6L, byrow = TRUE, dimnames = list(NULL, info$marks))
  score <- function(model) mLHf(list(obs), model$transition, "mvbern", model$par)
  data.frame(chromosome = chr, bins = nrow(obs), hmm_loglik = score(hmm), chmm_loglik = score(chmm))
}
test <- do.call(rbind, lapply(held_out, score_chr))
write_table(test, file.path(out, "validation.tsv"))
group_id <- integer(18L)
for (j in seq_along(groups)) group_id[groups[[j]]] <- j
emissions <- function(model) {
  p <- do.call(rbind, lapply(model$par, "[[", "prob"))
  colnames(p) <- info$marks
  p
}
profiles <- data.frame(state = 1:18, group = group_id, emissions(chmm))
write_table(profiles, file.path(out, "groups.tsv"))
ij <- t(combn(18L, 2L))
distances <- function(a) sqrt(rowSums((a[ij[, 1], , drop = FALSE] - a[ij[, 2], , drop = FALSE])^2))
write_table(data.frame(i = ij[, 1], j = ij[, 2], hmm_l2 = distances(hmm$transition),
  chmm_l2 = distances(chmm$transition)), file.path(out, "row_distances.tsv"))
summary <- data.frame(sample = info$sample, status = chmm$fit_status, groups = g,
  lambda = chmm$Lambda, hmm_train_BIC = hmm$BIC, chmm_train_BIC = chmm$BIC,
  train_bins = sum(vapply(y, nrow, integer(1))), test_bins = sum(test$bins),
  test_chromosomes = paste(held_out, collapse = ","), hmm_test_ll_bin = sum(test$hmm_loglik) / sum(test$bins),
  chmm_test_ll_bin = sum(test$chmm_loglik) / sum(test$bins), hmm_converged = hmm$diagnostics$converged,
  chmm_converged = if (fallback) NA else chmm$diagnostics$converged)
summary$delta_test_ll_bin <- summary$chmm_test_ll_bin - summary$hmm_test_ll_bin
write_table(summary, file.path(out, "summary.tsv")) # Published last; sample is complete.
