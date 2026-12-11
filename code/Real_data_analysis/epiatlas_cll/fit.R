# run.sh fit [cores] runs one stacked HMM/CHMM from the repository root.
scripts <- "code/Real_data_analysis/epiatlas_cll"
source(file.path(scripts, "patterns.R"))

publish <- function(path, write) {
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  write(tmp)
  if (!file.rename(tmp, path)) stop("Cannot publish ", path)
}
save_fit <- function(value, path) publish(path, function(f) saveRDS(value, f))
save_table <- function(value, path) publish(path, function(f)
  write.table(value, f, sep = "\t", row.names = FALSE, quote = FALSE))

fit_cll <- function(y, init, cores, out) {
  m <- nrow(init$A)
  hmm_path <- file.path(out, sprintf("HMM%d.rds", m))
  if (file.exists(hmm_path)) {
    message("Loading completed HMM from ", hmm_path)
    hmm <- readRDS(hmm_path)
  } else {
    hmm <- EM_MLE(y, A = init$A, parameter = init$parameter, dist_class = "mvbern",
                  parallel_core = cores)
    hmm$observation <- NULL
    hmm$BIC <- BICscore(y, hmm$transition, "mvbern", hmm$par, iLH = hmm$LH)
    stopifnot(is.finite(hmm$LH), is.finite(hmm$BIC))
    save_fit(hmm, hmm_path)
  }
  # Keep original lambda order, early stopping and BIC choice. Cache completed fits
  # in this run only. Re-raise failed trials that the generic grid normally skips.
  original_lambda_fit <- em_mple_lambda_fit
  grid <- em_mple_control$lambda_grid
  failures <- character()
  attempts <- list()
  em_mple_lambda_fit <- function(..., Lambda, tol) {
    i <- match(Lambda, grid)
    path <- file.path(out, sprintf("lambda_%02d.rds", i))
    tryCatch({
      if (file.exists(path)) {
        v <- readRDS(path)
      } else {
        v <- original_lambda_fit(..., Lambda = Lambda, tol = tol, return_y = FALSE)
        stopifnot(is.finite(v$LH), is.finite(v$BIC), identical(v$Lambda, Lambda))
        save_fit(v, path)
      }
      attempts[[as.character(i)]] <<- data.frame(index = i, lambda = Lambda,
        loglik = v$LH, BIC = v$BIC, groups = length(cf(v$transition)$index),
        admitted = abs(v$LH - hmm$LH) <= em_mple_likelihood_cutoff(sum(lengths_rows), m))
      save_table(do.call(rbind, attempts), file.path(out, "lambda_path.tsv"))
      v
    }, error = function(e) {
      failures <<- c(failures, sprintf("lambda %d: %s", i, conditionMessage(e)))
      stop(e)
    })
  }
  lengths_rows <- vapply(y, nrow, integer(1))
  fit_grid <- EM_MPLE
  environment(fit_grid) <- environment()
  chmm <- fit_grid(y, dist_class = "mvbern", initial_hmm = hmm, parallel_core = cores)
  if (length(failures)) stop(paste(failures, collapse = "\n"))
  chmm$observation <- NULL
  stopifnot(is.finite(chmm$LH), is.finite(chmm$BIC))
  save_fit(chmm, file.path(out, sprintf("CHMM%d.rds", m)))
  groups <- cf(chmm$transition)$index
  group_id <- integer(m)
  for (j in seq_along(groups)) group_id[groups[[j]]] <- j
  probabilities <- do.call(rbind, lapply(chmm$par, "[[", "prob"))
  colnames(probabilities) <- init$features
  save_table(data.frame(state = seq_len(m), group = group_id, probabilities,
                        check.names = FALSE), file.path(out, "groups.tsv"))
  pair <- t(combn(m, 2L))
  l2 <- function(a) sqrt(rowSums((a[pair[,1], , drop=FALSE] - a[pair[,2], , drop=FALSE])^2))
  save_table(data.frame(i=pair[,1], j=pair[,2], hmm_l2=l2(hmm$transition),
                        chmm_l2=l2(chmm$transition)), file.path(out, "row_distances.tsv"))
  status <- if (chmm$Lambda == 0) "hmm_fallback" else if (length(groups) < m) "clustered" else "no_fusion"
  save_table(data.frame(states=m, groups=length(groups), status=status, lambda=chmm$Lambda,
    chromosomes=length(y), bins=sum(lengths_rows), hmm_loglik=hmm$LH, chmm_loglik=chmm$LH,
    hmm_BIC=hmm$BIC, chmm_BIC=chmm$BIC), file.path(out, "summary.tsv"))
}

main <- function(args) {
  if (length(args) != 2L || !args[1] %in% c("init", "fit") || !grepl("^[1-9][0-9]*$", args[2]))
    stop("Usage: bash code/Real_data_analysis/epiatlas_cll/run.sh {init|fit} [cores]")
  cores <- as.integer(args[2])
  out <- "results/epiatlas_cll13"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  cohort_file <- file.path(scripts, "cohort.tsv")
  model_files <- c(cohort_file, file.path(scripts, c("patterns.R", "fit.R")),
                   sort(list.files("code/Functions", "[.]R$", full.names = TRUE), method="radix"))
  signature <- unname(tools::md5sum(model_files))
  stopifnot(!anyNA(signature))
  key <- file.path(out, "run.key")
  if (file.exists(key)) {
    if (!identical(readLines(key), signature)) stop("Code or cohort changed since ", key)
  } else publish(key, function(f) writeLines(signature, f))
  if (args[1] == "fit" && file.exists(file.path(out, "summary.tsv"))) {
    message("Fit already complete: ", out)
    return(invisible(NULL))
  }
  panel <- read.delim(cohort_file, colClasses = "character")
  stopifnot(nrow(panel) == 13L, !anyDuplicated(panel$donor), !anyDuplicated(panel$epigenome),
            identical(panel$epigenome, sort(panel$epigenome, method="radix")))
  features <- unlist(lapply(panel$epigenome, function(s) paste(s, cll_marks, sep="_")), use.names=FALSE)
  keys <- read_cll_keys(panel, Sys.getenv("CLL_DATA_DIR", "data/epiatlas_cll13"))
  init <- cll_initialization(keys, features)
  stopifnot(init$n_positive_seeds == 60L, nrow(init$A) == 61L, init$bins == 15155200,
            init$positive_bins == 3082110, init$positive_run_bins == 192704)
  save_fit(init, file.path(out, "initialization.rds"))
  save_table(init$states, file.path(out, "initial_patterns.tsv"))
  for (name in c("transitions", "A")) {
    mat <- init[[name]]
    colnames(mat) <- paste0("to_", seq_len(ncol(mat)))
    save_table(data.frame(from=seq_len(nrow(mat)), mat), file.path(out, paste0("initial_", name, ".tsv")))
  }
  message(sprintf("M=61 (background + 60); %d/%d positive-run bins (%.4f%%); training bins %d",
                  init$selected_run_bins, init$positive_run_bins,
                  100*init$selected_run_bins/init$positive_run_bins, init$bins))
  if (args[1] == "init") return(invisible(NULL))
  source("code/Functions/EM_MPLE.R", local = .GlobalEnv)
  y <- lapply(keys, unpack_cll, features = features)
  rm(keys)
  gc()
  fit_cll(y, init, cores, out)
}
if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
