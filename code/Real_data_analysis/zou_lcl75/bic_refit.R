# LCL sensitivity run. Keep the files hashed by both original sweeps unchanged.
# Use "bash code/Real_data_analysis/zou_lcl75/bic.sh chmm-refit start".
newton_floor <- 1e-10
em_tol <- 1e-6

# The shared function hard-codes the active set. Change just this assignment in
# a private copy. Do not replace other 1e-6 constants (notably ADMM tolerances).
refit_transition <- function() {
  hits <- 0L
  replace_active <- function(x) {
    if (identical(x, quote(Update_ind <- which(A_vec > 1e-6)))) {
      hits <<- hits + 1L
      return(substitute(Update_ind <- which(A_vec > cutoff), list(cutoff=newton_floor)))
    }
    if (is.call(x)) as.call(lapply(x, replace_active)) else x
  }
  update <- mple_transition
  expr <- replace_active(body(update))
  if (hits != 1L) stop("Unexpected Newton active set in EM_Transition.R. Check the shared code.")
  # Test the actual final residuals, including when ADMM stops on step 100.
  body(update) <- bquote({
    value <- .(expr)
    record_admm(ADMM_step, er < e1_pri && es < e1_dual, er/e1_pri, es/e1_dual)
    value
  })
  update
}

# EM_MPLE still runs the original grid, early stop and BIC selection. The local
# bindings record diagnostics without changing the estimates or ranking.
refit_grid <- function(y, dist_class, initial_hmm, parallel_core, folder, update) {
  grid <- EM_MPLE
  one <- em_mple_lambda_fit
  scope <- new.env(parent=environment(grid))
  environment(grid) <- environment(one) <- environment(update) <- scope
  scope$mple_transition <- update
  trace <- list()
  scope$em_mple_lambda_fit <- function(..., Lambda, tol) {
    steps <- integer()
    ok <- logical()
    worst_primal <- worst_dual <- 0
    change <- NA_real_
    scope$record_admm <- function(n, converged, primal, dual) {
      steps <<- c(steps,n)
      ok <<- c(ok,converged)
      worst_primal <<- max(worst_primal,primal)
      worst_dual <<- max(worst_dual,dual)
    }
    scope$em_relative_change <- function(...) {
      change <<- em_relative_change(...)
      change
    }
    res <- tryCatch(one(..., Lambda=Lambda, tol=tol), error=identity)
    failed <- inherits(res,"error")
    trace[[length(trace)+1L]] <<- data.frame(
      lambda=Lambda, EM=length(steps), relative_change=change,
      em_converged=if (failed) NA else change<=tol,
      admm_max=if (length(steps)) max(steps) else NA_integer_,
      admm_at_cap=sum(steps==100L), admm_unconverged=sum(!ok),
      worst_primal_ratio=worst_primal, worst_dual_ratio=worst_dual,
      BIC=if (failed) NA_real_ else res$BIC,
      error=if (failed) gsub("[\t\r\n]+"," ",conditionMessage(res)) else "")
    if (failed) {
      now("Lambda",Lambda,"failed:",conditionMessage(res))
      stop(res)  # Preserve the shared grid's error handling.
    }
    now("Lambda",Lambda,"EM",length(steps),"relative change",change,
        "ADMM unconverged",sum(!ok),"of",length(steps))
    res
  }
  fit <- grid(y,dist_class=dist_class,initial_hmm=initial_hmm,
              parallel_core=parallel_core,tol=em_tol)
  log <- do.call(rbind,trace)
  stopifnot(nrow(log)>0L, identical(log$lambda,em_mple_control$lambda_grid[seq_len(nrow(log))]))
  log$selected <- log$lambda == fit$Lambda
  em_save_table(log,file.path(folder,"lambda.tsv"))
  if (all(is.na(log$BIC))) stop("Every lambda failed. Inspect lambda.tsv before retrying.")
  stopifnot(sum(log$selected)==as.integer(fit$Lambda>0),
            all(log$EM[log$selected]>=2L),all(is.finite(log$relative_change[log$selected])))
  fit$lambda_trace <- log
  fit
}

refit_main <- function(args) {
  # Source the existing driver in its own environment. Its load_chmm() loads
  # the unmodified project functions, and all the original checks still run.
  driver <- new.env(parent=globalenv())
  source("code/Real_data_analysis/zou_lcl75/bic_chmm.R",local=driver)
  driver$out_dir <- "results/zou_lcl75_chmm_bic_n10_e6"
  original_key <- driver$check_chmm_key
  driver$check_chmm_key <- function(mode) {
    stopifnot(em_mple_control$max_step==30L, em_mple_control$tol==1e-5,
              identical(em_mple_control$lambda_grid,2^seq(-7.9,-2,0.1)))
    update <- refit_transition()
    driver$EM_MPLE <- function(y,dist_class,initial_hmm,parallel_core) {
      folder <- file.path(driver$out_dir,paste0("M",nrow(initial_hmm$transition)))
      refit_grid(y,dist_class,initial_hmm,parallel_core,folder,update)
    }
    now("CHMM refit: Newton >",newton_floor,"EM tolerance",em_tol,
        "EM max 30, ADMM max 100, original 60 lambdas and early stop.")
    key <- file.path(driver$out_dir,"refit.key")
    digest <- unname(tools::md5sum(file.path(here,"bic_refit.R")))
    stopifnot(!is.na(digest))
    expected <- c(paste("script",digest),paste("newton_floor",newton_floor),paste("em_tol",em_tol))
    if (file.exists(key)) {
      if (!identical(readLines(key),expected)) stop("Different refit settings or code. No overwrite.")
    } else if (mode=="fit" || length(list.files(driver$out_dir,pattern="^M[0-9]+$"))) {
      stop("Missing refit.key. Existing refits left intact.")
    }
    original_key(mode)
    if (mode=="prepare" && !file.exists(key)) em_publish(key,function(f) writeLines(expected,f))
  }
  driver$chmm_main(args)
}

if (sys.nframe()==0L) refit_main(commandArgs(trailingOnly=TRUE))
