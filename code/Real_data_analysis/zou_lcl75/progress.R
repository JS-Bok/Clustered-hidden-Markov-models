# One atomic, replaceable checkpoint per phase in each model directory.
# Replaying the saved step as the loop's first return restores the previous
# objective used in the next relative-change test. It performs no extra update.
monitor_steps <- function(driver,scope,folder,index,control,diag) {
  penalized <- index!=0L
  phase <- if (penalized) "lambda" else "hmm"
  path <- file.path(folder,paste0(phase,"_progress.rds"))
  trace <- file.path(folder,paste0(phase,"_iterations.tsv"))
  cp <- if (file.exists(path)) readRDS(path)
  if (!is.null(cp) && cp$index!=index) {
    if (cp$index>index) stop("A needed earlier fit is missing. Check ",folder)
    cp <- NULL
  }
  history <- if (is.null(cp)) NULL else cp$history
  replay <- !is.null(cp)
  steps <- control$max_step
  if (replay) {
    n <- nrow(history)
    stopifnot(n>=1L,n<=steps,identical(history$iteration,seq_len(n)))
    steps <- if (isTRUE(history$em_ok[n])) 1L else steps-n+1L
    now("Restoring",phase,"index",index,"after iteration",n)
    save_table(history,trace)
  }
  wrap_step <- function(step) {
    force(step)
    function(...) {
      if (replay) {
        replay <<- FALSE
        return(cp$last)
      }
      diag$admm <- NULL
      z <- step(...)
      z$observation <- NULL
      obj <- if (penalized) z$pLH else z$Likelihood
      ll <- if (penalized) z$LH else z$Likelihood
      stopifnot(is.finite(obj),is.finite(ll))
      delta <- if (is.null(history)) NA_real_ else
        em_relative_change(tail(history$objective,1L),obj,penalized=penalized)
      it <- if (is.null(history)) 1L else nrow(history)+1L
      h <- data.frame(index=index,iteration=it,scaled_loglik=ll,objective=obj,
                      relative_change=delta,em_ok=!is.na(delta)&&delta<=control$tol)
      if (penalized) {
        stopifnot(!is.null(diag$admm),diag$admm$admm_steps==z$ADMM_step)
        h <- cbind(h,diag$admm)
      }
      history <<- rbind(history,h)
      v <- list(index=index,history=history,last=z)
      publish(path,function(tmp) saveRDS(v,tmp,compress=FALSE))
      save_table(history,trace)
      now("\nSaved",phase,"index",index,"iteration",it,"EM converged",h$em_ok,
          if (penalized) paste("ADMM",h$admm_steps,"converged",h$admm_ok) else "")
      z
    }
  }
  # Only wrap the nested step function. The EM loop, final refit, cluster
  # construction and convergence test remain those of the repository.
  b <- body(driver)
  step_name <- as.name(if (penalized) "EM_MPLE_step" else "EM_MLE_step")
  at <- which(vapply(as.list(b),function(x)
    is.call(x) && identical(x[[1L]],as.name("<-")) && identical(x[[2L]],step_name),logical(1L)))
  stopifnot(length(at)==1L)
  b[[at]][[3L]] <- as.call(list(as.name("wrap_step"),b[[at]][[3L]]))
  body(driver) <- b
  local_scope <- new.env(parent=scope)
  local_scope$wrap_step <- wrap_step
  environment(driver) <- local_scope
  list(driver=driver,max_step=steps,history=function() history)
}

em_status <- function(v) {
  h <- v$history
  has_admm <- "admm_ok" %in% names(h)
  data.frame(iterations=nrow(h),em_converged=tail(h$em_ok,1L),
             admm_unconverged=if (has_admm) sum(!h$admm_ok) else NA_integer_,
             last_admm_ok=if (has_admm) tail(h$admm_ok,1L) else NA)
}
