prob_matrix <- function(par) unname(do.call(rbind,lapply(par,"[[","prob")))
as_parameter <- function(p) lapply(seq_len(nrow(p)),function(i) list(prob=p[i,]))

# All tracks are observed. The denominator for every mark in a state is the
# same expected occupancy. Keep the old probabilities for zero occupancy.
update_marks <- function(stats,par) {
  p <- prob_matrix(par)
  rows <- stats$occupancy>0
  p[rows,] <- pmin(1,pmax(0,stats$mark_counts[rows,,drop=FALSE]/stats$occupancy[rows]))
  as_parameter(p)
}

check_transition <- function(a) {
  stopifnot(all(is.finite(a)),min(a)>=0,max(abs(rowSums(a)-1))<1e-9)
}

write_result <- function(hmm,chmm,init,folder,nchr,path_table) {
  m <- nrow(init$A)
  save_fit(chmm,file.path(folder,sprintf("CHMM%d.rds",m)))
  groups <- cf(chmm$transition)$index
  index <- integer(m)
  for (j in seq_along(groups)) index[groups[[j]]] <- j
  stopifnot(all(index>0))
  p <- prob_matrix(chmm$par)
  colnames(p) <- init$features
  save_table(data.frame(state=seq_len(m),group=index,p,check.names=FALSE),
             file.path(folder,"groups.tsv"))
  pair <- t(combn(m,2L))
  l2 <- function(a) sqrt(rowSums((a[pair[,1],,drop=FALSE]-a[pair[,2],,drop=FALSE])^2))
  save_table(data.frame(i=pair[,1],j=pair[,2],hmm_l2=l2(hmm$transition),
                        chmm_l2=l2(chmm$transition),emission_l2=l2(p)),
             file.path(folder,"row_distances.tsv"))
  status <- if (chmm$Lambda==0) "hmm_fallback" else if (length(groups)<m) "clustered" else "no_fusion"
  result <- data.frame(states=m,groups=length(groups),status=status,lambda=chmm$Lambda,
                       chromosomes=nchr,bins=init$bins,features=length(init$features),
                       hmm_loglik=hmm$LH,chmm_loglik=chmm$LH,hmm_BIC=hmm$BIC,chmm_BIC=chmm$BIC,
                       hmm_iterations=nrow(hmm$history),hmm_converged=tail(hmm$history$em_ok,1L))
  chosen <- em_status(chmm)
  if (chmm$Lambda==0) chosen[1,] <- NA
  result <- cbind(result,chosen,lambda_attempts=nrow(path_table),admitted=sum(path_table$admitted),
                  total_admm_unconverged=sum(path_table$admm_unconverged))
  if (!result$hmm_converged || !isTRUE(result$em_converged) || result$total_admm_unconverged>0)
    now("WARNING: inspect EM and ADMM convergence in summary.tsv and the saved history.")
  save_table(result,file.path(folder,"summary.tsv"))
  print(result,row.names=FALSE)
  invisible(result)
}

fit_lcl <- function(sequences,init,cores,folder) {
  # y contains one pattern ID per bin, so em_sample_size/BIC use the true n.
  # The E step consumes the full corresponding 225-bit observations.
  y <- lapply(sequences,"[[","ids")
  m <- nrow(init$A)
  n <- em_sample_size(y,"mvbern")
  stopifnot(n==init$bins,cores<=length(y),cores>=1L)
  diag <- new.env(parent=emptyenv())
  grid <- em_mple_control$lambda_grid
  latest <- base_fit <- NULL
  get_w <- function(A,x,P) {
    key <- list(A=unname(A),pi=as.numeric(x),P=P)
    if (identical(key,latest$key)) return(latest$w)
    if (identical(key,base_fit$key)) return(base_fit$w)
    tm <- system.time(w <- lcl_fb(sequences,A,P,key$pi,cores))
    stopifnot(w$threads==cores,is.finite(w$loglik),abs(sum(w$V_sum)-n+length(y))<.01,
              abs(sum(w$U)-length(y))<1e-5,abs(sum(w$occupancy)-n)<.01,
              all(is.finite(w$mark_counts)))
    now(sprintf("\nFB: %d threads, %.1f seconds, logLik %.7f, min occupancy %.6g",
                w$threads,tm[3],w$loglik,min(w$occupancy)))
    latest <<- list(key=key,w=w)
    w
  }
  # Bind only this call's copies of the drivers to the compact data adapter.
  em_estep_cluster <- function(...) NULL
  bern_patterns <- function(y) list(packed=TRUE)
  em_prob_cache <- function(y,x,dist_class,parameter,patterns) list(matrix=prob_matrix(parameter))
  em_expectations <- function(y,A,x,probs,patterns,workers) {
    w <- get_w(A,x,probs$matrix)
    list(start=list(matrix(w$U)),V=w$V_sum,occupancy=w$occupancy,mark_counts=w$mark_counts)
  }
  em_emission_update <- function(y,stats,dist_class,parameter,patterns) update_marks(stats,parameter)
  mLHf <- function(y,A,dist_class,parameter,prob_prev=NULL,x=NULL,parallel_core=1L,workers=NULL) {
    if (is.null(x)) x <- stationary_dist(A)
    get_w(A,x,prob_matrix(parameter))$loglik
  }
  fm <- block_variant(mle_transition)
  fp <- sparse_variant(mple_transition,m,function(v) diag$admm <- v)
  mle_transition <- function(A,U,V_sum,tot_time) {
    tr <- fm(A,U,V_sum,tot_time)
    check_transition(tr)
    tr
  }
  mple_transition <- function(A,U,V_sum,tot_time,Lambda,penalty_type) {
    v <- fp(A,U,V_sum,tot_time,Lambda,penalty_type)
    check_transition(v$transition)
    v
  }
  scope <- environment()
  BICscore <- BICscore
  environment(BICscore) <- scope
  hmm_path <- file.path(folder,sprintf("HMM%d.rds",m))
  if (file.exists(hmm_path)) {
    now("Loading",hmm_path)
    hmm <- readRDS(hmm_path)
  } else {
    mon <- monitor_steps(em_mle_fit,scope,folder,0L,em_mle_control,diag)
    em_mle_fit <- mon$driver
    mle <- EM_MLE
    environment(mle) <- scope
    hmm <- mle(y,A=init$A,parameter=init$parameter,dist_class="mvbern",
               max_step=mon$max_step,parallel_core=cores)
    hmm$observation <- NULL
    hmm$history <- mon$history()
    hmm$BIC <- BICscore(y,hmm$transition,"mvbern",hmm$par,iLH=hmm$LH)
    stopifnot(is.finite(hmm$LH),is.finite(hmm$BIC))
    save_fit(hmm,hmm_path)
  }
  check_transition(hmm$transition)
  # Every lambda starts from the same HMM. Reuse exactly identical statistics.
  invisible(get_w(hmm$transition,stationary_dist(hmm$transition),prob_matrix(hmm$par)))
  base_fit <- latest
  ref <- em_mple_lambda_fit
  force(ref)
  attempts <- list()
  failure <- NULL
  em_mple_lambda_fit <- function(...,Lambda,tol) {
    if (!is.null(failure)) stop(failure)
    i <- match(Lambda,grid)
    path <- file.path(folder,sprintf("lambda_%02d.rds",i))
    tryCatch({
      if (file.exists(path)) {
        now("Loading",path)
        v <- readRDS(path)
      } else {
        now("Fitting lambda",i,"of",length(grid),"value",Lambda)
        progress <- monitor_steps(ref,scope,folder,i,em_mple_control,diag)
        v <- progress$driver(...,Lambda=Lambda,tol=tol,max_step=progress$max_step,return_y=FALSE)
        v$history <- progress$history()
        check_transition(v$transition)
        stopifnot(is.finite(v$LH),is.finite(v$BIC),identical(v$Lambda,Lambda))
        save_fit(v,path)
      }
      trace <- file.path(folder,sprintf("lambda_%02d_iterations.tsv",i))
      if (!file.exists(trace)) save_table(v$history,trace)
      attempts[[as.character(i)]] <<- cbind(data.frame(index=i,lambda=Lambda,loglik=v$LH,
        BIC=v$BIC,groups=length(cf(v$transition)$index),
        admitted=abs(v$LH-hmm$LH)<=em_mple_likelihood_cutoff(n,m)),em_status(v))
      save_table(do.call(rbind,attempts),file.path(folder,"lambda_path.tsv"))
      v
    },error=function(e) {
      failure <<- sprintf("lambda %d: %s",i,conditionMessage(e))
      stop(e)
    })
  }
  # Invoke the original grid, cutoff, refit and BIC selection, including its
  # HMM fallback. Do not let a caught numerical error look like a completed fit.
  grid_fit <- EM_MPLE
  environment(grid_fit) <- scope
  chmm <- grid_fit(y,dist_class="mvbern",initial_hmm=hmm,parallel_core=cores)
  if (!is.null(failure)) stop(failure)
  chmm$observation <- NULL
  stopifnot(is.finite(chmm$LH),is.finite(chmm$BIC),length(attempts)>0L)
  write_result(hmm,chmm,init,folder,length(y),do.call(rbind,attempts))
}
