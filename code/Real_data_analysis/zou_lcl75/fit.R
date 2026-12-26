write_result <- function(hmm,chmm,init,folder,nchr) {
  m <- nrow(init$A)
  em_save_fit(chmm,file.path(folder,sprintf("CHMM%d.rds",m)))
  groups <- cf(chmm$transition)$index
  index <- integer(m)
  for (j in seq_along(groups)) index[groups[[j]]] <- j
  stopifnot(all(index>0))
  p <- em_bern_probabilities(chmm$par, length(init$features))
  colnames(p) <- init$features
  em_save_table(data.frame(state=seq_len(m),group=index,p,check.names=FALSE),
             file.path(folder,"groups.tsv"))
  pair <- t(combn(m,2L))
  l2 <- function(a) sqrt(rowSums((a[pair[,1],,drop=FALSE]-a[pair[,2],,drop=FALSE])^2))
  em_save_table(data.frame(i=pair[,1],j=pair[,2],hmm_l2=l2(hmm$transition),
                        chmm_l2=l2(chmm$transition),emission_l2=l2(p)),
             file.path(folder,"row_distances.tsv"))
  status <- if (chmm$Lambda==0) "hmm_fallback" else if (length(groups)<m) "clustered" else "no_fusion"
  result <- data.frame(states=m,groups=length(groups),status=status,lambda=chmm$Lambda,
                       chromosomes=nchr,bins=init$bins,features=length(init$features),
                       hmm_loglik=hmm$LH,chmm_loglik=chmm$LH,hmm_BIC=hmm$BIC,chmm_BIC=chmm$BIC)
  em_save_table(result,file.path(folder,"summary.tsv"))
  print(result,row.names=FALSE)
  invisible(result)
}

# Only data layout, initialization and result export are specific to LCL.
fit_lcl <- function(sequences,init,cores,folder) {
  y <- packed_bernoulli_sequences(sequences, length(init$features))
  m <- nrow(init$A)
  stopifnot(em_sample_size(y,"mvbern")==init$bins, cores<=length(y), cores>=1L)
  hmm_path <- file.path(folder,sprintf("HMM%d.rds",m))
  saved <- file.exists(hmm_path)
  if (saved) {
    now("Loading",hmm_path)
    hmm <- readRDS(hmm_path)
  } else {
    hmm <- EM_MLE(y, A=init$A, parameter=init$parameter, dist_class="mvbern",
                  parallel_core=cores)
    hmm$observation <- NULL
    hmm$BIC <- BICscore(y,hmm$transition,"mvbern",hmm$par,iLH=hmm$LH)
  }
  em_check_transition(hmm$transition)
  stopifnot(is.finite(hmm$LH),is.finite(hmm$BIC))
  if (!saved) em_save_fit(hmm,hmm_path)
  chmm <- EM_MPLE(y, dist_class="mvbern", initial_hmm=hmm,
                  parallel_core=cores)
  chmm$observation <- NULL
  em_check_transition(chmm$transition)
  stopifnot(is.finite(chmm$LH),is.finite(chmm$BIC))
  write_result(hmm,chmm,init,folder,length(y))
}
