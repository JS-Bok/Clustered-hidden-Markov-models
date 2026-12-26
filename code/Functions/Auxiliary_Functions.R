##### Required packages ####
library('Rcpp')
library('RcppEigen')
library('tibble')
library('RcppHMM')
library('RcppArmadillo')
library('SimDesign')

#### Matrix inversion ####

# Matrix inversion using Rcpp
Rcpp::cppFunction("arma::mat armaInv(arma::mat x) { return arma::inv(x); }", depends="RcppArmadillo")


source("code/Functions/EM_Control.R", local = TRUE)
source("code/Functions/PackedBernoulli.R", local = TRUE)
source("code/Functions/EM_Estep.R", local = TRUE)
source("code/Functions/EM_Transition.R", local = TRUE)

#### Log-Sum function ############
# logxpy(log(x),log(y))=log(x+y)
logxpy <- function(lx,ly) max(lx,ly) + log1p(exp(-abs(lx-ly)))

logsum <- function(lc) max(lc) + log(sum(exp(lc-max(lc))))


#### Functions for optimization ####
# A_vec is a old point,
# U and V_sum are matrix calculated in E-step,
# LB_par is a "t" in Log-barrier method,
# rho is a penalty parameter of ADMM,
# m is a number of states,
# tot_time is a total length of observation sequence.



# Gradient function for the non-penalized estimation
grad <- function(A_vec, U, V_sum, t){
  m <- nrow(V_sum)
  A1 <- vec2mat(A_vec, m)
  junk <- -V_sum/A1+V_sum[,m]/(A1[,m])
  gd2 <- as.vector(t(junk[c(1:m),c(1:(m-1))]))
  
  
  Pi <- stationary_dist(A1)
  gd1 <- rep(0, length = (m*(m-1)))
  junk1 <- Matrix::solve(diag(m)-t(A1)+1)
  
  for (i in c(1:m)) {
    for (j in c(1:(m-1))) {
      junk2 <- rep(0, length = m)
      junk2[i] <- (Pi[j]-Pi[m])
      gd1[(m-1)*(i-1)+j] <- t(U[[1]]) %*% (-( junk1 %*% junk2 )/Pi)
    }
  }
  return((gd1+gd2)/t)
}




#### Multivariate Normal Distribution ####
# X is a input vector, mean is a mean vector, and sigma_inv is a inverse of the covariance matrix
mvnorm_inv <- function(X,mean,sigma_inv) {
  k <- length(X)
  junk <- as.numeric(X-mean)
  log_det_inv <- log(det(sigma_inv))
  if(!is.nan(log_det_inv)){
    if(log_det_inv == Inf){
      log_det_inv <- sum(log(diag(chol(sigma_inv))))
    }
  }
  return(exp(-(k/2)*log(2*pi) -1/2*(t(junk) %*% sigma_inv %*% (junk)) +1/2*log_det_inv))
}


#### Emission probability matrix ####
# x is a initial distribution, 
# y is a data, 
# dist_class is a distribution class of the emission probability, 
# and parameter is a parameter of the emission probabilities.
em_prob_mat <- function(x, y, dist_class, parameter){
  if (dist_class == "mvbern") {
    patterns <- bern_patterns(list(y))
    return(exp(bern_log_table(patterns, parameter))[, patterns$ids[[1L]], drop = FALSE])
  }
  if (dist_class == "pois"){
    y <- matrix(y, ncol = 1)
    # junk <- function(li) { return(apply(y, MARGIN = 1, FUN = dpois, mean=li$mean)) }
    junk <- function(li) dpois(as.numeric(y), lambda = li$mean)
    # K <- t(sapply(parameter, junk))
    K <- do.call(rbind, lapply(parameter, junk))
  }
  
  
  
  if (dist_class == "norm"){
    y <- matrix(y, ncol = 1)
    junk <- function(li) { return(apply(y, MARGIN = 1, FUN = dnorm, mean=li$mean, sd=li$sd)) }
    # K <- t(sapply(parameter, junk))
    K <- do.call(rbind, lapply(parameter, junk))
  }
  
  
  if (dist_class == "mvnorm"){
    par_inv <- lapply(parameter, function(li) {
      sigma_inv <- tryCatch(solve(li$sigma), error = function(e){inv_svd(li$sigma)})
      return(list(mean=li$mean, sigma_inv=sigma_inv))
    })
    junk <- function(li) { return(apply(y, MARGIN = 1, FUN = mvnorm_inv, mean=li$mean, sigma_inv=li$sigma_inv)) }
    # K <- t(sapply(par_inv, junk))
    K <- do.call(rbind, lapply(par_inv, junk))
  }
  
  K[K==0] <- 1e-300
  K[which(is.na(K))] <- .Machine$double.xmin*1e10
  K[which(is.infinite(K) & K>0)] <- .Machine$double.xmax*1e-10 
  K[which(is.infinite(K) & K<0)] <- .Machine$double.xmin*1e10
  return(K)
  
}



#### Forward probability matrix ####
# The algorithm follows the book "Hidden Markov Models for Time Series"-W. Zucchini, et al.(2016)
# x is a initial distribution, 
# y is a data, 
# A is a transition matrix
# p_mat is a emission probability matrix
Log_f_algorithm <- function(x, y, A, p_mat){
  ### x is a initial probability of hidden states, and A is transition probability A[i,j]=P(X(t+1)=j \ X(t)=i) ###
  m <- nrow(A)
  n <- ncol(p_mat)
  f_m <- matrix(NA,m,n)
  foo <- t(x)*p_mat[,1]
  sumfoo <- sum(foo)
  f_scale <- log(sumfoo)
  foo <- foo/sumfoo
  f_m[,1] <- f_scale+log(foo)
  if (n == 1L) return(f_m)
  for (i in c(2:n)) {
    foo <- foo %*% A * p_mat[,i]
    sumfoo <- sum(foo)
    f_scale <- f_scale+log(sumfoo)
    foo <- foo/sumfoo
    f_m[,i] <- log(foo)+f_scale
  }
  return(f_m)
}




#### Backward probability matrix ####
# The algorithm follows the book "Hidden Markov Models for Time Series"-W. Zucchini, et al.(2016)
# x is a initial probability, 
# y is a data, 
# A is a transition matrix
# p_mat is a emission probability matrix
Log_b_algorithm <- function(x, y, A, p_mat){
  m <- nrow(A)
  n <- ncol(p_mat)
  b_m <- matrix(NA,m,n)
  b_m[,n] <- rep(0,m)
  foo <- rep(1/m,m)
  b_scale <- log(m)
  if (n == 1L) return(b_m)
  for (i in c((n-1):1)) {
    foo <- A %*% (p_mat[,(i+1)]*foo)
    b_m[,i] <- log(foo)+b_scale
    sumfoo <- sum(foo)
    foo <- foo/sumfoo
    b_scale <- b_scale+log(sumfoo)
  }
  return(b_m)
}









#### Initialize EM for MLE  ####
# y is a data,
# m is a number of staets,
# dist_c is a cistribution class
# Available input of dist_c in init_par is "norm" and "pois", and init_par_mv is "mvnorm".
init_par <- function(y, m, dist_c){
  if (dist_c == "mvbern") {
    return(list(transition = em_initial_transition(m), emission = bern_initial(bern_patterns(y), m)))
  }
  if(is.list(y)){
    y <- unlist(y)
  }
  trans <- em_initial_transition(m)
  mean <- quantile(quantile(y, c(0.0001,0.9999), na.rm = FALSE,names = F, type = 7), probs = seq(0, 1, 1/(m+1)), na.rm = FALSE,names = F, type = 7)[2:(m+1)]
  para <- list()
  if (dist_c == "pois"){
    para <- list(mean=mean)
    for (i in c(1:m)) {
      para[[i]] <- list(mean = mean[i])
    }
  }
  
  
  if (dist_c == "norm"){
    sd<- rep(sd(y) / m, times = m)
    for (i in c(1:m)) {
      para[[i]] <- list(mean = mean[i], sd = sd[i])
    }
  }
  
  
  return(list(transition=trans,emission=para))
}


init_par_mv <- function(y, m, dist_c){
  if(is.list(y)){
    y <- Reduce(rbind,y)
  }
  d <- ncol(y)
  trans <- em_initial_transition(m)
  
  #mean
  mean <- matrix(NA, nrow = m, ncol = d)
  for (i in c(1:d)){
    mean[,i] <- quantile(quantile(as.vector(y[,i]), c(0.0001,0.9999), na.rm = FALSE,names = F, type = 7), probs = seq(0, 1, 1/(m+1)), na.rm = FALSE,names = F, type = 7)[2:(m+1)]
  }
  para <- list()
  
  
  if (dist_c == "mvnorm"){
    #sigma
    sigma <- diag(diag(var(y)))/m^2
    
    for (i in c(1:m)) {
      para[[i]] <- list(mean = mean[i,], sigma = sigma)
    }
  }
  
  return(list(transition=trans,emission=para))
}


#### Clustering function ####
# A is a transition matrix.
# It returns the indices of states of each clusters (ind), 
# the reconstructed transition matrix after clustering step (rc_trans),
# the transition matrix of clusters (transition),
# and the matrix of clustering probabilities (cluster).
cf <- function(A) {
  m <- nrow(A)
  cr <- list()
  ind <- list()
  cr[[1]] <- matrix(A[1,], nrow = 1)
  ind[[1]] <- c(1)
  for (i in c(2:m)) {
    co <- 0
    for (j in c(1:length(cr))) {
      if (all(abs(cr[[j]][1,]-A[i,]) == 0 )) {
        cr[[j]] <- rbind(cr[[j]], A[i,])
        ind[[j]][(length(ind[[j]])+1)] = i
        co <- 1
      }
      if (co == 1){
        break
      }
    }
    if (co == 0){
      cr[[(length(cr)+1)]] <- matrix(A[i,], nrow = 1)
      ind[[(length(ind)+1)]] <- c(i)
    }
  }
  
  cm <- matrix(0, nrow = length(cr), ncol = m)
  for (i in c(1:length(cr))) {
    cm[i,] <- apply(cr[[i]],2,mean)
  }
  
  trans <- matrix(0, nrow = length(cr), ncol = length(cr))
  for (i in (1:length(cr))) {
    for (j in ind[[i]]) {
      trans[,i] <- trans[,i]+cm[,j]
    }
  }
  
  clust <- cm
  for (i in c(1:length(cr))) {
    clust[,ind[[i]]] <- clust[,ind[[i]]]/trans[,i]
  }
  
  rc_matrix <- matrix(0, ncol=m, nrow=m)
  for (i in c(1:length(ind))) {
    rc_matrix[ind[[i]],] <- matrix(rep(cm[i,], times = length(ind[[i]])), byrow = TRUE, ncol = m)
  }
  
  L = list(index=ind, rc_trans = rc_matrix,transition=trans, cluster=clust)
  return(L)
}

#### Function for TPR, FPR, TP, FP ####
# TI = cf(True transition matrix)$index
# EI = cf(Estimated transition matrix)$index
TFPN <- function(TI, EI){
  m <- max(c(unlist(TI), unlist(EI)))
  pa1 <- rep(0, m*(m-1)/2)
  pa2 <- rep(0, m*(m-1)/2)
  
  for (k in TI) {
    for (i in 1:(m-1)) for (j in (i+1):m) {
      if (i %in% k && j %in% k) pa1[(i-1)*m - i*(i+1)/2 + j] <- 1
    }
  }
  for (k in EI) {
    for (i in 1:(m-1)) for (j in (i+1):m) {
      if (i %in% k && j %in% k) pa2[(i-1)*m - i*(i+1)/2 + j] <- 1
    }
  }
  
  TP <- FP <- FN <- TN <- 0
  for (l in 1:(m*(m-1)/2)) {
    if (pa1[l] == 1 && pa2[l] == 1) TP <- TP + 1  # TPC
    if (pa1[l] == 0 && pa2[l] == 1) FP <- FP + 1  # FPC
    if (pa1[l] == 1 && pa2[l] == 0) FN <- FN + 1
    if (pa1[l] == 0 && pa2[l] == 0) TN <- TN + 1
  }
  
  TPR <- ifelse((TP+FN) > 0, TP/(TP+FN), NA)   # same-cluster recall
  FPR <- ifelse((FP+TN) > 0, FP/(FP+TN), NA)   # false same-cluster rate
  
  list(FPR=FPR, TPR=TPR, TP=TP, FP=FP, FN=FN, TN=TN)
}


#### Log-likelihood function ####
# y is a data,
# A is a transition matrix,
# dist_class is a distribution class,
# parameter is a parameter for emission probability, 
# and if there is a prob_prev, a pre-calculated probability distribution, we use them.
LHf <- function(y, A, dist_class, parameter, prob_prev=NULL, x=NULL, parallel_core=1L) {
  if (dist_class == "mvbern") {
    cached <- if (is.null(prob_prev) || inherits(prob_prev, "chmm_bern_cache")) prob_prev else list(prob_prev)
    return(mLHf(list(y), A, dist_class, parameter, cached, x, parallel_core=parallel_core))
  }
  if (is.null(x)){
    x <- stationary_dist(A)
  }
  
  if (is.null(prob_prev)){
    f_prob <- Log_f_algorithm(x, y, A, em_prob_mat(x, y, dist_class, parameter))
  } else {
    f_prob <- Log_f_algorithm(x, y, A, prob_prev)
  }
  LH <- logsum(as.vector(f_prob[,ncol(f_prob)]))
  return(LH)
}

# Score one sequence. Only its own observations, emission matrix, or pattern IDs
# travel to the worker. The small Bernoulli emission table is shared.
em_sequence_loglik <- function(input, A, prior, dist_class, parameter, cached,
                               emission, log_emission, shift) {
  if (dist_class == "mvbern") {
    if (is.null(emission))
      return(em_sequence_fb(A, prior, input, seq_len(ncol(input)), FALSE)$ll)
    ll <- em_sequence_fb(A, prior, emission, input, FALSE, log_emission)$ll
    return(ll + sum(shift[input]))
  }
  if (cached) return(LHf(NULL, A, dist_class, parameter, prob_prev=input, x=prior))
  LHf(input, A, dist_class, parameter, x=prior)
}

# Sum independent sequence log-likelihoods in input order. Standalone calls
# own their pool. EM passes its open pool through workers for the whole fit.
mLHf <- function(y, A, dist_class, parameter, prob_prev=NULL, x=NULL,
                 parallel_core=1L, workers=NULL) {
  if (!is.list(y)) y <- if (dist_class == "mvbern") list(y) else as.list(y)
  if (is.null(x)) x <- stationary_dist(A)
  if (is.null(workers)) {
    workers <- em_estep_cluster(parallel_core, y, dist_class)
    if (!is.null(workers)) on.exit(parallel::stopCluster(workers))
  }
  if (dist_class == "mvbern" && is.null(prob_prev))
    prob_prev <- em_prob_cache(y, x, dist_class, parameter)

  if (inherits(y, "chmm_packed_bern"))
    return(em_packed_fb(y, A, x, prob_prev, workers)$loglik)

  emission <- log_emission <- shift <- NULL
  cached <- !is.null(prob_prev)
  if (inherits(prob_prev, "chmm_bern_cache")) {
    inputs <- prob_prev$ids
    emission <- prob_prev$value
    log_emission <- prob_prev$log_value
    shift <- prob_prev$shift
  } else {
    inputs <- if (cached) prob_prev else y
  }
  apply_sequences <- if (is.null(workers)) lapply else
    function(X, FUN, ...) parallel::parLapplyLB(workers, X, FUN, ...)
  scores <- apply_sequences(inputs, em_sequence_loglik, A=A, prior=x,
                            dist_class=dist_class, parameter=parameter, cached=cached,
                            emission=emission, log_emission=log_emission, shift=shift)
  if (dist_class == "mvbern") return(sum(unlist(scores, use.names=FALSE)))
  Reduce(`+`, scores)
}



#### BIC score function ####
# iLH is a pre-calculated log-likelihood
BICscore <- function(y, A, dist_class, parameter, iLH=NULL, parallel_core=1L, workers=NULL){
  # if (dist_class == 'mvnorm'){
  #   x <- stationary_dist(A)
  #   n <- length(unlist(y))/ncol(y[[1]])
  #   cf_A <- cf(A)
  #   if (is.null(iLH)){  LH <- mLHf(y, cf_A$rc_trans, dist_class, parameter) }
  #   else{LH <- iLH}
  #   clust_ind <- length(cf_A$index)
  #   df <- length(unlist(parameter)) + clust_ind * (ncol(A) - 1)
  #   return(-2*LH + df*log(n))
  # }
  # cf_A <- cf(A)
  # x <- stationary_dist(A)
  # n <- length(unlist(y))
  n <- em_sample_size(y, dist_class)
  cf_A <- cf(A)
  if (is.null(iLH)){  LH <- mLHf(y, cf_A$rc_trans, dist_class, parameter,
                                 parallel_core=parallel_core, workers=workers) }
  else{LH <- iLH}
  clust_ind <- length(cf_A$index)
  df <-length(unlist(parameter)) + clust_ind * (ncol(A) - 1)
  return(-2*LH + df*log(n))
}

#### HMM Simulation for Gaussian Distribution ####
# dimension = a dimension of the data.
# init_dist = initial distribution of the markov chain. (As a default, stationary distribution will be calculated.)
# transition = transition matrix.
# emission = list of parameters of emission probabilities, (mean vector, covariance matrix).
# size = length of data.
# Use SimDesign package for the sampling of multivariate gaussian distribution. 
HMM_simulation <- function(dimension, init_dist=NULL, transition, emission, size, return_X = FALSE){
  m <- nrow(transition)
  
  # If there is no initial distribution, set as stationary distribution.
  if(is.null(init_dist)){
    init_dist <- Matrix::solve( -t(transition)+1+diag(m) ) %*% matrix(1, nrow=m, ncol=1) 
  }
  
  # Generate underlying markov sequence
  markov_chain <- sample(x = seq(1, m, by = 1), 1, prob = init_dist)
  for (i in 2:size) 
  {
    last_state <- markov_chain[i - 1]
    markov_chain <- c(markov_chain, sample(x = seq(1, m, by=1), 1, prob = transition[last_state, ]))
  }
  observation <- matrix(NA, nrow = size, ncol = dimension)
  
  # Generate observation sequence
  for (i in 1:size) 
  { 
    observation[i,] <- rmvnorm(n = 1, mean = emission[[markov_chain[i]]]$mean, sigma = emission[[markov_chain[i]]]$sigma)
  }			
  if(return_X){
    return(list(Y=observation, X=markov_chain))
  }
  
  return(observation)
}

#### Cluster ordering function ####
Clust_Ordering <- function(A) {
  m <- nrow(A)
  cr <- list()
  gsf_order <- c(1)
  while (length(gsf_order) < m) {
    tmp <- apply(A, 1, function(x) { return(norm( A[gsf_order[length(gsf_order)],] - x,  type = "2"))})
    tmp[gsf_order] <- 100
    tmp_order <- which.min(tmp)
    gsf_order <- append(gsf_order, tmp_order)
  }
  A_new <- A[gsf_order, gsf_order]
  
  L = list(order=gsf_order, transition=A_new)
  return(L)
}
