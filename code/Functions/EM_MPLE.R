################################
#### EM_algorithms for MPLE ####
################################
### Input elements###
# y is a list of data, the matrix with a size (length of data) * (dimension of data).
# A is a initial transision matrix.
# dist_class is a distribution class of emission probability.
# parameter is a parameter of the emission distribution.
# tol is a tolerance of the relative error of log-likelihood.
# m is a number of hidden state.
# initial_pi is used only when fitting the initial ordinary HMM.
# parallel_core sets the shared E-step and likelihood worker count (default 1).
# Existing calls using Estep_parallel_core supply its default value.
# Lambda_vec is a ordered vector of penalty parameters that will be compared with BIC.

### Output elements ###
# observation = data.
# transition = transition matrix
# par = parameter of the emission probabilities
# LH = log-likelihood
# BIC = BIC score
# dist_class = distribution class of the emission distribution
# Lambda = selected penalty parameter

source("code/Functions/Auxiliary_Functions.R")
source("code/Functions/EM_MLE.R")

#### EM for MPLE ####
EM_MPLE_singleLambda <- function(y,A=NULL,dist_class,parameter=NULL,Lambda, tol=em_mple_control$tol,
                                 max_step=em_mple_control$max_step,m=NULL, return_y=TRUE, penalty_type,
                                 Estep_parallel_core=1L, parallel_core=Estep_parallel_core){
  workers <- em_estep_cluster(parallel_core, y, dist_class)
  if (!is.null(workers)) on.exit(parallel::stopCluster(workers))
  em_mple_lambda_fit(y, A, dist_class, parameter, Lambda, tol, max_step, m, return_y, penalty_type, workers)
}

em_mple_lambda_fit <- function(y, A, dist_class, parameter, Lambda, tol, max_step=em_mple_control$max_step,
                               m=NULL, return_y=TRUE, penalty_type, workers){
  
  if (!is.list(y)) { 
    y <- list(y)
  }
  patterns <- if (dist_class == "mvbern") bern_patterns(y)
  if (dist_class == "mvbern" && (is.null(A) || is.null(parameter))) {
    if (is.null(m)) m <- if (!is.null(A)) nrow(A) else length(parameter)
    if (length(m) != 1L || m < 2L) stop("Supply the number of states for mvbern initialization.")
    if (is.null(A)) A <- em_initial_transition(m)
    if (is.null(parameter)) parameter <- bern_initial(patterns, m)
  }
  if(is.null(A) || is.null(parameter)){
    if(is.null(m)){
      print("Initial parameters or Number of states is necessary.")
      break
    }
    if(dist_class=="mvnorm"){
      A <- init_par_mv(y, m, dist_class)$transition
      parameter <- init_par_mv(y, m, dist_class)$emission
    }else{
      A <- init_par(y, m, dist_class)$transition
      parameter <- init_par(y, m, dist_class)$emission
    }
  }
  A_hat <- A
  # PSHMM <- list()
  x <- stationary_dist(A)
  
  ##### EM Algorithm with penalized Stationary HMM ####
  EM_MPLE_step <- function(x, y, A, dist_class, parameter, Lambda, A_hat, prob_prev=NULL, penalty_type){
    
    pb <- txtProgressBar(min = 0,
                         max = 6,
                         style = 3,
                         width = 50,
                         char = "="
    )
    ############# E-step ############
    x <- stationary_dist(A)
    m <- ncol(A)
    # Previous position-wise E-step and emission M-step.
    # U <- list()
    # V_sum <- list()
    # tot_time <- length(unlist(y))
    # ydim <- 1
    # if (dist_class == "mvnorm"){
    #   ydim <- ncol(y[[1]])
    #   tot_time <- length(unlist(y))/ydim
    # }


    # setTxtProgressBar(pb, 1)
    # cat(" E_step: Calculating Expected Emission Probabilities")

    # if(is.null(prob_prev)){
    #   em_mat_list <- lapply(y, em_prob_mat, x=x, dist_class=dist_class, parameter=parameter)
    # } else {
    #   em_mat_list <- prob_prev
    # }

    # setTxtProgressBar(pb, 2)
    # cat(" E-step: Forward Backward Algotithm                         ")
    # f_mat_list <- mapply(function(yy, em) {Log_f_algorithm(x, yy, A, em)}, yy=y, em=em_mat_list,SIMPLIFY = FALSE)
    # b_mat_list <- mapply(function(yy, em) {Log_b_algorithm(x, yy, A, em)}, yy=y, em=em_mat_list,SIMPLIFY = FALSE)
    # for (obs in c(1:length(y))) {
    #   sub_time <- length(unlist(y[[obs]]))/ydim
    #   em_mat <- em_mat_list[[obs]]
    #   f_mat <- f_mat_list[[obs]]
    #   b_mat <- b_mat_list[[obs]]


    #   Uj <- matrix(NA, nrow = m, ncol = sub_time)
    #   fb_mat1 <- f_mat+b_mat
    #   for (t in c(1:{sub_time-1})) {
    #     Uj[,t] <- exp(fb_mat1[,t]-logsum(fb_mat1[,t]))

    #     junk <- exp(matrix(rep(f_mat[,t],m), byrow = FALSE, nrow=m) 
    #                 + matrix(rep(b_mat[,{t+1}]+log(em_mat[,{t+1}]),m),byrow = TRUE, nrow=m)
    #                 +log(A)-logsum(fb_mat1[,t]))
    #     V_sum[[length(V_sum)+1]] <- junk
    #   }
    #   Uj[,sub_time] <- exp(fb_mat1[,sub_time]-logsum(fb_mat1[,sub_time]))
    #   U[[length(U)+1]] <- Uj
    # }
    # V_sum <- Reduce('+',V_sum)



    # ########### M-step ###########

    # setTxtProgressBar(pb, 3)
    # cat(" M-step: Maximizing emission parameters                        ")
    # ### maximizing parameter ###

    # if(dist_class == "pois"){
    #   new_par <- list()
    #   for (i in c(1:m)){
    #     UY_sum <- matrix(0,nrow = ydim, ncol = 1)

    #     U_sum <- Reduce('+', lapply(U, function(X){return(sum(X[i,]))}))

    #     UY_sum <- UY_sum+sum((mapply(function(X,Y) { return(sum(X* Y[i,])) }, X=y, Y=U)))


    #     new_par[[i]] <- list(mean=as.numeric(UY_sum/U_sum))
    #   }
    #   parameter <- new_par
    #   U_junk <- list(matrix(0,nrow=m, ncol=1))
    #   for (el in U) {
    #     U_junk[[1]] <- U_junk[[1]]+el[,1]
    #   }
    #   U <- U_junk
    # }


    # if(dist_class == "norm"){
    #   new_par <- list()
    #   for (i in c(1:m)){
    #     UY_sum <- matrix(0,nrow = ydim, ncol = 1)
    #     UY2_sum <- matrix(0,nrow = ydim, ncol = ydim)

    #     U_sum <- Reduce('+', lapply(U, function(X){return(sum(X[i,]))}))

    #     UY_sum <- UY_sum+sum((mapply(function(X,Y) { return(sum(X* Y[i,])) }, X=y, Y=U)))

    #     junk_mu <- UY_sum/U_sum

    #     UY2_sum <- Reduce('+', 
    #                       mapply(function(X,Y) {
    #                         return(Reduce('+',mapply('*', as.list(Y[i,]), 
    #                                                  lapply(as.list(data.frame(t(X))), function(xx) {return(((junk_mu-matrix(xx))^2))}), 
    #                                                  SIMPLIFY = FALSE)))
    #                       }, X=y, Y=U, SIMPLIFY = FALSE)
    #     )
    #     new_par[[i]] <- list(mean=as.numeric(UY_sum/U_sum), sd=as.numeric(sqrt(UY2_sum/U_sum)))
    #   }
    #   parameter <- new_par
    #   U_junk <- list(matrix(0,nrow=m, ncol=1))
    #   for (el in U) {
    #     U_junk[[1]] <- U_junk[[1]]+el[,1]
    #   }
    #   U <- U_junk
    # }

    # if(dist_class == "mvnorm"){
    #   new_par <- list()
    #   for (i in c(1:m)){
    #     UY_sum <- matrix(0,nrow = ydim, ncol = 1)
    #     UY2_sum <- matrix(0,nrow = ydim, ncol = ydim)

    #     U_sum <- Reduce('+', lapply(U, function(X){return(sum(X[i,]))}))

    #     UY_sum <- UY_sum+rowSums((mapply(function(X,Y) { return(rowSums(t(X)* matrix( rep(Y[i,], time=ydim), nrow = ydim, byrow = TRUE))) }, X=y, Y=U)))

    #     junk_mu <- UY_sum/U_sum

    #     UY2_sum <- Reduce('+', 
    #                       mapply(function(X,Y) {
    #                         return(Reduce('+',mapply('*', as.list(Y[i,]), 
    #                                                  lapply(as.list(data.frame(t(X))), function(xx) {return(((junk_mu-matrix(xx)) %*% t(junk_mu-matrix(xx))))}), 
    #                                                  SIMPLIFY = FALSE)))
    #                       }, X=y, Y=U, SIMPLIFY = FALSE)
    #     )
    #     new_par[[i]] <- list(mean=UY_sum/U_sum, sigma=UY2_sum/U_sum)
    #   }
    #   parameter <- new_par
    #   U_junk <- list(matrix(0,nrow=m, ncol=1))
    #   for (el in U) {
    #     U_junk[[1]] <- U_junk[[1]]+el[,1]
    #   }
    #   U <- U_junk
    # }


    # Shared R E-step and distribution-specific emission M-step.
    setTxtProgressBar(pb, 1)
    if (is.null(prob_prev)) prob_prev <- em_prob_cache(y, x, dist_class, parameter, patterns)
    setTxtProgressBar(pb, 2)
    stats <- em_expectations(y, A, x, prob_prev, patterns, workers)
    setTxtProgressBar(pb, 3)
    parameter <- em_emission_update(y, stats, dist_class, parameter, patterns)
    U <- stats$start
    V_sum <- stats$V
    tot_time <- em_sample_size(y, dist_class)
    rm(stats)

    ### maximizing A ###
    setTxtProgressBar(pb, 4)
    cat(" M-step: Maximizing transition matrix               ")
    update <- mple_transition(A, U, V_sum, tot_time, Lambda, penalty_type)
    A <- update$transition
    
    ### calculate pi ###
    x <- stationary_dist(A)
    
    setTxtProgressBar(pb, 5)
    cat(" Calculating Likelihood                          ")
    ### calculate Likelihood ###
    # prob_prev <- lapply(y, em_prob_mat, x=x, dist_class=dist_class, parameter=parameter)
    prob_prev <- em_prob_cache(y, x, dist_class, parameter, patterns)
    LH <- mLHf(y, A, dist_class, parameter, prob_prev, x=x, workers=workers)/tot_time
    pLH <- LH - update$penalty
    setTxtProgressBar(pb, 6)
    cat(paste(" Scaled Likelihood: ", LH, ", Penalized Likelihood: ", pLH, sep = " "))
    L <- list(prior=x, par=parameter, transition=A, 
              pLH=pLH, LH=LH, ADMM_step=update$ADMM_step,
              NM_step=update$NM_step, dist_c=dist_class,
              prob_prev = prob_prev,
              a=update$a)
    return(L)
  }
  
  
  par_mat <- data.frame(matrix(nrow = length(x)))
  LH_mat <- data.frame(matrix(nrow = length(x)))
  Start_time <- Sys.time()
  for (z in c(1:max_step)) {
    
    
    if (z == 1){
      PSHMM_new <- EM_MPLE_step(x,y,A,dist_class,parameter, Lambda, A_hat, penalty_type=penalty_type)
      End_time <- Sys.time()
      print(End_time - Start_time)
      PSHMM_new$RT <- (End_time - Start_time)
      PSHMM_old <- PSHMM_new
    } else {
      PSHMM_new <- EM_MPLE_step(x,y,A,dist_class,parameter, Lambda, A_hat, PSHMM_old$prob_prev, penalty_type=penalty_type)
      End_time <- Sys.time()
      print(End_time - Start_time)
      PSHMM_new$RT <- (End_time - Start_time)
    }
    # PSHMM <- append(PSHMM, list(PSHMM_new))
    # The next iteration only reads PSHMM_old; avoid retaining every emission cache.
    prob_prev <- PSHMM_new$prob_prev
    x <- PSHMM_new$prior
    parameter <- PSHMM_new$par
    A <- PSHMM_new$transition
    if (z == 1){
      next
    }
    if( em_relative_change(PSHMM_old$pLH, PSHMM_new$pLH, penalized = TRUE) <= tol) {
      break
    }
    PSHMM_old <- PSHMM_new
  }
  print(Lambda)
  if (penalty_type %in% c("group_fused_scad", "fused_scad", "group_fused_lasso")) {
    groups <- cluster_from_a(PSHMM_new$a, m = nrow(PSHMM_new$transition))
    A <- refit_A_by_groups_mean(PSHMM_new$transition, groups)
  } else {
    A <- PSHMM_new$transition
  }
  # PSHMM_new$BIC <- BICscore(y, A, 
  #                           PSHMM_new$dist_c, 
  #                           PSHMM_new$par)
  final_LH <- mLHf(y, A, dist_class, PSHMM_new$par, PSHMM_new$prob_prev, workers=workers)
  PSHMM_new$BIC <- BICscore(y, A, dist_class, PSHMM_new$par, iLH = final_LH)
  End_time <- Sys.time()
  output <- list(
    observation = y,
    transition = A,
    par = PSHMM_new$par,
    # LH = mLHf(y, A, PSHMM_new$dist_c, PSHMM_new$par),
    LH = final_LH,
    BIC = PSHMM_new$BIC,
    dist_class = PSHMM_new$dist_c,
    Lambda = Lambda,
    time = End_time - Start_time
  )
  
  if(!(return_y)){
    output <- list(
      transition = A,
      par = PSHMM_new$par,
      # LH = mLHf(y, A, PSHMM_new$dist_c, PSHMM_new$par),
      LH = final_LH,
      BIC = PSHMM_new$BIC,
      dist_class = PSHMM_new$dist_c,
      Lambda = Lambda,
      time = End_time - Start_time
    )
  }
  
  return(output)
}

EM_MPLE <- function(y,
                    A=NULL,
                    dist_class,
                    parameter=NULL, 
                    tol=em_mple_control$tol,
                    m=NULL,
                    Lambda_vec = em_mple_control$lambda_grid,
                    penalty_type = "group_fused_scad",
                    initial_hmm = FALSE,
                    initial_pi = NULL,
                    Estep_parallel_core = 1L, parallel_core = Estep_parallel_core){
  workers <- em_estep_cluster(parallel_core, y, dist_class)
  if (!is.null(workers)) on.exit(parallel::stopCluster(workers))
  if(!all(c("LH", "par", "transition") %in% names(initial_hmm))){
    initial_hmm <- em_mle_fit(y, A, dist_class, parameter, em_mle_control$tol, m,
                              em_mle_control$max_step, initial_pi, workers)
  }

  # Initialize with HMM
  HMM_LH <- initial_hmm$LH
  m <- nrow(initial_hmm$transition)
  if (!is.list(y)) { 
    y <- list(y)
  }
  # tot_time <- length(unlist(y))
  # if (dist_class == "mvnorm"){
  #   tot_time <- tot_time/ncol(y[[1]])
  # }
  tot_time <- em_sample_size(y, dist_class)
  
  initial_hmm$BIC <- BICscore(y, initial_hmm$transition, 
                              initial_hmm$dist_class, 
                              initial_hmm$par, workers=workers)
  
  initial_hmm$Lambda <- 0
  CHMM_result <- NULL
  threshold <- em_mple_likelihood_cutoff(tot_time, m)
  
  Start_time <- Sys.time()
    for (lam in Lambda_vec) {
      tmp <- tryCatch({
        em_mple_lambda_fit(y=y,
                             A=initial_hmm$transition, 
                             dist_class=dist_class, 
                             parameter=initial_hmm$par, 
                             Lambda = lam, tol = tol,
                             penalty_type = penalty_type, workers = workers)
      }, error = function(e) { NULL }) 
      
      if (!is.null(tmp)) {
        LH_diff <- abs(tmp$LH - HMM_LH)  
        if (LH_diff > threshold) {  
          break
        }
        
        if (is.null(CHMM_result) || CHMM_result$BIC > tmp$BIC) {
          CHMM_result <- tmp
        }
      }
    }
  End_time <- Sys.time()
  
  
  
  if (is.null(CHMM_result)) {
    print("CHMM fitting failed for all lambda values. return MLE.")
    CHMM_result <- initial_hmm
  }
  
  CHMM_result$time <- End_time - Start_time
  return(CHMM_result)
}


EM_MPLE_SaveAllLambda <- function(y,
                            A=NULL,
                            dist_class,
                            parameter=NULL, 
                            tol=em_mple_control$tol,
                            m=NULL,
                            Lambda_vec = em_mple_control$lambda_grid,
                            penalty_type = "group_fused_scad",
                            initial_hmm = FALSE,
                            initial_pi = NULL,
                            Estep_parallel_core = 1L, parallel_core = Estep_parallel_core
){
  workers <- em_estep_cluster(parallel_core, y, dist_class)
  if (!is.null(workers)) on.exit(parallel::stopCluster(workers))
  if(!all(c("LH", "par", "transition") %in% names(initial_hmm))){
    initial_hmm <- em_mle_fit(y, A, dist_class, parameter, em_mle_control$tol, m,
                              em_mle_control$max_step, initial_pi, workers)
  }
  
  # Initialize with HMM
  HMM_LH <- initial_hmm$LH
  m <- nrow(initial_hmm$transition)
  if (!is.list(y)) { 
    y <- list(y)
  }
  # tot_time <- length(unlist(y))
  # if (dist_class == "mvnorm"){
  #   tot_time <- tot_time/ncol(y[[1]])
  # }
  tot_time <- em_sample_size(y, dist_class)
  
  CHMM_result <- list()
  k=0
  
  initial_hmm$BIC <- BICscore(y, initial_hmm$transition, 
                              initial_hmm$dist_class, 
                              initial_hmm$par, workers=workers)
  
  initial_hmm$Lambda <- 0
  for (lam in Lambda_vec) {
    tmp <- tryCatch({
      em_mple_lambda_fit(y=y,
                           A=initial_hmm$transition, 
                           dist_class=dist_class, 
                           parameter=initial_hmm$par, 
                           lam, tol = tol,
                           return_y=FALSE,
                           penalty_type = "group_fused_scad", workers = workers)
    }, error = function(e) { NULL }) 
    if (!is.null(tmp)) {
      k = k+1
      CHMM_result[[k]] <- tmp
    }
  }
  if (length(CHMM_result)==0) {
    print("CHMM fitting failed for all lambda values. return MLE.")
    CHMM_result <- initial_hmm
  }
  return(CHMM_result)
}


