###############################
#### EM_algorithms for MLE ####
###############################
### Input elements###
# y is a list of data, the matrix with a size (length of data) * (dimension of data).
# A is a initial transition matrix.
# initial_pi optionally sets the start distribution for the first E-step of each sequence.
# parallel_core sets the shared E-step and likelihood worker count (default 1).
# Existing calls using Estep_parallel_core supply its default value.
# dist_class is a distribution class of emission probability.
# parameter is a parameter of the emission distribution.
# tol is a tolerance of the relative error of log-likelihood.

### Output elements ###
# observation = data.
# transition = transition matrix
# par = parameter of the emission probabilities
# LH = log-likelihood
# dist_class = distribution class of the emission distribution


source("code/Functions/Auxiliary_Functions.R")

#### EM for MLE ####
EM_MLE <- function(y,A=NULL,dist_class,parameter=NULL, tol=em_mle_control$tol, m=NULL,
                   max_step=em_mle_control$max_step, initial_pi=NULL, Estep_parallel_core=1L,
                   parallel_core=Estep_parallel_core){
  workers <- em_estep_cluster(parallel_core, y, dist_class)
  if (!is.null(workers)) on.exit(parallel::stopCluster(workers))
  em_mle_fit(y, A, dist_class, parameter, tol, m, max_step, initial_pi, workers)
}

# The grid search can run the same fit with its already-open workers.
em_mle_fit <- function(y, A, dist_class, parameter, tol, m, max_step, initial_pi, workers){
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
  
  
  if (!is.null(initial_pi)) {
    if (!is.numeric(initial_pi) || length(initial_pi) != nrow(A) ||
        any(!is.finite(initial_pi) | initial_pi < 0) || abs(sum(initial_pi) - 1) > 1e-8)
      stop("initial_pi must have one nonnegative probability per state and sum to one.")
    initial_pi <- as.numeric(initial_pi)
  }
  Start_time <- Sys.time()
  
  EM_MLE_step <- function(y, A, dist_class, parameter, prob_prev=NULL, initial_pi=NULL){
    pb <- txtProgressBar(min = 0,
                         max = 6,
                         style = 3,
                         width = 50,
                         char = "="
    )
    ############# E-step ############
    x <- if (is.null(initial_pi)) stationary_dist(A) else matrix(initial_pi, ncol = 1L)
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
    A <- mle_transition(A, U, V_sum, tot_time)
    
    
    ### calculate pi ###
    x <- stationary_dist(A)
    
    setTxtProgressBar(pb, 5)
    cat(" Calculating Likelihood                          ")
    ### calculate Likelihood ###
    
    
    # prob_prev <- lapply(y, em_prob_mat, x=x, dist_class=dist_class, parameter=parameter)
    prob_prev <- em_prob_cache(y, x, dist_class, parameter, patterns)
    LH <- mLHf(y, A, dist_class, parameter, prob_prev, x=x, workers=workers)/tot_time
    setTxtProgressBar(pb, 6)
    cat(paste(" Scaled Likelihood: ", LH, "                        ", sep = " "))
    close(pb)
    
    L <- list(prior=x, par=parameter, transition=A, Likelihood=LH, dist_c=dist_class, observation=y, prob_prev = prob_prev)
    return(L)
    
  }
  
  for (z in c(1:max_step)) {
    cat(paste('EM_step:', z,'\n', sep = " "))
    
    if (z == 1){
      BWHMM_new <- EM_MLE_step(y,A,dist_class,parameter, initial_pi=initial_pi)
      BWHMM_old <- BWHMM_new
    } else {
      BWHMM_new <- EM_MLE_step(y,A,dist_class,parameter, BWHMM_old$prob_prev)
    }
    
    
    x <- BWHMM_new$prior
    parameter <- BWHMM_new$par
    A <- BWHMM_new$transition
    
    
    if (z == 1){
      next
    }
    if(em_relative_change(BWHMM_old$Likelihood, BWHMM_new$Likelihood) <= tol) {
      
      break
    }
    BWHMM_old <- BWHMM_new
  }
  
  End_time <- Sys.time()
  
  output <- list(
    observation = y,
    transition = cf(BWHMM_new$transition)$rc_trans,
    par = BWHMM_new$par,
    # LH = mLHf(y, cf(BWHMM_new$transition)$rc_trans, BWHMM_new$dist_c, BWHMM_new$par),
    LH = mLHf(y, cf(BWHMM_new$transition)$rc_trans, dist_class, BWHMM_new$par, BWHMM_new$prob_prev,
              workers=workers),
    dist_class = BWHMM_new$dist_c,
    time = End_time - Start_time
  )
  print(End_time - Start_time)
  return(output)
}



