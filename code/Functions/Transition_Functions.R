# Stationary transition updates shared by the EM workflows.

# Matrix inversion using SVD
inv_svd <- function(mat) {
  mat_svd <- svd(mat)
  return(mat_svd$v %*% diag(1/(mat_svd$d)) %*% t(mat_svd$u))
}

# Gradient function for the penalized estimation
grad_LB<- function(A_vec, U, V_sum, t, LB_par){
  m <- nrow(V_sum)
  A1 <- vec2mat(A_vec, m)
  junk <- -V_sum/A1+V_sum[,m]/(A1[,m])
  gd2 <- as.vector(t(junk[c(1:m),c(1:(m-1))]))
  LB_junk <- -1/A1+1/(A1[,m])
  gd3 <- as.vector(t(LB_junk[c(1:m),c(1:(m-1))]))
  
  gd1 <- rep(0, length = (m*(m-1)))
  junk1 <- Matrix::solve(diag(m)-t(A1)+1)
  Pi <- junk1 %*% matrix(1, nrow=ncol(junk1), ncol=1)
  for (i in c(1:m)) {
    for (j in c(1:(m-1))) {
      junk2 <- rep(0, length = m)
      junk2[j] <- -Pi[i]
      junk2[m] <- Pi[i]
      gd1[(m-1)*(i-1)+j] <- -t(U[[1]]) %*% (-( junk1 %*% junk2 )/Pi)
    }
  }
  return((gd1+gd2)/t+gd3/LB_par)
}

# Calculating the value of objective function, used for the backtracking line search for newton's method
g_func_ori <- function(A_vec, U, V_sum, t){
  m <- nrow(V_sum)
  A1 <- vec2mat(A_vec, m)
  g2 <- -sum(V_sum * log(A1))
  
  Pi <- stationary_dist(A1)
  g1 <- -t(U[[1]]) %*% log(Pi)
  
  return((g1+g2)/t)
}

# Calculating value of Log-barrier term.
LB_term <- function(A_vec, LB_par,m){
  A1 <- vec2mat(A_vec, m)
  return(-sum(log(A1))/LB_par)
}

# Calculating the hessian matrix for the newton's method(non-penalized estimation)
hessian_nonpen <- function(A_vec, V_sum, LB_par,m,tot_time) {
  q <- m - 1L
  p <- m * q
  invLB <- 1 / LB_par
  
  # A_vec -> m x (m-1)
  A_small <- matrix(A_vec, nrow = m, byrow = TRUE)
  A_last  <- 1 - rowSums(A_small)
  
  # d: m x q,  c: length m
  d <- (V_sum[, 1:q, drop = FALSE] / tot_time + invLB) / (A_small * A_small)
  c <- (V_sum[, m] / tot_time + invLB) / (A_last * A_last)
  
  hess <- matrix(0, nrow = p, ncol = p)
  
  for (i in seq_len(m)) {
    idx <- ((i - 1L) * q + 1L):(i * q)
    
    # block fill: off-diagonal c_i
    hess[idx, idx] <- c[i]
    
    # diagonal only: + d_i
    diag_pos <- idx + (idx - 1L) * p  # row + (col-1)*nrow, here: row=col=idx
    hess[diag_pos] <- hess[diag_pos] + d[i, ]
  }
  
  hess
  
  # hess <- matrix(0, ncol = m*(m-1), nrow = m*(m-1))
  # A1 <- vec2mat(A_vec,m)
  # for (i1 in c(1:m)) {
  #   for (j1 in c(1:(m-1))) {
  #     for (i2 in c(1:m)) {
  #       for (j2 in c(1:(m-1))) {
  #         if ( i1 == i2 && j1 == j2){
  #           hess[((i1-1)*(m-1)+j1),((i2-1)*(m-1)+j2)] <- (V_sum[i1,j1]/tot_time+1/LB_par)/(A1[i1,j1]^2)+(V_sum[i1,m]/tot_time+1/LB_par)/(A1[i1,m]^2)
  #         } else if (i1 == i2){
  #           hess[((i1-1)*(m-1)+j1),((i2-1)*(m-1)+j2)] <- (V_sum[i1,m]/tot_time+1/LB_par)/(A1[i1,m]^2)
  #         }
  #       }
  #     }
  #   }
  # }
  # return(hess)
}

#### Stationary distribution ####
# Given a transition matrix, it returns the induced stationary distribution.
stationary_dist <- function(x) {
  obj <- -t(x)+1+diag(nrow(x))
  inv <- tryCatch({Matrix::solve(obj)}, error = function(e) {
            tryCatch({chol2inv(chol(obj))},
                          error = function(e) { tryCatch({armaInv(obj)},
                                                         error = function(e) { return(inv_svd(obj)) }
                          ) }
          ) }
  )
  inv %*% matrix(1, nrow=nrow(x), ncol=1)
  
  }

#### Inverse of Vectorization ####
# Given a vector x, vectorization of some transition matrix with last column removed, it returns the original transition matrix.
vec2mat <- function(x,m){
  A_junk <- matrix(x,nrow=m,ncol=(m-1), byrow = TRUE)
  B_junk <- 1-matrix(apply(A_junk, MARGIN = 1, sum), nrow=m)
  return(cbind(A_junk, B_junk))
}
