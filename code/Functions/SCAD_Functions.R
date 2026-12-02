# Pairwise differences, group fused SCAD and equal-row clustering.

#### Norm function ####
n2_square <- function(x) {sum(x^2)}
n2_sqrt <- function(x) {sqrt(sum(x^2))}

#### Pairwise difference matrix generating function ####
diff_mat <- function(m,n){
  D1 <- matrix(0, nrow = n*m*(m-1)/2, ncol = m*n)
  D2 <- matrix(0, nrow = n*m*(m-1)/2, ncol = m*n)
  for (i in c(0:{m-2})) {
    for (j in c(0:{m-i-2})) {
      D1[c({n*j+n*i*(m-(i+1)/2)+1}:{n*j+n*i*(m-(i+1)/2)+n}),c({i*n+1}:{i*n+n})] <- diag(n)
    }
  }
  for (i in c(0:{m-2})) {
    for (j in c(0:{m-i-2})) {
      D2[c({n*j+n*i*(m-(i+1)/2)+1}:{n*j+n*i*(m-(i+1)/2)+n}),c({n*(i+j+1)+1}:{n*(i+j+1)+n})] <- diag(n)
    }
  }
  return(D1-D2)
}

ordered_pairs_diffmat <- function(m){
  pairs <- matrix(NA_integer_, nrow = m*(m-1)/2, ncol = 2)
  idx <- 1L
  for (i in 1:(m-1)) {
    for (k in (i+1):m) {
      pairs[idx, ] <- c(i, k)
      idx <- idx + 1L
    }
  }
  pairs
}

block_idx <- function(l, B) (1 + B*(l-1)):(B*l)

# Updating alpha in ADMM
update_a <- function(K,rho,gamma,Lambda){
  K_norm <- n2_sqrt(K)
  if (Lambda/rho > K_norm ){
    a_new <- 0
  }else if (K_norm<= Lambda*(1+1/rho)) {
    a_new <- (1-(Lambda/rho)/K_norm) * K 
  }else if ( K_norm > gamma*Lambda ) {
    a_new <- K
  } else {
    a_new <- (rho*(gamma-1)*K_norm - gamma*Lambda)/(rho*(gamma-1)-1) * K / K_norm
  }
  return(a_new)
}

# Calculating the value of SCAD function
SCAD_pen <- function(var_norm, Lambda, gamma){
  #var_norm <- norm(D%*%A_vec[group],type="2")
  if ( var_norm <= Lambda){
    pen_value <- Lambda * var_norm
  } else if (var_norm <= gamma*Lambda){
    pen_value <- (var_norm^2-2*gamma*Lambda*var_norm+Lambda^2)/(2*(1-gamma))
  } else {
    pen_value <- Lambda^2 * (gamma+1) /2
  }
  return(pen_value)
}

cluster_from_a <- function(a, m, eps_fuse = .Machine$double.eps){
  B <- m - 1
  pairs <- ordered_pairs_diffmat(m)
  
  # union-find
  parent <- 1:m
  findp <- function(x){
    while(parent[x] != x) x <- parent[x]
    x
  }
  unionp <- function(x, y){
    rx <- findp(x); ry <- findp(y)
    if (rx != ry) parent[ry] <<- rx
  }
  
  for (l in 1:nrow(pairs)) {
    idx <- (1 + B*(l-1)):(B*l)
    if (sqrt(sum(a[idx]^2)) <= eps_fuse) {
      unionp(pairs[l,1], pairs[l,2])
    }
  }
  
  roots <- vapply(1:m, findp, numeric(1))
  split(1:m, roots)
}

refit_A_by_groups_mean <- function(A, groups, eps = .Machine$double.eps, renormalize = TRUE) {
  A_new <- A
  m <- ncol(A)
  
  for (g in groups) {
    
    rowG <- colMeans(A[g, , drop = FALSE])
    
    if (renormalize) {
      rowG <- pmax(rowG, eps)
      rowG <- rowG / sum(rowG)
    }
    
    A_new[g, ] <- matrix(rowG, nrow = length(g), ncol = m, byrow = TRUE)
  }
  
  A_new
}
