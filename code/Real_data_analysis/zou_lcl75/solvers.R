# Runtime-local equivalents of the two large linear algebra operations.
# Keep the barrier sequence, line search, ADMM and all stopping rules intact.
grad_cached <- function(A_vec,U,V_sum,t,LB_par) {
  m <- nrow(V_sum)
  A <- vec2mat(A_vec,m)
  B <- Matrix::solve(diag(m)-base::t(A)+1)
  pi0 <- as.numeric(rowSums(B))
  d <- as.numeric(crossprod(B,as.numeric(U[[1]])/pi0))
  g1 <- outer(pi0,d[m]-d[-m])
  g2 <- -V_sum/A+V_sum[,m]/A[,m]
  g3 <- -1/A+1/A[,m]
  as.vector(base::t((g1+g2[,-m])/t+g3[,-m]/LB_par))
}

# Each nonpenalized Hessian block is diagonal plus rank one. Shift the
# right-hand side by its largest-weight entry to avoid cancellation.
block_h <- function(A_vec,V_sum,LB_par,m,tot_time) {
  b <- 1/LB_par
  P <- matrix(A_vec,nrow=m,byrow=TRUE)
  weights <- P^2/(V_sum[,-m,drop=FALSE]/tot_time+b)
  c_inv <- (1-rowSums(P))^2/(V_sum[,m]/tot_time+b)
  anchor <- cbind(seq_len(m),max.col(weights,ties.method="first"))
  function(rhs) {
    X <- matrix(rhs,nrow=m,byrow=TRUE)
    base <- X[anchor]
    Y <- X-base
    correction <- (base*c_inv-rowSums(weights*Y))/(c_inv+rowSums(weights))
    as.vector(t(weights*(Y+correction)))
  }
}

block_variant <- function(fn) {
  reps <- 0L
  replace_solve <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1]],as.name("<-")) && identical(e[[2]],as.name("hess_grad")) &&
        is.call(e[[3]]) && identical(e[[3]][[1]],as.name("tryCatch"))) {
      vars <- intersect(all.vars(e[[3]]),c("grad_new","grad_value"))
      stopifnot(length(vars)==1L)
      e[[3]] <- as.call(list(as.name("hess"),as.name(vars)))
      reps <<- reps+1L
      return(e)
    }
    if (length(e)>1) for (i in 2:length(e)) if (is.call(e[[i]])) e[[i]] <- replace_solve(e[[i]])
    e
  }
  body(fn) <- replace_solve(body(fn))
  stopifnot(reps==2L)
  sc <- new.env(parent=environment(fn))
  sc$hessian_nonpen <- block_h
  sc$grad_LB <- grad_cached
  environment(fn) <- sc
  fn
}

sparse_variant <- function(fn,m,record) {
  # Use the same sparse complete-pair difference matrix as PTE96.
  fn <- panel_transition(fn,m)
  environment(fn)$grad_LB <- grad_cached
  environment(fn)$record_admm <- record
  body(fn) <- substitute({
    on.exit({
      if (exists("er",inherits=FALSE) && exists("es",inherits=FALSE))
        record_admm(data.frame(admm_steps=ADMM_step,primal=er,primal_stop=e1_pri,
                               dual=es,dual_stop=e1_dual,admm_ok=er<e1_pri && es<e1_dual))
    },add=TRUE)
    ORIGINAL
  },list(ORIGINAL=body(fn)))
  fn
}

test_solve <- function() {
  set.seed(4L)
  m <- 7L
  A <- matrix(runif(m*m)+.01,m)
  A <- A/rowSums(A)
  V <- matrix(rexp(m*m)*1e3,m)
  U <- list(matrix(runif(m)))
  n <- sum(V)
  h <- as.vector(t(A[,-m]))
  g <- grad_cached(h,U,V,n,1e6)
  dense <- solve(hessian_nonpen(h,V,1e6,m,n),g)
  stopifnot(max(abs(g-grad_LB(h,U,V,n,1e6)))<1e-10,
            max(abs(dense-block_h(h,V,1e6,m,n)(g)))<1e-9,
            max(abs(block_variant(mle_transition)(A,U,V,n)-mle_transition(A,U,V,n)))<1e-8)
}
