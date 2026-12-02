# Transition M-steps shared by the original EM and negative-binomial fits.
source("code/Functions/Transition_Functions.R", local = TRUE)
source("code/Functions/SCAD_Functions.R", local = TRUE)

# U[[1]] contains summed posterior counts at the first position of each sequence.
# V_sum contains expected transition counts, and tot_time counts observations.
mle_transition <- function(A, U, V_sum, tot_time) {
  m <- nrow(A)
  A_vec <- as.vector(t(A[,c(1:(m-1))]))

  # Learning rate of the backtracking in newton's method
  beta <- 0.5
  # Step size of Log-Barrier method
  LB_par <- 1e6
  # Initial step size of Log-Barrier method
  t_0 <- 1
  while (m*(m-1)/LB_par > 1e-12) {
    NM_step <- 1
    e2 <- 1
    # Newton's method
    while (e2 > 1e-15) {
      NM_step <- NM_step+1

      if(NM_step == 2){
        grad_value <- grad_LB(A_vec, U,V_sum, tot_time,LB_par)
        hess <- hessian_nonpen(A_vec, V_sum, LB_par,m,tot_time)
        hess_grad <- tryCatch({
          R <- chol(hess)
          backsolve(R, forwardsolve(t(R), grad_value))
        }, error = function(e) {
          tryCatch({
            solve(hess, grad_value)
          }, error = function(e) {
            hess_inv <- tryCatch({chol2inv(chol(hess))},
                                 error = function(e) { tryCatch({armaInv(hess)},
                                                                error = function(e) { return(inv_svd(hess)) }
                                 ) }
            )
            hess_inv %*% grad_value
          }
          )

        })
      }
      if (sum(grad_value * hess_grad)/2 < 1e-15) { break }
      BLS <- 1
      t <- t_0
      BLSTEP <- 0
      pre_gfunc <- g_func_ori(A_vec, U,V_sum,tot_time)+ LB_term(A_vec,LB_par,m)
      while (BLS == 1) {
        BLSTEP <- BLSTEP+1
        A_vec_new <- A_vec - t * as.vector(hess_grad)
        if (is.na(sum(log(vec2mat(A_vec_new,m))))) {
          t <- t*beta
          BLS <- 1
          next
        }
        # Backtracking line search
        LHS <- g_func_ori(A_vec_new, U,V_sum,tot_time) + LB_term(A_vec_new,LB_par,m)
        RHS <- pre_gfunc-t*sum(grad_value*hess_grad)*0.5

        if(LHS<=RHS){
          BLS <- 0
        }
        t <- t*beta
      }

      grad_new <- grad_LB(A_vec_new, U,V_sum, tot_time, LB_par)
      hess <- hessian_nonpen(A_vec_new, V_sum, LB_par,m,tot_time)
      hess_grad <- tryCatch({
        R <- chol(hess)
        backsolve(R, forwardsolve(t(R), grad_new))
      }, error = function(e) {
        tryCatch({
          solve(hess, grad_new)
        }, error = function(e) {
          hess_inv <- tryCatch({chol2inv(chol(hess))},
                               error = function(e) { tryCatch({armaInv(hess)},
                                                              error = function(e) { return(inv_svd(hess)) }
                               ) }
          )
          hess_inv %*% grad_new
        }
        )

      })
      #Stopping criteria for newton's method
      e2 <- sum(grad_new * hess_grad)/2

      A_vec <- A_vec_new
      grad_value <- grad_new
      if (NM_step > 1e3) {
        break
      }
    }
    LB_par <- LB_par * 100
  }



  A <- matrix(A_vec,ncol=(m-1), byrow = TRUE)
  B <- 1-matrix(apply(A, MARGIN = 1, sum), nrow=m)
  A <- cbind(A, B)
  A
}

# Active Newton direction for differences between every pair of transition rows.
group_fused_newton_direction <- function(A_vec, V_sum, rho, LB_par, m, tot_time,
                                         active, gradient) {
  q <- m - 1L
  probabilities <- matrix(A_vec, nrow = m, byrow = TRUE)
  last <- 1 - rowSums(probabilities)
  barrier <- 1 / LB_par
  d <- (V_sum[, seq_len(q), drop = FALSE] / tot_time + barrier) / probabilities^2
  c_last <- (V_sum[, m] / tot_time + barrier) / last^2

  # The original code stacks each row consecutively. Embed its active coordinates
  # in an m x q matrix, with zero movement on the other coordinates.
  included <- seq_along(A_vec) %in% active
  included <- matrix(included, nrow = m, byrow = TRUE)
  rhs <- numeric(length(A_vec))
  rhs[active] <- gradient
  rhs <- matrix(rhs, nrow = m, byrow = TRUE)
  coupling <- m * rho
  weights <- 1 / (d + coupling)
  weights[!included] <- 0
  denom <- 1 / c_last + rowSums(weights)
  anchor_index <- cbind(seq_len(m), max.col(weights, ties.method = "first"))

  # Apply the inverse of each active diagonal-plus-rank-one row block.
  # Centering at the largest weight limits cancellation near the simplex boundary.
  apply_blocks <- function(b) {
    anchor <- b[anchor_index]
    centered <- b - anchor
    adjustment <- (anchor / c_last - rowSums(weights * centered)) / denom
    weights * (centered + adjustment)
  }

  row_direction <- apply_blocks(rhs)
  # All rows share one q-vector. Form its Schur complement without subtracting
  # nearly equal diagonal terms 1/(m*rho) and 1/(d + m*rho).
  diagonal <- matrix(1 / coupling, nrow = m, ncol = q)
  diagonal[included] <- (d[included] / (d[included] + coupling)) / coupling
  schur <- diag(colSums(diagonal), nrow = q) + crossprod(weights / sqrt(denom))
  shared <- base::solve(schur, colSums(row_direction), tol = 0)
  row_direction <- row_direction + apply_blocks(matrix(shared, m, q, byrow = TRUE))
  as.vector(t(row_direction))[active]
}

mple_transition <- function(A, U, V_sum, tot_time, Lambda, penalty_type) {
  m <- nrow(A)
  A_vec <- as.vector(t(A[,c(1:(m-1))]))

  if (penalty_type %in% c("group_fused_scad", "fused_scad", "group_fused_lasso")) {

    # Pairwise-Differential matrix
    D <- diff_mat(m, (m-1))
    tDD <- t(D) %*% D

    # initial alpha and beta in ADMM
    a <- D %*% A_vec
    b <- rep(0, length = nrow(D))

  } else if (penalty_type %in% c("group_scad", "scad")) {

    D <- diag(m*(m-1))
    tDD <- diag(m*(m-1))

    # initial alpha and beta in ADMM
    a <- A_vec
    b <- rep(0, length = m*(m-1))

  } else {
    stop("Unknown penalty_type")
  }


  # Both Newton updates use this solve with the current A_vec, rho and barrier.
  # Keep the legacy dense path for other penalties and as a numerical fallback.
  solve_active_direction <- function(gradient, first_inverse, second_inverse) {
    if (penalty_type == "group_fused_scad") {
      direction <- tryCatch(
        group_fused_newton_direction(A_vec, V_sum, rho, LB_par, m, tot_time,
                                     Update_ind, gradient),
        error = function(e) NULL
      )
      if (!is.null(direction) && all(is.finite(direction))) return(direction)
    }
    hess <- hessian(A_vec, V_sum, rho, LB_par, m, tot_time)
    hess <- hess[Update_ind, Update_ind, drop = FALSE]
    tryCatch({
      R <- chol(hess)
      backsolve(R, forwardsolve(t(R), gradient))
    }, error = function(e) {
      tryCatch(solve(hess, gradient), error = function(e) {
        inverse <- tryCatch(chol2inv(chol(hess)), error = function(e) {
          tryCatch(first_inverse(hess), error = function(e) second_inverse(hess))
        })
        inverse %*% gradient
      })
    })
  }

  # Step for ADMM
  ADMM_step <- 0

  # SCAD parameter
  gamma <- 3.7

  # Step size for ADMM
  rho <- max(5*Lambda,1.1/(gamma-1))
  NM_step_seq <- seq()

  # Perform ADMM
  for (ad in c(1:100)) {
    ADMM_step <- ADMM_step+1
    NM_step <- 1
    e2 <- 1


    # Learning rate of the backtracking in newton's method
    beta <- 0.5
    # Step size of Log-Barrier method
    LB_par <- 1e10
    # Initial step size of Log-Barrier method
    t_0 <- 1
    # Pre-calculated value for efficient calculation.
    Dab <- t(D) %*% (a-b)

    ### Update A_vec ###
    if(ad==1){
      DA <- as.numeric(D %*% A_vec)   # cache D %*% A_vec
    }


    while (m*(m-1)/LB_par > 1e-14) {

      NM_step <- 1
      e2 <- 1
      previous_ind <- NULL

      while (e2 > 1e-15) {
        NM_step <- NM_step + 1
        Update_ind <- which(A_vec > 1e-6)
        if (!length(Update_ind)) break

        # A Newton direction is valid only for the coordinates used to solve it.
        if (!identical(Update_ind, previous_ind)) {
          previous_ind <- Update_ind
          grad_value <- grad_LB(A_vec, U, V_sum, tot_time, LB_par) + rho*(tDD %*% A_vec - Dab)
          # Previous dense update (kept here for comparison).
          # hess <- hessian(A_vec, V_sum, rho, LB_par, m, tot_time)

          # grad_value <- grad_value[Update_ind]
          # hess <- hess[Update_ind, Update_ind, drop = FALSE]

          # hess_grad <- tryCatch({
          #   R <- chol(hess)
          #   backsolve(R, forwardsolve(t(R), grad_value))
          # }, error = function(e) {
          #   tryCatch({
          #   solve(hess, grad_value)
          #   }, error = function(e) {
          #     hess_inv <- tryCatch({chol2inv(chol(hess))},
          #                          error = function(e) { tryCatch({inv_svd(hess)},
          #                                                         error = function(e) { return(armaInv(hess)) }
          #                          ) }
          #     )
          #     hess_inv %*% grad_value
          #     }
          #   )

          # })
          grad_value <- grad_value[Update_ind]
          hess_grad <- solve_active_direction(grad_value, inv_svd, armaInv)
        }

        step <- as.numeric(hess_grad)               # Newton direction on active set
        gtd  <- 0.5 * sum(grad_value * step)        # RHS

        if (gtd < 1e-15) break

        # full step vector (inactive=0) : D %*% step_full one time
        step_full <- numeric(length(A_vec))
        step_full[Update_ind] <- step

        # residual r = D A_vec - a + b
        r <- DA - a + b
        r2 <- drop(crossprod(r))                    # ||r||^2

        # u = D step_full
        u <- as.numeric(D %*% step_full)
        ru <- drop(crossprod(r, u))                 # r^T u
        u2 <- drop(crossprod(u))                    # ||u||^2

        pre_gfunc <- g_func_ori(A_vec, U, V_sum, tot_time) +
          (rho/2) * r2 +
          LB_term(A_vec, LB_par, m)

        accepted <- FALSE
        t <- t_0
        beta <- 0.5

        repeat {
          A_vec_new <- A_vec
          A_vec_new[Update_ind] <- A_vec[Update_ind] - t * step

          pen2 <- r2 - 2*t*ru + (t*t)*u2
          if (pen2 < 0) pen2 <- 0

          LHS <- g_func_ori(A_vec_new, U, V_sum, tot_time) +
            (rho/2) * pen2 +
            LB_term(A_vec_new, LB_par, m)

          RHS <- pre_gfunc - t * gtd

          if (is.finite(LHS) && (LHS <= RHS)) {
            accepted <- TRUE
            break
          }

          t <- t * beta
          if (t < 1e-12) break
        }

        if (!accepted) break

        # accept step
        A_vec <- A_vec_new
        DA <- DA - t * u

        grad_new <- grad_LB(A_vec, U, V_sum, tot_time, LB_par) + rho*(tDD %*% A_vec - Dab)
        # Previous dense update (kept here for comparison).
        # hess <- hessian(A_vec, V_sum, rho, LB_par, m, tot_time)

        # grad_new <- grad_new[Update_ind]
        # hess <- hess[Update_ind, Update_ind, drop = FALSE]

        # hess_grad <- tryCatch({
        #   R <- chol(hess)
        #   backsolve(R, forwardsolve(t(R), grad_new))
        # }, error = function(e) {
        #   tryCatch({
        #     solve(hess, grad_new)
        #   }, error = function(e) {
        #     hess_inv <- tryCatch({chol2inv(chol(hess))},
        #                          error = function(e) { tryCatch({armaInv(hess)},
        #                                                         error = function(e) { return(inv_svd(hess)) }
        #                          ) }
        #     )
        #     hess_inv %*% grad_new
        #   }
        #   )

        # })
        grad_new <- grad_new[Update_ind]
        hess_grad <- solve_active_direction(grad_new, armaInv, inv_svd)

        e2 <- 0.5 * sum(grad_new * as.numeric(hess_grad))
        grad_value <- grad_new

        if (NM_step > 1e1) break
      }

      LB_par <- LB_par * 100
    }

    NM_step_seq <- append(NM_step_seq, (NM_step-1))

    ### Update a ###
    DA <- as.numeric(D %*% A_vec)
    a_old <- a
    GTO_variable <- (DA + b)

    if (penalty_type == "group_fused_scad") {
      for (i in c(1:(m*(m-1)/2))) {
        a[(1+(m-1)*(i-1)):((m-1)*i)] <-
          update_a(GTO_variable[(1+(m-1)*(i-1)):((m-1)*i)],
                   rho, gamma, Lambda)
      }
    } else if (penalty_type == "fused_scad") {
      ## fused SCAD (entrywise)
      a <- vapply(GTO_variable,
                  FUN = update_a,
                  FUN.VALUE = numeric(1),
                  rho = rho, gamma = gamma, Lambda = Lambda)
    } else if (penalty_type == "group_scad") {
      for (r in 1:m) {
        idx <- (1+(m-1)*(r-1)):((m-1)*r)
        a[idx] <- update_a(GTO_variable[idx], rho, gamma, Lambda)
      }

    } else if (penalty_type == "scad") {
      a <- vapply(GTO_variable, update_a, numeric(1), rho=rho, gamma=gamma, Lambda=Lambda)

    } else if (penalty_type == "group_fused_lasso") {
      for (i in c(1:(m*(m-1)/2))) {
        a[(1+(m-1)*(i-1)):((m-1)*i)] <- GTO(GTO_variable[(1+(m-1)*(i-1)):((m-1)*i)], Lambda/rho)
      }
    }

    ### Update b ###
    b <- b + DA - a

    # Values for Stopping criteria
    r <- DA - a
    s <- rho * t(D) %*% (a-a_old)

    e1_pri <- sqrt(nrow(D))*1e-6 + 1e-3 * max(n2_sqrt(DA), n2_sqrt(a))
    e1_dual <- sqrt(ncol(D))*1e-6 + 1e-3 * n2_sqrt(t(D) %*% (rho*b))
    er <- n2_sqrt(r)
    es <-n2_sqrt(s)

    # #Adaptive Penalty Parameter(B. Wohlberg 2017)
    if (ADMM_step < 50){
      if( er > es*10){
        rho <- rho*1.5
      }
      if (es > er*10){
        rho <- max(rho/1.5,1.1/(gamma-1))
      }
    }
    # After 50 steps, rho is fixed.

    #Stopping criteria
    if ((er < e1_pri && es < e1_dual)) {break}
  }
  A <- matrix(A_vec,ncol=(m-1), byrow = TRUE)
  B <- 1-matrix(apply(A, MARGIN = 1, sum), nrow=m)
  A <- cbind(A, B)

  SCAD_variable <- D %*% A_vec
  if (penalty_type == "group_fused_scad") {
    Pen <- 0
    for (i in c(1:(m*(m-1)/2))) {
      Pen <- Pen + SCAD_pen(
        n2_sqrt(SCAD_variable[(1+(m-1)*(i-1)):((m-1)*i)]),
        Lambda, gamma
      )
    }
  } else if (penalty_type == "fused_scad") {
    Pen <- sum(vapply(abs(SCAD_variable),
                      FUN = SCAD_pen,
                      FUN.VALUE = numeric(1),
                      Lambda = Lambda, gamma = gamma))
  } else if (penalty_type == "group_scad") {

    Pen <- 0
    for (i in 1:m) {
      idx <- (1+(m-1)*(i-1)):((m-1)*i)
      Pen <- Pen + SCAD_pen(n2_sqrt(SCAD_variable[idx]), Lambda, gamma)
    }

  } else if (penalty_type == "scad") {

    Pen <- sum(vapply(abs(SCAD_variable), SCAD_pen, numeric(1), Lambda=Lambda, gamma=gamma))

  } else if (penalty_type == "group_fused_lasso") {
    Pen <- 0
    for (i in c(1:(m*(m-1)/2))) {
      Pen <- Pen + n2_sqrt(SCAD_variable[(1+(m-1)*(i-1)):((m-1)*i)])*Lambda
    }

  }
  list(transition = A, a = a, penalty = Pen, ADMM_step = ADMM_step, NM_step = NM_step_seq)
}

# Calculating the hessian matrix for the newton's method(penalized estimation)
hessian <- function(A_vec, V_sum, rho, LB_par,m,tot_time) {
  q <- m - 1L
  p <- m * q
  invLB <- 1 / LB_par

  A_small <- matrix(A_vec, nrow = m, byrow = TRUE)
  A_last  <- 1 - rowSums(A_small)

  d <- (V_sum[, 1:q, drop = FALSE] / tot_time + invLB) / (A_small * A_small)
  c <- (V_sum[, m] / tot_time + invLB) / (A_last * A_last)

  hess <- matrix(0, nrow = p, ncol = p)

  # 1) Likelihood + barrier: row-wise blocks
  for (i in seq_len(m)) {
    idx <- ((i - 1L) * q + 1L):(i * q)
    hess[idx, idx] <- c[i]

    diag_pos <- idx + (idx - 1L) * p
    hess[diag_pos] <- hess[diag_pos] + d[i, ]
  }

  # 2) ADMM quadratic: for each column j, add rho*(mI - J)
  if (rho != 0) {
    for (j in seq_len(q)) {
      idx <- seq.int(j, by = q, length.out = m)  # same column across rows

      # -rho * J
      hess[idx, idx] <- hess[idx, idx] - rho

      # +rho * m * I
      diag_pos <- idx + (idx - 1L) * p
      hess[diag_pos] <- hess[diag_pos] + rho * m
    }
  }

  hess

  # hess <- matrix(0, ncol = m*(m-1), nrow = m*(m-1))
  # A1 <- vec2mat(A_vec,m)
  # for (i1 in c(1:m)) {
  #   for (j1 in c(1:(m-1))) {
  #     for (i2 in c(1:m)) {
  #       for (j2 in c(1:(m-1))) {
  #         if ( i1 == i2 && j1 == j2){
  #           hess[((i1-1)*(m-1)+j1),((i2-1)*(m-1)+j2)] <- (V_sum[i1,j1]/tot_time+1/LB_par)/(A1[i1,j1]^2)+(V_sum[i1,m]/tot_time+1/LB_par)/(A1[i1,m]^2)+rho*(m-1)
  #         } else if (i1 == i2){
  #           hess[((i1-1)*(m-1)+j1),((i2-1)*(m-1)+j2)] <- (V_sum[i1,m]/tot_time+1/LB_par)/(A1[i1,m]^2)
  #         } else if (j1 == j2){
  #           hess[((i1-1)*(m-1)+j1),((i2-1)*(m-1)+j2)] <- -rho
  #         }
  #
  #       }
  #     }
  #   }
  # }
  # return(hess)
}




#### Functions for ADMM ####
# Group Thresholding Operater
GTO <- function(x,t) {
  if (norm(x, type="2") > 0){
    return(x * max(0, 1-(t/norm(x, type="2"))))
  }
  else{
    return(x)
  }
}
