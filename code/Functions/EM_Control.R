em_initial_transition <- function(m) 0.8 * diag(m) + 0.2 / m

em_mle_control <- list(tol = 1e-6, max_step = 1000L)
em_mple_control <- list(tol = 1e-5, max_step = 30L, lambda_grid = 2^seq(-7.9, -2, 0.1))

em_relative_change <- function(previous, current, penalized = FALSE) {
  # abs(current - previous) / abs(if (penalized) current else previous)
  # A fully missing or deterministic Bernoulli sequence can have log likelihood zero.
  scale <- abs(if (penalized) current else previous)
  if (scale == 0) return(if (current == previous) 0 else Inf)
  abs(current - previous) / scale
}

em_mple_likelihood_cutoff <- function(n, m) 0.5 * log(n) * (m - 1L)^2
