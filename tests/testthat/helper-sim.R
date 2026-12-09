# Helpers for simulating data under the CAUSE model.

# A small fixed mixture grid for the joint distribution of direct effects.
# The first row is the null component.
sim_mix_grid <- function(){
  grid <- data.frame(S1 = c(0, 0.05, 0,    0.05),
                     S2 = c(0, 0,    0.05, 0.05),
                     pi = c(0.7, 0.15, 0.1, 0.05))
  structure(grid, class = c("cause_grid", "data.frame"))
}

# A cause_params object with known (rather than estimated) nuisance parameters.
sim_params <- function(rho = 0, converged = TRUE){
  structure(list(rho = rho, pi = sim_mix_grid()$pi, mix_grid = sim_mix_grid(),
                 converged = converged),
            class = "cause_params")
}

# Simulate summary statistics from the CAUSE likelihood.
# Each variant picks a mixture component, and with probability q acts through U.
sim_cause_data <- function(p = 3000, gamma = 0, eta = 0, q = 0, rho = 0,
                           se1 = 0.01, se2 = 0.01, seed = 1){
  set.seed(seed)
  grid <- sim_mix_grid()
  k <- sample(seq(nrow(grid)), size = p, replace = TRUE, prob = grid$pi)
  Z <- rbinom(p, 1, q)
  alpha1 <- rnorm(p, 0, grid$S1[k])
  alpha2 <- rnorm(p, 0, grid$S2[k])
  beta1 <- alpha1
  beta2 <- alpha2 + gamma*alpha1 + Z*eta*alpha1
  # Correlated sampling error
  e1 <- rnorm(p)
  e2 <- rho*e1 + sqrt(1 - rho^2)*rnorm(p)
  X <- data.frame(snp = paste0("rs", seq(p)),
                  beta_hat_1 = beta1 + se1*e1, seb1 = se1,
                  beta_hat_2 = beta2 + se2*e2, seb2 = se2,
                  stringsAsFactors = FALSE)
  cause::new_cause_data(X)
}

# Build a minimal cause_post object with a single marginal step-function posterior.
fake_post <- function(begin, end, post, param = "gamma"){
  marge <- data.frame(begin = begin, end = end) %>%
    dplyr::mutate(width = end - begin, mid = begin + width/2)
  marge$prior <- 1/length(begin)
  marge$post <- post
  structure(list(joint_post = NULL, marge_post = list(marge), params = param),
            class = "cause_post")
}

# Run CAUSE once on simulated data and cache the result for the session, since fitting
# is the slowest part of the suite.
.cause_cache <- new.env()
cached_cause_fit <- function(){
  if(is.null(.cause_cache$res)){
    X <- sim_cause_data(p = 1000, gamma = 0.4, seed = 3)
    set.seed(10)
    out <- utils::capture.output(
      res <- cause::cause(X, param_ests = sim_params(), pval_thresh = 1e-3,
                         n_start_gamma_eta = 11, n_start_q = 5)
    )
    .cause_cache$X <- X
    .cause_cache$res <- res
  }
  .cause_cache$res
}
