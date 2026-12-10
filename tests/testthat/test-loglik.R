# Bivariate normal log density, written out by hand
dbvn_log <- function(x1, x2, v11, v22, v12){
  det <- v11*v22 - v12^2
  -log(2*pi) - 0.5*log(det) - 0.5*(v22*x1^2 - 2*v12*x1*x2 + v11*x2^2)/det
}

test_that("loglik_ij matches the bivariate normal model", {
  rho <- 0.1; g <- 0.3; gp <- 0.5; s1 <- 0.02; s2 <- 0.03
  sig1 <- 0.05; sig2 <- 0.04; b1 <- 0.04; b2 <- -0.01
  dens <- function(gg){
    dbvn_log(b1, b2, sig1^2 + s1^2, sig2^2 + (gg*sig1)^2 + s2^2,
             gg*sig1^2 + rho*s1*s2)
  }
  for(q in c(0, 0.3, 1)){
    expected <- log((1 - q)*exp(dens(g)) + q*exp(dens(g + gp)))
    expect_equal(loglik_ij(rho, g, gp, q, sig1, sig2, b1, b2, s1, s2), expected)
  }
})

test_that("loglik_ij_Z0 and loglik_ij_Z1 combine to loglik_ij", {
  args <- list(rho = 0, g = 0.2, gp = 0.4, q = 0.25, sigma1 = 0.05, sigma2 = 0.02,
               b1 = 0.03, b2 = 0.02, s1 = 0.01, s2 = 0.01)
  full <- do.call(loglik_ij, args)
  z0 <- do.call(loglik_ij_Z0, args)
  z1 <- do.call(loglik_ij_Z1, args)
  expect_equal(log(exp(z0) + exp(z1)), full)
})

test_that("loglik_mat, loglik and loglik_loo agree", {
  X <- sim_cause_data(p = 50, gamma = 0.2, seed = 2)
  grid <- sim_mix_grid()
  rho <- 0; g <- 0.2; gp <- 0.1; q <- 0.2
  lm <- loglik_mat(rho, g, gp, q, grid$S1, grid$S2,
                   X$beta_hat_1, X$beta_hat_2, X$seb1, X$seb2)
  expect_equal(dim(lm), c(50, nrow(grid)))
  expect_equal(lm[3, 2], loglik_ij(rho, g, gp, q, grid$S1[2], grid$S2[2],
                                   X$beta_hat_1[3], X$beta_hat_2[3], X$seb1[3], X$seb2[3]))

  # Per-variant log likelihood mixes over the grid
  per_snp <- apply(lm, 1, function(r) log(sum(grid$pi*exp(r))))
  ll <- loglik(rho, g, gp, q, grid$S1, grid$S2, grid$pi,
               X$beta_hat_1, X$beta_hat_2, X$seb1, X$seb2)
  expect_equal(ll, sum(per_snp))

  # loglik_loo: one column per posterior sample, one row per variant
  llo <- loglik_loo(c(g, 0), c(gp, 0), c(q, 0), rho, grid$S1, grid$S2, grid$pi,
                    X$beta_hat_1, X$beta_hat_2, X$seb1, X$seb2)
  expect_equal(dim(llo), c(50, 2))
  expect_equal(llo[, 1], per_snp)
})
