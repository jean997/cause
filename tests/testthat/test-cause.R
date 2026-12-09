# End-to-end tests of cause() on simulated data. These fit the full model, which
# takes roughly half a minute, so the fit is cached across tests and skipped on CRAN.

test_that("cause() checks its inputs", {
  X <- sim_cause_data(p = 500, seed = 7)
  expect_error(cause(X, param_ests = list()), "cause_params")
  expect_error(cause(X, param_ests = sim_params(converged = FALSE)), "did not converge")
  expect_error(cause(X, param_ests = sim_params(), variants = "not_a_snp"),
               "Not all `variants`")
  # Large p-values and no threshold
  expect_error(cause(X, param_ests = sim_params()), "large p-values")
  # Too few strong exposure variants
  Xweak <- X
  Xweak$beta_hat_1 <- Xweak$seb1*0.1
  expect_error(utils::capture.output(cause(Xweak, param_ests = sim_params(), pval_thresh = 0.5)),
               "fewer than 5")
})

test_that("cause() returns a well formed object", {
  skip_on_cran()
  res <- cached_cause_fit()
  expect_s3_class(res, "cause")
  expect_named(res, c("sharing", "causal", "elpd", "loos", "data",
                      "sigma_g", "qalpha", "qbeta"))
  expect_s3_class(res$sharing, "cause_post")
  expect_s3_class(res$causal, "cause_post")
  expect_setequal(res$sharing$params, c("eta", "q"))
  expect_setequal(res$causal$params, c("gamma", "eta", "q"))
  expect_s3_class(res$data, "cause_data_fit")

  # Marginal posteriors are probability distributions
  for(fit in list(res$sharing, res$causal)){
    for(m in fit$marge_post){
      expect_equal(sum(m$post), 1, tolerance = 1e-3)
      expect_true(all(m$end > m$begin))
    }
    expect_equal(sum(exp(fit$joint_post$log_post)), 1, tolerance = 1e-3)
  }
  expect_true(all(res$data$prob_Z1_sharing >= 0 & res$data$prob_Z1_sharing <= 1))
  expect_true(all(res$data$prob_Z1_causal >= 0 & res$data$prob_Z1_causal <= 1))
})

test_that("cause() elpd table is consistent with the pointwise loo values", {
  skip_on_cran()
  res <- cached_cause_fit()
  elpd <- res$elpd
  expect_s3_class(elpd, "cause_elpd")
  expect_equal(elpd$model1, c("null", "null", "sharing"))
  expect_equal(elpd$model2, c("sharing", "causal", "causal"))
  expect_equal(elpd$z, elpd$delta_elpd/elpd$se_delta_elpd)

  # sharing vs causal from the stored pointwise values
  d <- res$loos$sharing$pointwise[, "elpd_loo"] - res$loos$causal$pointwise[, "elpd_loo"]
  row <- elpd$model1 == "sharing" & elpd$model2 == "causal"
  expect_equal(elpd$delta_elpd[row], sum(d), tolerance = 1e-8)
  expect_equal(elpd$se_delta_elpd[row], sqrt(length(d))*sd(d), tolerance = 1e-8)
  expect_equal(res$data$delta_elpd, unname(d))

  # recompute_elpd_table reproduces the table
  out <- recompute_elpd_table(res)
  expect_s3_class(out, "cause_elpd")
  for(col in c("model1", "model2", "delta_elpd", "se_delta_elpd", "z")){
    expect_equal(out[[col]], elpd[[col]])
  }
})

test_that("cause() recovers a causal effect from simulated data", {
  skip_on_cran()
  res <- cached_cause_fit()
  s <- summary(res)
  expect_s3_class(s, "cause_summary")
  # Data were simulated with gamma = 0.4 and no shared factor
  gamma_q <- s$quants[[2]][, "gamma"]
  expect_true(gamma_q[2] < 0.4 && gamma_q[3] > 0.4)
  expect_lt(s$p, 0.05)
  expect_lt(cause_lfsr(res), 1e-4)
  expect_equal(cause_lfsr(res), cause_lfsr(res$causal))
  expect_output(print(s), "p-value")
  expect_equal(s$lfsr_gamma, cause_lfsr(res$causal, param = "gamma"))
  expect_output(print(s), "Local false sign rate for gamma")

  sp <- summary(res$causal)
  expect_s3_class(sp, "summary_cause_post")
  expect_equal(sp$quants, s$quants[[2]])
})

test_that("in_sample_elpd_loo handles unnamed fits and variant subsets", {
  skip_on_cran()
  res <- cached_cause_fit()
  X <- new_cause_data(res$data)
  fit0 <- structure(list(joint_post = NULL, rho = res$sharing$rho,
                         mix_grid = res$sharing$mix_grid), class = "cause_post")
  set.seed(1)
  out <- in_sample_elpd_loo(X, list(fit0, res$sharing, res$causal), nsamps = 200)
  expect_equal(out$mods$model1, c(1, 1, 2))
  expect_equal(out$mods$model2, c(2, 3, 3))
  expect_null(out$loos[[1]])

  set.seed(1)
  vars <- X$snp[1:40]
  out2 <- in_sample_elpd_loo(X, list(sharing = res$sharing, causal = res$causal),
                             variants = vars, nsamps = 200)
  expect_equal(nrow(out2$loos$sharing$pointwise), 40)
  expect_error(in_sample_elpd_loo(X, list(res$sharing, res$causal), variants = "nope"),
               "Not all")
  expect_error(in_sample_elpd_loo(X, list(res$sharing)))
})

test_that("plot methods run for cause and cause_post objects", {
  skip_on_cran()
  res <- cached_cause_fit()
  expect_s3_class(plot(res$causal), "ggplot")
  expect_s3_class(plot(res$sharing, type = "data", data = res$data, pval_thresh = 1e-3), "ggplot")
  plts <- plot(res, intern = TRUE)
  expect_length(plts, 4)
  plts <- plot(res, type = "data", intern = TRUE, pval_thresh = 1e-3)
  expect_length(plts, 3)
})
