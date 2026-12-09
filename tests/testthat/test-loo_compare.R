# compare_loo_pair() must give the same answer whatever version of loo is installed.
# loo < 2.10.0 returns a matrix from loo_compare(); loo >= 2.10.0 returns a data.frame
# with a `model` column. The expected values below are computed directly from the
# pointwise elpd values, which do not depend on the loo_compare() output format.

sim_loos <- function(shift, n = 50, S = 200, seed = 1){
  set.seed(seed)
  base <- matrix(rnorm(n*S, -1, 0.05), S, n)
  ll1 <- base
  ll2 <- base + matrix(rnorm(n, shift, 0.1), S, n, byrow = TRUE)
  list(l1 = suppressWarnings(loo::loo(ll1, r_eff = rep(1, n))),
       l2 = suppressWarnings(loo::loo(ll2, r_eff = rep(1, n))),
       n = n)
}

expected_diff <- function(l1, l2, n){
  d <- l1$pointwise[, "elpd_loo"] - l2$pointwise[, "elpd_loo"]
  c(est = sum(d), se = sqrt(n)*sd(d))
}

test_that("compare_loo_pair is correct when model 2 fits better", {
  x <- sim_loos(shift = 0.5)
  res <- cause:::compare_loo_pair(x$l1, x$l2)
  expect_named(res, c("est", "se"))
  expect_type(res, "double")
  expect_lt(res[["est"]], 0)
  expect_equal(res, expected_diff(x$l1, x$l2, x$n), tolerance = 1e-8)
})

test_that("compare_loo_pair is correct when model 1 fits better", {
  x <- sim_loos(shift = -0.5)
  res <- cause:::compare_loo_pair(x$l1, x$l2)
  expect_gt(res[["est"]], 0)
  expect_equal(res, expected_diff(x$l1, x$l2, x$n), tolerance = 1e-8)
})

test_that("compare_loo_pair is antisymmetric", {
  x <- sim_loos(shift = 0.2, seed = 4)
  a <- cause:::compare_loo_pair(x$l1, x$l2)
  b <- cause:::compare_loo_pair(x$l2, x$l1)
  expect_equal(a[["est"]], -b[["est"]])
  expect_equal(a[["se"]], b[["se"]])
})

test_that("loo pointwise matrix has elpd_loo in the first column", {
  # in_sample_elpd_loo and cause() use $pointwise[,1]
  x <- sim_loos(shift = 0)
  expect_equal(colnames(x$l1$pointwise)[1], "elpd_loo")
})
