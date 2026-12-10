make_joint_post <- function(){
  # Two parameters on a 2 x 2 grid with known probabilities
  jp <- expand.grid(gammastart = c(-1, 0), qstart = c(0, 0.5))
  jp$gammastop <- jp$gammastart + 1
  jp$qstop <- jp$qstart + 0.5
  jp$gamma <- (jp$gammastart + jp$gammastop)/2
  jp$q <- (jp$qstart + jp$qstop)/2
  jp$log_post <- log(c(0.1, 0.4, 0.2, 0.3))
  jp
}

test_that("samp_from_grid returns samples of the right shape within bins", {
  set.seed(1)
  jp <- make_joint_post()
  s <- samp_from_grid(jp, c("gamma", "q"), 500)
  expect_s3_class(s, "data.frame")
  expect_equal(dim(s), c(500, 2))
  expect_named(s, c("gamma", "q"))
  expect_true(all(s$gamma >= -1 & s$gamma <= 1))
  expect_true(all(s$q >= 0 & s$q <= 1))
})

test_that("samp_from_grid samples bins in proportion to posterior mass", {
  set.seed(2)
  jp <- make_joint_post()
  s <- samp_from_grid(jp, c("gamma", "q"), 20000)
  # P(gamma > 0) = 0.4 + 0.3
  expect_equal(mean(s$gamma > 0), 0.7, tolerance = 0.02)
  # P(q > 0.5) = 0.2 + 0.3
  expect_equal(mean(s$q > 0.5), 0.5, tolerance = 0.02)
})

test_that("samp_from_grid errors when columns are missing", {
  jp <- make_joint_post()
  expect_error(samp_from_grid(jp, "eta", 10))
  expect_error(samp_from_grid(jp[, names(jp) != "log_post"], "gamma", 10))
  expect_error(samp_from_grid(jp[, names(jp) != "qstop"], "q", 10))
})
