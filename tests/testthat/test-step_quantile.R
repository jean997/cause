test_that("step_quantile matches uniform quantiles for equal steps", {
  start <- seq(0, 0.9, by = 0.1)
  stop <- start + 0.1
  p <- rep(0.1, 10)
  x <- c(0.05, 0.25, 0.5, 0.975)
  expect_equal(step_quantile(x, start, stop, p), x)
})

test_that("step_quantile interpolates within unequal steps", {
  # Mass 0.2 on [-1, 0) and 0.8 on [0, 2)
  start <- c(-1, 0)
  stop <- c(0, 2)
  p <- c(0.2, 0.8)
  expect_equal(step_quantile(0.1, start, stop, p), -0.5)
  expect_equal(step_quantile(0.2 + 0.4, start, stop, p), 1)
  # Quantiles are non-decreasing
  qs <- step_quantile(seq(0.01, 0.99, by = 0.01), start, stop, p)
  expect_true(all(diff(qs) >= 0))
})

test_that("step_quantile checks argument lengths", {
  expect_error(step_quantile(0.5, c(0, 1), c(1), c(0.5, 0.5)))
  expect_error(step_quantile(0.5, c(0, 1), c(1, 2), c(1)))
})
