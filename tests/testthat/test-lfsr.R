test_that("step_sign_probs integrates a step function correctly", {
  ssp <- cause:::step_sign_probs
  # Bins entirely on one side of zero
  expect_equal(ssp(c(-2, -1, 0, 1), c(-1, 0, 1, 2), c(0.1, 0.2, 0.3, 0.4)),
               c(neg = 0.3, pos = 0.7))
  # A bin straddling zero is split by length: [-1, 3) has 1/4 of its length below 0
  expect_equal(ssp(c(-1), c(3), c(1)), c(neg = 0.25, pos = 0.75))
  # Unnormalized masses are normalized
  expect_equal(ssp(c(-1, 0), c(0, 1), c(2, 6)), c(neg = 0.25, pos = 0.75))
  # Input checks
  expect_error(ssp(c(0, 1), c(1), c(1, 1)))
  expect_error(ssp(c(1), c(0), c(1)))
  expect_error(ssp(c(0), c(1), c(-1)))
})

test_that("cause_lfsr returns the smaller tail probability", {
  # Symmetric posterior: lfsr = 0.5
  fit <- fake_post(c(-1, 0), c(0, 1), c(0.5, 0.5))
  expect_equal(cause_lfsr(fit), 0.5)
  # Mostly positive posterior
  fit <- fake_post(c(-1, 0, 1), c(0, 1, 2), c(0.05, 0.45, 0.5))
  expect_equal(cause_lfsr(fit), 0.05)
  # Mostly negative posterior gives the same answer when mirrored
  fit_neg <- fake_post(c(-2, -1, 0), c(-1, 0, 1), c(0.5, 0.45, 0.05))
  expect_equal(cause_lfsr(fit_neg), 0.05)
  # All mass on one side
  fit <- fake_post(c(0.1, 0.2), c(0.2, 0.3), c(0.5, 0.5))
  expect_equal(cause_lfsr(fit), 0)
})

test_that("cause_lfsr result is between 0 and 0.5 for random posteriors", {
  set.seed(1)
  for(i in 1:20){
    br <- sort(runif(11, -1, 1))
    fit <- fake_post(br[-11], br[-1], rexp(10))
    l <- cause_lfsr(fit)
    expect_gte(l, 0)
    expect_lte(l, 0.5)
  }
})

test_that("cause_lfsr picks the requested parameter", {
  fit <- fake_post(c(-1, 0), c(0, 1), c(0.2, 0.8), param = "gamma")
  eta <- fit$marge_post[[1]]
  eta$post <- c(0.9, 0.1)
  fit$marge_post <- list(fit$marge_post[[1]], eta)
  fit$params <- c("gamma", "eta")
  expect_equal(cause_lfsr(fit), 0.2)
  expect_equal(cause_lfsr(fit, "eta"), 0.1)
})

test_that("cause_lfsr uses the causal fit of a cause object", {
  causal <- fake_post(c(-1, 0), c(0, 1), c(0.3, 0.7))
  sharing <- fake_post(c(-1, 0), c(0, 1), c(0.5, 0.5), param = "eta")
  res <- structure(list(sharing = sharing, causal = causal), class = "cause")
  expect_equal(cause_lfsr(res), 0.3)
})

test_that("cause_lfsr gives informative errors", {
  sharing <- fake_post(c(-1, 0), c(0, 1), c(0.5, 0.5), param = "eta")
  expect_error(cause_lfsr(sharing), "not estimated")
  expect_error(cause_lfsr(list()), "cause or cause_post")
  expect_error(cause_lfsr(sharing, c("eta", "q")))
})
