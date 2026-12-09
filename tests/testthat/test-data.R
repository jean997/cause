test_that("new_cause_data validates required columns", {
  X <- data.frame(snp = "rs1", beta_hat_1 = 0.1, seb1 = 0.01,
                  beta_hat_2 = 0.2, seb2 = 0.02)
  cd <- new_cause_data(X)
  expect_s3_class(cd, "cause_data")
  expect_s3_class(cd, "data.frame")
  expect_error(new_cause_data(X[, -2]))
  expect_error(new_cause_data(list(a = 1)))
})

test_that("new_cause_data_fit validates required columns", {
  X <- data.frame(snp = "rs1", beta_hat_1 = 0.1, seb1 = 0.01,
                  beta_hat_2 = 0.2, seb2 = 0.02, delta_elpd = 0,
                  prob_Z1_sharing = 0.5, prob_Z1_causal = 0.5)
  expect_s3_class(new_cause_data_fit(X), "cause_data_fit")
  expect_error(new_cause_data_fit(X[, names(X) != "delta_elpd"]))
})

test_that("gwas_merge aligns alleles and drops ambiguous or mismatched variants", {
  X1 <- data.frame(rsid = c("rs1", "rs2", "rs3", "rs4", "rs5"),
                   b = c(0.1, 0.2, 0.3, 0.4, 0.5),
                   s = 0.01,
                   ea = c("A", "G", "A", "T", "A"),
                   oa = c("G", "A", "T", "C", "C"),
                   stringsAsFactors = FALSE)
  X2 <- data.frame(snp = c("rs1", "rs2", "rs3", "rs4", "rs5"),
                   beta = c(1, 2, 3, 4, 5),
                   se = 0.02,
                   A1 = c("A", "A", "A", "A", "A"),
                   A2 = c("G", "G", "T", "G", "G"),
                   stringsAsFactors = FALSE)
  out <- utils::capture.output(expect_no_warning(
    X <- gwas_merge(X1, X2, snp_name_cols = c("rsid", "snp"),
                    beta_hat_cols = c("b", "beta"), se_cols = c("s", "se"),
                    A1_cols = c("ea", "A1"), A2_cols = c("oa", "A2"))
  ))
  expect_s3_class(X, "cause_data")
  # rs3 is A/T (ambiguous); rs5 is A/C in X1 but A/G in X2 (mismatch)
  expect_setequal(X$snp, c("rs1", "rs2", "rs4"))
  X <- X[order(X$snp), ]
  # rs2: effect allele G in X1, flipped so A is the effect allele
  expect_equal(X$beta_hat_1[1:2], c(0.1, -0.2))
  # rs4: T/C is the strand flip of A/G, and T (the effect allele) becomes A,
  # so the sign is kept
  expect_equal(X$beta_hat_1[3], 0.4)
  expect_equal(X$beta_hat_2, c(1, 2, 4))
  expect_true(all(X$A1 == "A"))
  expect_equal(X$p1, 2*pnorm(-abs(X$beta_hat_1/X$seb1)))
})

test_that("eta_gamma_prior gives the requested tail probability", {
  X <- sim_cause_data(p = 2000, gamma = 0.3, seed = 5)
  sigma <- cause:::eta_gamma_prior(X, prob = 0.05)
  pv <- 2*pnorm(-abs(X$beta_hat_1/X$seb1))
  z <- max(abs(X$beta_hat_2/X$beta_hat_1)[pv < 1e-3])
  expect_gt(sigma, 0)
  expect_equal(2*pnorm(-z, sd = sigma), 0.05, tolerance = 1e-3)
})

test_that("gwas_format renames columns, removes bad variants and gives no warnings", {
  X <- data.frame(id = c("rs1", "rs2", "rs3", "rs3", "rs4", "rs5"),
                  b = c(0.1, -0.2, 0.3, 0.3, 0.4, 0.5),
                  s = c(0.01, 0.02, 0.01, 0.01, 0.01, 0.05),
                  a1 = c("a", "G", "A", "A", "C", "N"),
                  a2 = c("g", "A", "C", "C", "G", "A"),
                  chr = 1, bp = 1:6, n = 1000,
                  stringsAsFactors = FALSE)
  expect_no_warning(
    out <- utils::capture.output(
      Y <- gwas_format(X, snp = "id", beta_hat = "b", se = "s", A1 = "a1", A2 = "a2",
                       chrom = "chr", pos = "bp", sample_size = "n")
    )
  )
  expect_named(Y, c("chrom", "pos", "snp", "A1", "A2", "beta_hat", "se",
                    "p_value", "sample_size"))
  # rs3 is duplicated, rs4 is ambiguous (C/G), rs5 has an illegal allele
  expect_equal(Y$snp, c("rs1", "rs2"))
  expect_true(all(Y$A1 == "A"))
  expect_equal(Y$beta_hat, c(0.1, 0.2))
  expect_equal(Y$p_value, 2*pnorm(-abs(Y$beta_hat/Y$se)))
  expect_equal(Y$sample_size, c(1000, 1000))
  expect_true(any(grepl("Removing  1  variants with illegal alleles", out)))
})

test_that("gwas_format handles optional columns and writes output files", {
  X <- data.frame(snp = c("rs1", "rs2"), beta_hat = c(0.1, 0.2), se = 0.01,
                  A1 = c("A", "G"), A2 = c("G", "A"), pv = c(0.5, 0.01),
                  stringsAsFactors = FALSE)
  out <- utils::capture.output(
    Y <- gwas_format(X, snp = "snp", beta_hat = "beta_hat", se = "se",
                     A1 = "A1", A2 = "A2", p_value = "pv", sample_size = 500)
  )
  expect_true(all(is.na(Y$chrom)) && all(is.na(Y$pos)))
  expect_equal(Y$p_value, c(0.5, 0.01))
  expect_equal(Y$sample_size, c(500, 500))

  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f))
  expect_no_warning(
    out <- utils::capture.output(
      res <- gwas_format(X, snp = "snp", beta_hat = "beta_hat", se = "se",
                         A1 = "A1", A2 = "A2", output_file = f)
    )
  )
  expect_null(res)
  Z <- read_standard_format(f, progress = FALSE)
  expect_equal(Z$snp, c("rs1", "rs2"))
  expect_equal(Z$beta_hat, c(0.1, -0.2))

  expect_error(gwas_format(X, snp = "snp", beta_hat = "beta_hat"), "required")
})
