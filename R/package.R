#' CAUSE
#'
#' Implementation of CAUSE described in Morrison et al. (2020)
#'
#' @author Jean Morrison <jvmorr@umich.edu>
#' @import purrr tidyr mixsqp dplyr ashr ggplot2
#' @importFrom scales muted
#' @importFrom matrixStats logSumExp
#' @importFrom intervals Intervals interval_overlap
#' @importFrom gridExtra arrangeGrob tableGrob
#' @importFrom loo loo loo_compare
#' @importFrom Rcpp sourceCpp
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom readr read_tsv write_tsv
#' @importFrom stats dbeta dnorm integrate optimize pbeta pnorm runif sd
#' @importFrom utils download.file modifyList
#' @useDynLib cause
#' @keywords internal
"_PACKAGE"

# Column names used with non-standard evaluation in dplyr and ggplot2 code.
# Declared here so R CMD check does not report them as undefined globals.
utils::globalVariables(c(
  ".", "A1", "A1.x", "A1.y", "A1flp", "A2", "A2.x", "A2.y", "A2flp",
  "begin", "beta_hat", "beta_hat_1", "beta_hat_2", "colsnp", "delta_elpd",
  "dist", "end", "flip_strand", "log_lik", "log_post", "log_prior", "log_volume",
  "m1", "m2", "med", "mid", "model1", "model2", "p", "p1", "p2", "p_value",
  "param", "pdf", "post", "prior", "pval1", "pval_m", "r2", "rowsnp", "se",
  "se_delta_elpd", "seb1", "seb2", "snp", "width", "z"
))
