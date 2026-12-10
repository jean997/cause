#'@title Local false sign rate
#'@description Compute the local false sign rate (lfsr) of a CAUSE parameter
#'(by default the causal effect, gamma) from the grid approximation of its marginal posterior.
#'@param x Either an object of class \code{cause}, in which case the posterior from the causal
#'model (\code{x$causal}) is used, or an object of class \code{cause_post}.
#'@param param Parameter to compute the lfsr for. Defaults to "gamma". Must be one of the
#'parameters estimated in the fit.
#'@details CAUSE approximates the marginal posterior of each parameter as a step function
#'(piecewise constant density) stored in \code{fit$marge_post}. Each step has a start
#'(\code{begin}), an end (\code{end}) and a posterior mass (\code{post}). This function
#'integrates that step function to get the posterior probability that the parameter is
#'negative, P(gamma < 0), and the probability that it is positive, P(gamma > 0). For a step
#'that contains zero, the mass is split in proportion to the length of the step on each side.
#'
#'The local false sign rate (Stephens, 2017) is
#'\deqn{lfsr = min(P(\gamma \ge 0 | data), P(\gamma \le 0 | data)).}
#'Because the posterior is continuous, P(gamma = 0) = 0, so lfsr is the smaller of the two
#'tail probabilities. A small lfsr means we are confident about the sign of gamma.
#'Posterior masses are normalized to sum to one before the calculation.
#'@return A single number in [0, 0.5], the local false sign rate.
#'@references Stephens, M. (2017) False discovery rates: a new deal. Biostatistics, 18(2).
#'@examples
#'\dontrun{
#'res <- cause(X = X, variants = top_vars, param_ests = params)
#'cause_lfsr(res)              # lfsr of gamma under the causal model
#'cause_lfsr(res$causal, "eta")
#'}
#'@export
cause_lfsr <- function(x, param = "gamma"){
  if(inherits(x, "cause")){
    fit <- x$causal
  }else if(inherits(x, "cause_post")){
    fit <- x
  }else{
    stop("`x` must be an object of class cause or cause_post.", call. = FALSE)
  }
  stopifnot(is.character(param) && length(param) == 1)
  if(!param %in% fit$params){
    stop("Parameter `", param, "` is not estimated in this fit. ",
         "Available parameters: ", paste(fit$params, collapse = ", "), call. = FALSE)
  }
  marge <- fit$marge_post[[which(fit$params == param)]]
  p <- step_sign_probs(marge$begin, marge$end, marge$post)
  return(min(p[["neg"]], p[["pos"]]))
}

#'@title Sign probabilities for a step function density
#'@param begin,end Vectors of step starts and stops
#'@param post Vector of posterior mass in each step
#'@return Named vector with elements neg = P(x < 0) and pos = P(x > 0)
#'@noRd
step_sign_probs <- function(begin, end, post){
  stopifnot(length(begin) == length(end) && length(end) == length(post))
  stopifnot(all(end > begin))
  stopifnot(all(post >= 0) && sum(post) > 0)
  post <- post/sum(post)
  # Fraction of each step lying below zero
  frac_neg <- pmin(pmax((0 - begin)/(end - begin), 0), 1)
  neg <- sum(post*frac_neg)
  pos <- sum(post*(1 - frac_neg))
  return(c(neg = neg, pos = pos))
}
