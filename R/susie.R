#' Sum of Single Effects (SuSiE) regression for group selection
#'
#' Fits \eqn{y = X^{(1)} b^{(1)} + X^{(2)} b^{(2)} + \varepsilon} with the
#' group SuSiE prior of Section 2.1 (one indicator per effect, shared by the
#' sine and cosine column of a frequency) by mean-field variational Bayes.
#' The error variance has an inverse-gamma prior and a variational
#' inverse-gamma posterior, or is fixed.
#'
#' The returned \code{elbo} is the exact evidence lower bound: with \code{L = 1}
#' and fixed \code{sigma2} it equals the log marginal likelihood.
#'
#' @param y response vector.
#' @param X1,X2 \code{n x p} matrices of sines and cosines (see \code{\link{getX}}).
#' @param L number of effects (\eqn{N_E} in the paper); \code{0} gives the
#'   model without signal.
#' @param sigma2 \code{0} (default) to estimate the error variance, or a fixed value.
#' @param delta tolerance on the change of the ELBO.
#' @param maxIt maximum number of iterations.
#' @param sigma0sq prior variance of the intensities (\eqn{\sigma^2_0}).
#' @param prior_pi prior inclusion probabilities (default \code{1/p} each).
#' @param A0,B0 inverse-gamma prior of the error variance.
#' @return A list with \code{B1}, \code{B2} (posterior means of the
#'   coefficients), \code{SigmaB1}, \code{SigmaB2} (posterior variances),
#'   \code{alpha} (\code{p x L} inclusion probabilities, one column per
#'   effect), \code{mu1}, \code{mu2} (\code{p x L} means given inclusion),
#'   \code{sigma2} (posterior mean of the error variance), \code{yhat},
#'   \code{elbo}, \code{elbo_iter}, \code{iterations}, \code{converged}.
#' @export
SuSiE_group <- function(y, X1, X2, L, sigma2 = 0, delta = 1e-3, maxIt = 100, sigma0sq = 1,
                        prior_pi = NULL, A0 = 0.001, B0 = 0.001) {
  y <- as.numeric(y); X1 <- as.matrix(X1); X2 <- as.matrix(X2)
  if (nrow(X1) != length(y) || any(dim(X1) != dim(X2))) stop("'X1' and 'X2' must be n x p with n = length(y)")
  p <- ncol(X1)
  .susie_group(y, X1, X2, as.integer(L), sigma2, delta, as.integer(maxIt), sigma0sq,
               .prior_matrix(prior_pi, p, 1)[, 1], A0, B0)
}
