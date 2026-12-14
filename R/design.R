#' Grid of candidate frequencies
#'
#' Builds the grid \eqn{\Omega} of candidate frequencies (Supplement D of the
#' paper): either the \code{p} frequencies with the largest periodogram
#' ordinates of the whole series (default, as in the paper) or \code{p}
#' equally spaced frequencies in \eqn{(0, 1/2)}.
#'
#' @param y numeric vector, or \code{T x d} matrix (one grid per series).
#' @param p number of frequencies.
#' @param method \code{"periodogram"} or \code{"equal"}.
#' @return A vector of \code{p} frequencies, or a \code{p x d} matrix.
#' @examples
#' set.seed(1)
#' y <- sin(2 * pi * (1:200) / 20) + rnorm(200)
#' head(getGrid(y, p = 10))
#' @export
getGrid <- function(y, p = 50, method = c("periodogram", "equal")) {
  method <- match.arg(method)
  one <- function(v) {
    if (method == "equal") return(seq(0, 0.5, length.out = p + 2)[-c(1, p + 2)])
    s <- stats::spec.pgram(v, taper = 0, fast = FALSE, detrend = FALSE, demean = TRUE, plot = FALSE)
    keep <- s$freq > 0 & s$freq < 0.5
    f <- s$freq[keep]; sp <- s$spec[keep]
    f[order(sp, decreasing = TRUE)[seq_len(min(p, length(f)))]]
  }
  if (is.matrix(y) && ncol(y) > 1) sapply(seq_len(ncol(y)), function(i) one(y[, i])) else one(as.numeric(y))
}

#' Fourier design matrices
#'
#' Builds \eqn{X^{(1)}} (sines) and \eqn{X^{(2)}} (cosines) evaluated at times
#' \code{x} for the frequencies in \code{om}.
#'
#' @param x vector of times (usually \code{1:T}).
#' @param om vector of frequencies, or a \code{p x d} matrix (one grid per
#'   series, as returned by \code{\link{getGrid}} for a matrix).
#' @return A list with \code{Xsin}, \code{Xcos} (\code{T x p} matrices, or
#'   \code{T x p x d} arrays when \code{om} is a matrix) and \code{om}.
#' @export
getX <- function(x, om) {
  build <- function(w) list(Xsin = outer(x, w, function(t, f) sin(2 * pi * f * t)),
                            Xcos = outer(x, w, function(t, f) cos(2 * pi * f * t)))
  if (is.matrix(om) && ncol(om) > 1) {
    d <- ncol(om); p <- nrow(om); n <- length(x)
    Xs <- Xc <- array(0, c(n, p, d))
    for (i in seq_len(d)) { b <- build(om[, i]); Xs[, , i] <- b$Xsin; Xc[, , i] <- b$Xcos }
    return(list(Xsin = Xs, Xcos = Xc, om = om))
  }
  b <- build(as.numeric(om))
  list(Xsin = b$Xsin, Xcos = b$Xcos, om = as.numeric(om))
}

# ---- internal: put data in the T x d / T x p x d layout used by the C++ core
.prepare <- function(y, Xsin, Xcos, p, grid) {
  multi <- is.matrix(y) && ncol(y) > 1
  Y <- if (is.matrix(y)) y else matrix(as.numeric(y), ncol = 1)
  if (anyNA(Y) || any(!is.finite(Y))) stop("'y' contains missing or non-finite values")
  n <- nrow(Y); d <- ncol(Y)
  om <- NULL
  if (is.null(Xsin) || is.null(Xcos)) {
    om <- getGrid(Y, p = p, method = grid)
    X <- getX(seq_len(n), om)
    Xsin <- X$Xsin; Xcos <- X$Xcos
  }
  if (d == 1) {
    if (length(dim(Xsin)) == 3) { Xsin <- Xsin[, , 1]; Xcos <- Xcos[, , 1] }
    Xsin <- as.matrix(Xsin); Xcos <- as.matrix(Xcos)
    if (nrow(Xsin) != n || any(dim(Xcos) != dim(Xsin))) stop("'Xsin' and 'Xcos' must be T x p matrices with T = length(y)")
    X1 <- array(Xsin, c(n, ncol(Xsin), 1)); X2 <- array(Xcos, c(n, ncol(Xcos), 1))
  } else {
    if (length(dim(Xsin)) != 3 || dim(Xsin)[1] != n || dim(Xsin)[3] != d || any(dim(Xcos) != dim(Xsin)))
      stop("with multivariate 'y', 'Xsin' and 'Xcos' must be T x p x d arrays")
    X1 <- Xsin; X2 <- Xcos
  }
  storage.mode(X1) <- storage.mode(X2) <- storage.mode(Y) <- "double"
  list(Y = Y, X1 = X1, X2 = X2, n = n, d = d, p = dim(X1)[2], multi = multi, om = om)
}

.prior_matrix <- function(prior_pi, p, d) {
  if (is.null(prior_pi)) return(matrix(1 / p, p, d))
  if (length(prior_pi) == 1) prior_pi <- rep(prior_pi, p)
  if (length(prior_pi) != p || any(prior_pi <= 0)) stop("'prior_pi' must be positive, of length 1 or p")
  matrix(prior_pi / sum(prior_pi), p, d)
}
