#' Estimate the signal within each segment
#'
#' Given change points, fits group SuSiE in each segment (and each series),
#' choosing the number of effects in \code{1..Ne} by the ELBO, as in Section
#' 2.1 and Supplement D of the paper. A larger \code{Ne} than the one used for
#' segmentation can be used here.
#'
#' @param y numeric vector, or \code{T x d} matrix.
#' @param Xsin,Xcos design matrices (\code{T x p} or \code{T x p x d}); if
#'   \code{NULL}, built with \code{\link{getGrid}} and \code{\link{getX}}.
#' @param Ne maximum number of effects per segment.
#' @param cp change points (e.g. from \code{\link{cpvs}}).
#' @param sigma2 \code{0} to estimate the error variance, or a fixed value.
#' @param pl if \code{TRUE}, plot the data, the change points and the fitted signal.
#' @param om the frequency grid, to label the selected frequencies; taken
#'   from \code{attr(cp, "om")} if available.
#' @param p,grid grid settings when \code{Xsin} is \code{NULL}.
#' @param ... further arguments passed to \code{\link{SuSiE_group}} (e.g.
#'   \code{sigma0sq}, \code{prior_pi}).
#' @return A list with \code{models} (the SuSiE fit of each segment; a list of
#'   lists, one per series, for multivariate \code{y}), \code{signal_estimate}
#'   (vector or \code{T x d} matrix) and \code{frequencies} (a data frame with,
#'   for each segment, series and effect, the frequency with the largest
#'   inclusion probability, that probability and the amplitude).
#' @export
fit_segments <- function(y, Xsin = NULL, Xcos = NULL, Ne = 2, cp = integer(0), sigma2 = 0, pl = TRUE,
                         om = attr(cp, "om"), p = 50, grid = c("periodogram", "equal"), ...) {
  grid <- match.arg(grid)
  dat <- .prepare(y, Xsin, Xcos, p, grid)
  if (is.null(om)) om <- dat$om
  n <- dat$n; d <- dat$d
  cp <- sort(as.integer(cp))
  if (length(cp) && (any(cp < 1) || any(cp >= n))) stop("change points must be in 1..T-1")
  pts <- c(0L, cp, n)
  models <- vector("list", d)
  signal <- matrix(NA_real_, n, d)
  freq <- NULL
  for (i in seq_len(d)) {
    models[[i]] <- vector("list", length(pts) - 1)
    for (k in seq_len(length(pts) - 1)) {
      seg <- (pts[k] + 1):pts[k + 1]
      yy <- dat$Y[seg, i]
      A1 <- dat$X1[seg, , i, drop = FALSE][, , 1]; A2 <- dat$X2[seg, , i, drop = FALSE][, , 1]
      A1 <- matrix(A1, nrow = length(seg)); A2 <- matrix(A2, nrow = length(seg))
      fits <- lapply(seq_len(max(1, Ne)), function(l) SuSiE_group(yy, A1, A2, L = l, sigma2 = sigma2, ...))
      best <- fits[[which.max(vapply(fits, `[[`, numeric(1), "elbo"))]]
      models[[i]][[k]] <- best
      signal[seg, i] <- best$yhat
      for (e in seq_len(ncol(best$alpha))) {
        j <- which.max(best$alpha[, e])
        w <- if (is.null(om)) NA_real_ else if (is.matrix(om)) om[j, i] else om[j]
        freq <- rbind(freq, data.frame(segment = k, series = i, effect = e, start = pts[k] + 1, end = pts[k + 1],
                                       frequency = w, pip = best$alpha[j, e],
                                       amplitude = sqrt(best$mu1[j, e]^2 + best$mu2[j, e]^2)))
      }
    }
  }
  if (pl) {
    op <- graphics::par(mfrow = c(d, 1), mar = c(3, 4, 1, 1))
    on.exit(graphics::par(op))
    for (i in seq_len(d)) {
      graphics::plot(dat$Y[, i], type = "l", col = "grey50", ylab = if (d > 1) paste("series", i) else "y", xlab = "")
      graphics::lines(signal[, i], col = 2, lwd = 2)
      graphics::abline(v = cp, lty = 2, lwd = 2, col = 4)
    }
  }
  if (d == 1) { models <- models[[1]]; signal <- signal[, 1] }
  list(models = models, signal_estimate = signal, frequencies = freq)
}
