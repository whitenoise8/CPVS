#' Plot the candidate change point search
#'
#' Shows, for each level of the binary segmentation, the candidate change
#' points and their gains (increase of the ELBO).
#'
#' @param cp_set output of \code{\link{getCandidateSet}}, or the
#'   \code{"candidates"} attribute of the output of \code{\link{cpvs}}.
#' @param n length of the series.
#' @return Invisibly, \code{cp_set}.
#' @export
plotSearch <- function(cp_set, n) {
  if (!is.null(attr(cp_set, "candidates"))) cp_set <- attr(cp_set, "candidates")
  nlev <- length(cp_set$cp)
  if (nlev == 0) {
    graphics::plot(c(1, n), c(0, 1), type = "n", xlab = "time", ylab = "", yaxt = "n", main = "Candidate set search")
    graphics::text(n / 2, 0.5, "no candidate change points")
    return(invisible(cp_set))
  }
  graphics::plot(c(1, n), c(0, nlev + 0.5), type = "n", xlab = "time", ylab = "level", yaxt = "n",
                 main = "Candidate set search")
  graphics::axis(2, at = nlev:1, labels = 1:nlev, las = 1)
  graphics::abline(h = seq(0.5, nlev), col = "grey", lty = 2)
  for (lv in seq_len(nlev)) {
    x <- cp_set$cp[[lv]]; yv <- nlev - lv + 1
    graphics::segments(x, 0, x, yv, lty = 2)
    graphics::text(x, yv, paste0(x, "\n", "gain ", round(cp_set$delbo[[lv]], 1)), cex = 0.8, pos = 3, offset = 0.2)
    graphics::points(x, rep(yv, length(x)), pch = 22, bg = "white")
  }
  graphics::points(unlist(cp_set$cp), rep(0, length(unlist(cp_set$cp))), pch = 21, bg = "red", cex = 1.2)
  invisible(cp_set)
}

#' Time-frequency plot of the estimated amplitudes
#'
#' Fits each segment on an equally spaced grid of frequencies and shows the
#' estimated amplitude \eqn{\sqrt{(b^{(1)}_j)^2 + (b^{(2)}_j)^2}} at each
#' frequency, over time.
#'
#' @param y numeric vector.
#' @param Ne maximum number of effects per segment.
#' @param cp change points.
#' @param time optional time stamps for the horizontal axis.
#' @param n_om number of grid frequencies.
#' @param maxOm largest frequency shown.
#' @param ... further arguments passed to \code{\link{fit_segments}}.
#' @return Invisibly, the \code{n_om x T} matrix of amplitudes.
#' @export
plotSpectra <- function(y, Ne = 2, cp = integer(0), time = NULL, n_om = 100, maxOm = 0.5, ...) {
  y <- as.numeric(y); n <- length(y)
  if (is.null(time)) time <- seq_len(n)
  om <- seq(0, maxOm, length.out = n_om + 1)[-1]
  X <- getX(seq_len(n), om)
  ft <- fit_segments(y, X$Xsin, X$Xcos, Ne = Ne, cp = cp, pl = FALSE, om = om, ...)
  pts <- c(0, sort(cp), n)
  Z <- matrix(0, n_om, n)
  for (k in seq_along(ft$models)) {
    m <- ft$models[[k]]
    Z[, (pts[k] + 1):pts[k + 1]] <- sqrt(m$B1^2 + m$B2^2)
  }
  pal <- c("white", grDevices::hcl.colors(49, "Inferno", rev = TRUE))
  graphics::image(time, om, t(Z), col = pal, xlab = "time", ylab = expression(omega))
  # selected frequencies (inclusion probability > 0.5), width proportional to the amplitude
  fr <- ft$frequencies
  fr <- fr[fr$pip > 0.5, , drop = FALSE]
  if (nrow(fr)) {
    zmax <- max(Z)
    cols <- pal[pmax(2, ceiling(fr$amplitude / zmax * 50))]
    graphics::segments(time[fr$start], fr$frequency, time[fr$end], fr$frequency,
                       lwd = 2 + 4 * fr$amplitude / max(fr$amplitude), col = cols, lend = 1)
  }
  if (length(cp)) graphics::abline(v = time[cp], lty = 2, lwd = 2, col = "steelblue")
  graphics::box()
  invisible(Z)
}
