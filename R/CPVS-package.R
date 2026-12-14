#' CPVS: Change Point Detection for Oscillatory Time Series via Variable Selection
#'
#' Segmentation of univariate or multivariate non-stationary time series whose
#' mean within each segment is a sum of sinusoids with unknown frequencies and
#' amplitudes (Bianco and Cappello, 2026). The frequency space is discretised,
#' so that within-segment inference becomes Bayesian variable selection on a
#' Fourier basis, done with a group version of the Sum of Single Effects
#' (SuSiE) regression of Wang et al. (2020). Its evidence lower bound is the
#' gain function of an optimistic binary segmentation (Kovacs et al., 2020),
#' and candidate change points are pruned with an information criterion.
#'
#' Main functions: \code{\link{cpvs}} (segmentation), \code{\link{fit_segments}}
#' (signal, frequencies and amplitudes within segments),
#' \code{\link{SuSiE_group}}, \code{\link{getGrid}}, \code{\link{getX}},
#' \code{\link{generateData}}.
#'
#' @references Bianco, N. and Cappello, L. (2026). Computationally efficient
#'   segmentation for non-stationary time series with oscillatory patterns.
#'   arXiv:2601.22999.
#'
#'   Wang, G., Sarkar, A., Carbonetto, P. and Stephens, M. (2020). A simple new
#'   approach to variable selection in regression, with application to genetic
#'   fine mapping. JRSS-B, 82(5), 1273-1300.
#'
#'   Kovacs, S., Li, H., Haubner, L., Munk, A. and Buhlmann, P. (2020).
#'   Optimistic search: change point estimation for large-scale data via
#'   adaptive logarithmic queries. arXiv:2010.10194.
#'
#' @useDynLib CPVS, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @keywords internal
"_PACKAGE"
