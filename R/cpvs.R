#' Change point detection for oscillatory time series
#'
#' Segments a univariate series, or a panel of series sharing the same change
#' points, whose mean within each segment is a sum of sinusoids (Bianco and
#' Cappello, 2026). Within each candidate segment the signal is fitted by
#' group SuSiE regression on a Fourier basis, and its evidence lower bound
#' (ELBO) is used as the gain function of an optimistic binary segmentation.
#' The candidate change points are then pruned with an information criterion.
#'
#' @param y numeric vector of length \code{T}, or \code{T x d} matrix.
#' @param Xsin,Xcos sine and cosine design matrices (\code{T x p}, or
#'   \code{T x p x d} arrays for a matrix \code{y}), e.g. from
#'   \code{\link{getX}}. If \code{NULL} (default) they are built from the
#'   \code{p} frequencies with the largest periodogram ordinates.
#' @param Ne number of effects in SuSiE (\eqn{N_E}): an upper bound on the
#'   number of frequencies in a segment. Small values (1-3) segment best.
#' @param IC information criterion for pruning: \code{"MDL"}, \code{"mBIC"} or \code{"BIC"}.
#' @param sigma2 \code{0} (default) to estimate the error variances, or a fixed value.
#' @param nu parameter of the optimistic search (Kovacs et al., 2020).
#' @param thresh a split is a candidate when it increases the ELBO by more
#'   than \code{thresh} (a log Bayes factor).
#' @param rate_c minimum distance between change points, and from the ends of
#'   the series, as a fraction of \code{T}.
#' @param option pruning strategy: \code{"best IC"} (default; nested sets of
#'   candidates ordered by gain), \code{"best IC refine"}, \code{"joint"}
#'   (all subsets of the \code{maxEval} best candidates),
#'   \code{"conditional split"} or \code{"conditional elbo"}.
#' @param p,grid size and type of the frequency grid when \code{Xsin} is
#'   \code{NULL} (see \code{\link{getGrid}}).
#' @param sigma0sq,prior_pi,A0,B0 prior settings of SuSiE (see
#'   \code{\link{SuSiE_group}}).
#' @param tol,maxIt convergence settings of SuSiE.
#' @param re_test,fixCP,maxEval settings of the \code{"best IC refine"} and
#'   \code{"joint"} pruning.
#' @param Trace if \code{1}, print the progress.
#' @return An integer vector of estimated change points (each the last time
#'   point of a segment; \code{integer(0)} if none), with attributes
#'   \code{candidates} (output of the search), \code{IC} (value of the
#'   criterion for the selected set), \code{IC_none} (for no change point),
#'   \code{om} (the grid, if built here) and \code{fits} (number of SuSiE fits).
#' @references Bianco, N. and Cappello, L. (2026). Computationally efficient
#'   segmentation for non-stationary time series with oscillatory patterns.
#'   arXiv:2601.22999.
#' @examples
#' dat <- generateData(n = 400, d = 1, ncp = 1, minLen = 100, sigma = 1, fix_seed = 1)
#' cp <- cpvs(dat$y, Ne = 1)
#' cp
#' dat$cp
#' @export
cpvs <- function(y, Xsin = NULL, Xcos = NULL, Ne = 1, IC = c("MDL", "mBIC", "BIC"), sigma2 = 0,
                 nu = 1/2, thresh = 0, rate_c = 0.1,
                 option = c("best IC", "best IC refine", "joint", "conditional split", "conditional elbo"),
                 p = 50, grid = c("periodogram", "equal"),
                 sigma0sq = 1, prior_pi = NULL, A0 = 0.001, B0 = 0.001, tol = 1e-3, maxIt = 100,
                 re_test = 3, fixCP = 0, maxEval = 8, Trace = 0) {
  IC <- match.arg(IC); option <- match.arg(option); grid <- match.arg(grid)
  .check_settings(Ne, sigma2, nu, rate_c)
  dat <- .prepare(y, Xsin, Xcos, p, grid)
  ptr <- .seg_create(dat$Y, dat$X1, dat$X2, .prior_matrix(prior_pi, dat$p, dat$d), as.integer(Ne),
                     sigma2, tol, as.integer(maxIt), sigma0sq, A0, B0)
  cand <- .seg_search(ptr, nu, thresh, rate_c, as.integer(Trace))
  out <- .prune(ptr, cand, IC, option, re_test, fixCP, maxEval, pl = FALSE, Trace = Trace)
  attr(out, "candidates") <- cand
  attr(out, "om") <- dat$om
  attr(out, "fits") <- .seg_nfits(ptr)
  out
}

.check_settings <- function(Ne, sigma2, nu, rate_c) {
  if (!is.numeric(Ne) || length(Ne) != 1 || Ne < 0 || Ne != round(Ne)) stop("'Ne' must be a non-negative integer")
  if (!is.numeric(sigma2) || length(sigma2) != 1 || sigma2 < 0) stop("'sigma2' must be 0 (estimated) or a positive value")
  if (!is.numeric(nu) || nu <= 0 || nu >= 1) stop("'nu' must be in (0, 1)")
  if (!is.numeric(rate_c) || rate_c < 0 || rate_c >= 0.5) stop("'rate_c' must be in [0, 0.5)")
}

#' Candidate change points
#'
#' First step of \code{\link{cpvs}}: optimistic binary segmentation with the
#' ELBO of group SuSiE as gain function.
#'
#' @inheritParams cpvs
#' @return A list with \code{cp} (candidate change points found at each level
#'   of the search, ordered by gain) and \code{delbo} (the corresponding gains).
#' @export
getCandidateSet <- function(y, Xsin = NULL, Xcos = NULL, Ne = 1, sigma2 = 0, nu = 1/2, thresh = 0, rate_c = 0.1,
                            p = 50, grid = c("periodogram", "equal"), sigma0sq = 1, prior_pi = NULL,
                            A0 = 0.001, B0 = 0.001, tol = 1e-3, maxIt = 100, Trace = 0) {
  grid <- match.arg(grid)
  .check_settings(Ne, sigma2, nu, rate_c)
  dat <- .prepare(y, Xsin, Xcos, p, grid)
  ptr <- .seg_create(dat$Y, dat$X1, dat$X2, .prior_matrix(prior_pi, dat$p, dat$d), as.integer(Ne),
                     sigma2, tol, as.integer(maxIt), sigma0sq, A0, B0)
  .seg_search(ptr, nu, thresh, rate_c, as.integer(Trace))
}

#' Prune candidate change points
#'
#' Second step of \code{\link{cpvs}}: selects among the candidates with an
#' information criterion. The set without change points is always
#' considered.
#'
#' @param cp_set output of \code{\link{getCandidateSet}}.
#' @param pl if \code{TRUE}, plot the criterion along the nested candidate sets.
#' @inheritParams cpvs
#' @return The estimated change points (see \code{\link{cpvs}}).
#' @export
pruneSet <- function(cp_set, y, Xsin = NULL, Xcos = NULL, Ne = 1, sigma2 = 0, IC = c("MDL", "mBIC", "BIC"),
                     option = c("best IC", "best IC refine", "joint", "conditional split", "conditional elbo"),
                     Trace = 0, pl = FALSE, re_test = 3, fixCP = 0, maxEval = 8,
                     p = 50, grid = c("periodogram", "equal"), sigma0sq = 1, prior_pi = NULL,
                     A0 = 0.001, B0 = 0.001, tol = 1e-3, maxIt = 100) {
  IC <- match.arg(IC); option <- match.arg(option); grid <- match.arg(grid)
  dat <- .prepare(y, Xsin, Xcos, p, grid)
  ptr <- .seg_create(dat$Y, dat$X1, dat$X2, .prior_matrix(prior_pi, dat$p, dat$d), as.integer(Ne),
                     sigma2, tol, as.integer(maxIt), sigma0sq, A0, B0)
  .prune(ptr, cp_set, IC, option, re_test, fixCP, maxEval, pl, Trace)
}

# ---- pruning (all options of version 1.0; the empty set is always compared)
.prune <- function(ptr, cand, IC, option, re_test, fixCP, maxEval, pl, Trace) {
  ic <- function(cps) .seg_ic(ptr, as.integer(sort(unique(cps))), IC)
  ic0 <- ic(integer(0))
  if (length(cand$cp) == 0) {
    out <- integer(0)
    attr(out, "IC") <- ic0; attr(out, "IC_none") <- ic0
    return(out)
  }
  ord_all <- function() {
    g <- unlist(cand$delbo); cps <- unlist(cand$cp)
    cps[order(g, decreasing = TRUE)]
  }
  best_subset <- function(cs, fixed = 0) {
    if (length(cs) == 1) return(cs)
    M <- as.matrix(expand.grid(rep(list(0:1), length(cs))))[-1, , drop = FALSE]
    if (fixed > 0) M <- M[apply(M[, seq_len(fixed), drop = FALSE], 1, function(x) all(x == 1)), , drop = FALSE]
    v <- apply(M, 1, function(r) ic(cs[r == 1]))
    sort(cs[M[which.min(v), ] == 1])
  }
  if (option == "joint") {
    cs <- ord_all()
    if (length(cs) > maxEval + fixCP) cs <- cs[seq_len(maxEval + fixCP)]
    out <- best_subset(cs, fixCP)
  } else if (option == "conditional split") {
    cur <- cand$cp[[1]]; cur_ic <- ic(cur)
    if (length(cand$cp) > 1) for (lv in 2:length(cand$cp)) {
      stop_here <- FALSE
      for (i in seq_along(cand$cp[[lv]])) {
        st <- sort(unique(c(cur, cand$cp[[lv]][1:i]))); v <- ic(st)
        if (v < cur_ic) { cur <- st; cur_ic <- v } else { stop_here <- TRUE; break }
      }
      if (stop_here) break
    }
    out <- sort(cur)
  } else if (option == "conditional elbo") {
    cs <- ord_all(); cur <- cs[1]; cur_ic <- ic(cur)
    if (length(cs) > 1) for (lv in 2:length(cs)) {
      st <- sort(unique(c(cur, cs[lv]))); v <- ic(st)
      if (v < cur_ic) { cur <- st; cur_ic <- v } else break
    }
    out <- sort(cur)
  } else {
    cs <- ord_all()
    path <- vapply(seq_along(cs), function(k) ic(cs[1:k]), numeric(1))
    if (pl) {
      graphics::plot(0:length(cs), c(ic0, path), type = "b", pch = 21, bg = "white", xaxt = "n",
                     xlab = "change points (added in order of gain)", ylab = IC)
      graphics::axis(1, at = 0:length(cs), labels = c("none", cs))
    }
    out <- sort(cs[seq_len(which.min(path))])
    if (option == "best IC refine" && length(cs) > 5) {
      to_test <- sort(cs[c(1, which(diff(path) < 0) + 1)])
      rt <- min(re_test, length(to_test) - 1)
      id_eval <- order(diff(to_test))[seq_len(rt)]
      re_eval <- unique(sort(to_test[c(id_eval, id_eval + 1)]))
      cp_fix <- setdiff(to_test, re_eval)
      out <- best_subset(c(cp_fix, re_eval), length(cp_fix))
    }
  }
  out <- as.integer(sort(out))
  v <- ic(out)
  if (ic0 <= v) { out <- integer(0); v <- ic0 }
  if (Trace == 1) cat("change points: {", paste(out, collapse = ","), "}\n", sep = "")
  attr(out, "IC") <- v
  attr(out, "IC_none") <- ic0
  out
}
