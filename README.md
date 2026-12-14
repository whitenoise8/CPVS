# CPVS

<!-- badges: start -->
[![R-CMD-check](https://github.com/whitenoise8/CPVS/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/whitenoise8/CPVS/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**C**hange **P**oint detection via **V**ariable **S**election: segmentation of univariate and
multivariate non-stationary time series with oscillatory patterns.

Within each segment the mean is a sum of sinusoids with unknown frequencies and amplitudes.
Discretising the frequencies turns within-segment inference into Bayesian variable selection on a
Fourier basis, which is solved with a group version of the Sum of Single Effects (SuSiE) regression.
Its evidence lower bound (ELBO) is the gain function of an optimistic binary segmentation, and the
candidate change points are pruned with an information criterion (MDL, BIC or mBIC).
Each segment then gives the selected frequencies, their amplitudes and phases, and their posterior
inclusion probabilities.

The engine is written in C++ (RcppArmadillo). Fits of the same segment are cached, so a series of
length 10,000 is segmented in a few seconds.

## Installation

```r
# install.packages("remotes")
remotes::install_github("whitenoise8/CPVS")
```

A C++ compiler is needed (Rtools on Windows, Xcode command line tools on macOS).

## Example

```r
library(CPVS)

# simulated series with 3 change points (Scenario 2 of the paper)
dat <- generateData(n = 1000, d = 1, ncp = 3, minLen = 100, sigma = 3, fix_seed = 1)

# segmentation; the frequency grid (50 largest periodogram ordinates) is built automatically
cp <- cpvs(dat$y, Ne = 2, IC = "MDL")
cp
dat$cp

# frequencies, amplitudes and fitted signal within each segment
fit <- fit_segments(dat$y, Ne = 3, cp = cp)
fit$frequencies

plotSearch(cp, length(dat$y))          # candidate change points and their gains
plotSpectra(dat$y, Ne = 2, cp = cp, maxOm = 0.15)  # time-frequency plot
```

Your own grid can be passed through the design matrices:

```r
om <- getGrid(dat$y, p = 50)            # or any vector of frequencies in (0, 1/2)
X  <- getX(seq_along(dat$y), om)
cp <- cpvs(dat$y, X$Xsin, X$Xcos, Ne = 2)
```

Multivariate series (columns of a `T x d` matrix) share the change points; each series has its own
frequencies and its own grid:

```r
dat <- generateData(n = 1000, d = 3, ncp = 3, minLen = 150, sigma = 3, fix_seed = 7)
cp  <- cpvs(dat$y, Ne = 2)
fit <- fit_segments(dat$y, Ne = 3, cp = cp)
```

## Main functions

| Function | Purpose |
|---|---|
| `cpvs()` | change point detection (search + pruning) |
| `getCandidateSet()`, `pruneSet()` | the two steps of `cpvs()` separately |
| `fit_segments()` | signal, frequencies and amplitudes within each segment |
| `SuSiE_group()` | group SuSiE regression on a Fourier basis |
| `getGrid()`, `getX()` | frequency grid and design matrices |
| `generateData()` | simulated series of the paper |
| `plotSearch()`, `plotSpectra()` | plots |

## Choosing `Ne`

`Ne` is the maximum number of frequencies the gain function can use in a segment.
`Ne = 1` or `2` is usually enough for segmentation. However, if a segment contains two close
frequencies, a single sinusoid cannot fit the resulting beat pattern, and `Ne = 1` may add a
spurious change point inside that segment; `Ne = 2` avoids it. The number of frequencies in each
segment is then chosen by `fit_segments()`, which can use a larger `Ne`.

## Reference

Bianco, N. and Cappello, L. (2026). Computationally efficient segmentation for non-stationary time
series with oscillatory patterns. [arXiv:2601.22999](https://arxiv.org/abs/2601.22999).

`citation("CPVS")` gives the BibTeX entry.

## Issues / comments

Please open an [issue](https://github.com/whitenoise8/CPVS/issues) or write to
*nicolas.bianco@kit.edu*.
