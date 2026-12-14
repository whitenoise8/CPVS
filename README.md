# CPVS
**C**hange **P**oint detection via **V**ariable **S**election: segmentation of univariate and
multivariate non-stationary time series with oscillatory patterns.

Within each segment the mean is a sum of sinusoids with unknown frequencies and amplitudes.
Discretising the frequencies turns within-segment inference into Bayesian variable selection on a
Fourier basis, which is solved with a group version of the Sum of Single Effects (SuSiE) regression.
Its evidence lower bound (ELBO) is the gain function of an optimistic binary segmentation, and the
candidate change points are pruned with an information criterion (MDL, BIC or mBIC).
Each segment then gives the selected frequencies, their amplitudes and phases, and their posterior
inclusion probabilities.

## Reference

Bianco, N. and Cappello, L. (2026). Computationally efficient segmentation for non-stationary time
series with oscillatory patterns. [arXiv:2601.22999](https://arxiv.org/abs/2601.22999).

## Installation

```r
# install.packages("remotes")
remotes::install_github("whitenoise8/CPVS")
```


## Issues / comments

Please open an [issue](https://github.com/whitenoise8/CPVS/issues) or write to
*nicolas.bianco@kit.edu*.
