
> **Validation-build note (0.0.7.3):** the Tecator and simulation documents
> are currently shipped under `inst/articles/` rather than as formal package
> vignettes. This avoids an install-time vignette-directory failure while the
> package is being validated with `R CMD check`.

# csrr

`csrr` is an R package under development for **complex-shift regularized
regression (CSRR)** and the retained-suppressed decomposition developed for
collinear linear regression.

## Version 0.0.7

The API currently implements:

- `csrr()` — fit one CSRR model
- `csrr_path()` — fit a regularization path using one SVD
- `cv_csrr()` — repeated K-fold cross-validation over `mu / median(d)`
- `csrr_spectral()` — extract spectral quantities
- `suppression_diagnostics()` — compute \(D_W\), \(\omega_W\),
  \(\widehat{\pi}_W\), and \(\psi_W\) for one fit
- `suppression_path()` — compute those diagnostics across a path
- `effective_df()` — spectral effective degrees of freedom
- `prediction_metrics()` — RMSE, MAE, and held-out R-squared
- `paired_rmse_bootstrap()` — paired percentile bootstrap for RMSE differences
- `benchmark_csrr()` — shared-fold comparison against ridge, PCR, PLS, and OLS
- S3 coefficient, prediction, summary, print, and plotting methods

The fitted complex system is

\[
(X^\top X + i\mu I)\widetilde\beta_\mu = X^\top y.
\]

Prediction uses the real component. In spectral direction \(j\),

\[
\widehat\theta_{R,j}
=
\frac{d_j^2}{d_j^2+\mu^2}
\widehat\theta_{\mathrm{LS},j},
\]

and the exactly suppressed contribution is

\[
\widehat\delta_{\mu,j}
=
\frac{\mu^2}{d_j^2+\mu^2}
\widehat\theta_{\mathrm{LS},j}
=
-\frac{\mu}{d_j}\widehat\theta_{I,j}.
\]

## Example

```r
set.seed(1)

x <- matrix(rnorm(400), 80, 5)
x[, 2] <- 0.95 * x[, 1] + 0.05 * x[, 2]
y <- 1 + 2 * x[, 1] - x[, 2] + rnorm(80)

fit <- csrr(x, y, mu = 1)

fit
summary(fit)

coef(fit)
coef(fit, type = "imaginary")
coef(fit, type = "suppressed")

csrr_spectral(fit)

suppression_diagnostics(
  fit,
  fraction = 0.25
)
```

## Regularization path and cross-validation

```r
path <- csrr_path(
  x = x,
  y = y,
  mu_ratio = 10^seq(-3, 3, length.out = 80)
)

plot(path, what = "df")

sp <- suppression_path(path, fraction = 0.25)
plot(sp, metric = "all")

cv <- cv_csrr(
  x = x,
  y = y,
  mu_ratio = 10^seq(-3, 3, length.out = 80),
  k = 10,
  repeats = 5,
  seed = 20261014
)

cv
plot(cv)

pred_min <- predict(cv, newdata = x_new, rule = "min")
pred_1se <- predict(cv, newdata = x_new, rule = "1se")
```

Cross-validation is performed on the dimensionless tuning quantity

\[
\mu_{\mathrm{ratio}}
=
\frac{\mu}{\operatorname{median}(d)}.
\]

Within each training fold, the ratio is translated to that fold's own
spectral scale. Thus the validation-fold predictor geometry is not used to
determine the absolute regularization scale.

The repeated-CV error is first computed separately for each repeat using all
held-out observations from that repeat. The reported standard error is then
the standard error of those repeat-level RMSE values. The one-standard-error
rule selects the largest `mu_ratio` whose mean repeated-CV RMSE is within one
standard error of the minimum.






## Citation

The foundational CSRR methodology is described in:

> Kuo, L. H., and Cohen, A. (2026). *Complex-Shifted Regularized Regression
> for Ill-Conditioned and Rank-Deficient Linear Models*. arXiv:2611.38460.
> doi:10.48550/arXiv.2611.38460.

After installation, use:

```r
citation("csrr")
```

## Release status

Version 0.1.0 is the first release candidate. The statistical implementation
is based on the validated 0.0.7.4 development build, which passed
`R CMD check` with 0 errors, 0 warnings, and 0 notes on R 4.5.2/macOS.

The Tecator and known-truth simulation documents remain under
`inst/articles/` for this release candidate while formal vignette packaging
is finalized separately.

## Known-truth simulation validation

Version 0.0.7 adds a simulation framework designed to validate CSRR against
known population quantities rather than only checking internal software
consistency.

```r
d <- exp(seq(log(100), log(0.1), length.out = 20))
W <- weak_spectral_set(d, fraction = 0.25)

theta_fun <- function(eta, d, W) {
  allocate_csrr_signal(
    d = d,
    W = W,
    eta = eta,
    signal_norm = 3
  )
}

study <- run_csrr_simulation(
  eta = c(0, 0.25, 0.5, 0.75, 1),
  n = 100,
  d = d,
  W = W,
  mu = 1,
  sigma = 1,
  theta_fun = theta_fun,
  reps = 100,
  seed = 20261014
)

summary(study)
```

The package deliberately requires an explicit `theta_fun(eta, d, W)` in
`run_csrr_simulation()`. This prevents the mathematical meaning of `eta` from
being hidden or silently changed across studies.

`allocate_csrr_signal()` provides one explicit package convention in which

\[
\eta
=
\frac{\sum_{j\in W}\theta_j^2}
{\sum_{j=1}^{r}\theta_j^2},
\]

but that convention is not claimed to reproduce any historical manuscript
simulation unless the manuscript uses the same definition.

Population targets can be computed directly:

```r
csrr_truth_diagnostics(
  theta = theta,
  d = d,
  mu = 1,
  sigma2 = 1,
  W = W
)
```

This returns \(S_W\), \(N_W\), and \(\pi_W^*\).

## Tidy summaries and plots

Version 0.0.6 adds dependency-light outputs for reporting and visualization.

```r
fit <- csrr(X, y, mu = 1)

tidy_csrr(fit)
glance_csrr(fit)
tidy_csrr_spectral(fit)
```

The same `tidy_csrr()` interface works with suppression diagnostics,
cross-validation results, and benchmark objects:

```r
diag <- suppression_diagnostics(fit)

tidy_csrr(diag)
summary(diag)
plot(diag)

cv <- cv_csrr(X, y)
tidy_csrr(cv)
glance_csrr(cv)
summary(cv)
```

A fitted CSRR model provides three base-R plot types:

```r
plot(fit, type = "spectrum")
plot(fit, type = "decomposition")
plot(fit, type = "coefficients", top_n = 20)
```

The package intentionally does not require `broom` or `ggplot2`; the tidy
outputs can be passed to either package when users want additional styling.

## Formula interface

Version 0.0.5 supports standard R formula/data workflows while retaining the
matrix API.

```r
fit <- csrr(
  fat ~ .,
  data = meatspec,
  mu = 1
)

coef(fit)
predict(fit, newdata = meatspec[1:5, ])
```

Factors and interactions are expanded using standard `model.matrix()`
semantics. The fitted object stores the terms, training factor levels, and
contrasts so the same design is reconstructed for prediction.

The formula controls the intercept:

```r
csrr(y ~ x1 + x2, data = dat, mu = 1)
csrr(y ~ x1 + x2 - 1, data = dat, mu = 1)
```

The same interface is available for paths, cross-validation, and benchmarking:

```r
cv <- cv_csrr(
  fat ~ .,
  data = development,
  k = 10,
  repeats = 5
)

bench <- benchmark_csrr(
  fat ~ .,
  data = development,
  test_data = test,
  include_pls = TRUE
)
```

`benchmark_csrr()` currently requires an intercept so all comparator methods use matched preprocessing. The core `csrr()`, `csrr_path()`, and `cv_csrr()` formula methods support `-1`/`0 +` formulas.

## Tecator manuscript reproduction

Version 0.0.4 reproduces the complete manuscript comparison using
`benchmark_csrr()`. CSRR, ridge, PCR, and PLS are tuned using the exact same
10-fold partitions repeated 5 times.

```r
bench <- benchmark_csrr(
  X_dev, y_dev,
  x_test = X_test,
  y_test = y_test,
  mu_ratio = 10^seq(-4, 4, length.out = 121),
  ridge_ratio = 10^seq(-4, 4, length.out = 121),
  max_pcr = 30,
  max_pls = 30,
  k = 10,
  repeats = 5,
  seed = 20261013,
  include_pls = TRUE,
  bootstrap_B = 2000
)

bench$test_summary
bench$bootstrap
```

The benchmark object preserves the shared fold assignments and the selected
models. The standalone manuscript script is installed at:

```r
system.file("examples", "tecator-paper.R", package = "csrr")
```

## Development roadmap

The next planned layer is:

1. Formula/data-frame interface.
2. Publication-quality optional plotting methods.
3. Tecator vignette reproducing the manuscript application.
4. Simulation vignette reproducing the diagnostic validation study.
5. Additional variance estimators and heteroscedastic-error support.
6. CRAN-oriented documentation, checks, and continuous integration.

## Important interpretation

The noise-adjusted suppression diagnostics are descriptive in the current
package version. They are not hypothesis tests, posterior probabilities, or
formal inferential quantities.

