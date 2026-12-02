# Reproduce the full Tecator manuscript comparison.
#
# Required packages:
#   csrr
#   faraway
#   pls
#
# Analysis specification:
#   development observations: 1:172
#   held-out test observations: 173:215
#   shared repeated CV: 10 folds x 5 repeats
#   seed: 20261013
#   weak spectral subspace: bottom 25%
#   no predictor variance scaling

library(csrr)

if (!requireNamespace("faraway", quietly = TRUE)) {
  stop("Install the 'faraway' package to run this example.")
}
if (!requireNamespace("pls", quietly = TRUE)) {
  stop("Install the 'pls' package to reproduce the PLS comparator.")
}

data("meatspec", package = "faraway")

X <- as.matrix(faraway::meatspec[, paste0("V", 1:100)])
y <- faraway::meatspec$fat

dev <- 1:172
test <- 173:215

X_dev <- X[dev, , drop = FALSE]
y_dev <- y[dev]
X_test <- X[test, , drop = FALSE]
y_test <- y[test]

ratio_grid <- 10^seq(-4, 4, length.out = 121)

bench <- benchmark_csrr(
  x = X_dev,
  y = y_dev,
  x_test = X_test,
  y_test = y_test,
  mu_ratio = ratio_grid,
  ridge_ratio = ratio_grid,
  max_pcr = 30,
  max_pls = 30,
  k = 10,
  repeats = 5,
  seed = 20261013,
  intercept = TRUE,
  standardize = FALSE,
  include_pls = TRUE,
  bootstrap_B = 2000,
  conf = 0.95
)

print(bench)

# Primary CSRR model and suppression diagnostics.
fit_csrr <- bench$cv$CSRR$fit_min

diag_csrr <- suppression_diagnostics(
  fit_csrr,
  fraction = 0.25
)

cat("\nCSRR suppression diagnostics:\n")
print(diag_csrr)

cat("\nCSRR numerical identities:\n")
print(fit_csrr$identity_error)

# Manuscript-facing tables:
performance_table <- bench$test_summary
bootstrap_table <- bench$bootstrap

print(performance_table)
print(bootstrap_table)

# Regularization and suppression paths.
plot(bench$cv$CSRR)
plot(bench$cv$CSRR$path, what = "df")

supp_path <- suppression_path(
  bench$cv$CSRR$path,
  fraction = 0.25
)

plot(supp_path, metric = "all")

# Objects retained for downstream manuscript tables/figures:
results <- list(
  benchmark = bench,
  performance_table = performance_table,
  bootstrap_table = bootstrap_table,
  csrr_suppression = diag_csrr,
  csrr_identity_error = fit_csrr$identity_error
)
