test_that("retained-suppressed identities hold numerically", {
  set.seed(20261014)

  n <- 100
  p <- 12
  z <- matrix(rnorm(n * p), n, p)
  x <- z
  x[, 2] <- 0.95 * x[, 1] + 0.05 * z[, 2]
  beta <- c(2, -1, rep(0, p - 2))
  y <- as.vector(x %*% beta + rnorm(n, sd = 0.5))

  fit <- csrr(x, y, mu = 1)

  expect_lt(fit$identity_error[["spectral"]], 1e-10)
  expect_lt(fit$identity_error[["coefficient"]], 1e-10)
  expect_lt(fit$identity_error[["residual_score"]], 1e-8)

  sp <- csrr_spectral(fit)

  expect_equal(
    sp$theta_ls,
    sp$theta_real + sp$theta_suppressed,
    tolerance = 1e-10
  )

  expect_equal(
    sp$theta_suppressed,
    -(fit$mu / sp$d) * sp$theta_imag,
    tolerance = 1e-10
  )
})

test_that("prediction uses the real component", {
  set.seed(11)
  x <- matrix(rnorm(200), 40, 5)
  y <- 1 + x[, 1] - 2 * x[, 2] + rnorm(40)

  fit <- csrr(x, y, mu = 0.5)

  direct <- as.vector(
    coef(fit, type = "real")[1] +
      x %*% coef(fit, type = "real", include_intercept = FALSE)
  )

  expect_equal(predict(fit), direct, tolerance = 1e-12)
})

test_that("suppression diagnostics obey their bounds", {
  set.seed(22)
  x <- matrix(rnorm(600), 60, 10)
  y <- rnorm(60)

  fit <- csrr(x, y, mu = 2)
  d <- suppression_diagnostics(fit)

  expect_gte(d$omega_W, 0)
  expect_lte(d$omega_W, 1)
  expect_gte(d$pi_hat_W, 0)
  expect_lte(d$pi_hat_W, 1)
  expect_gte(d$psi_W, 0)
  expect_lte(d$psi_W, d$omega_W + 1e-12)
})
