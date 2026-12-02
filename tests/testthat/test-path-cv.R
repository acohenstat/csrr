test_that("a one-point path agrees with csrr()", {
  set.seed(101)

  x <- matrix(rnorm(500), 100, 5)
  x[, 2] <- 0.9 * x[, 1] + 0.1 * x[, 2]
  y <- 1 + 2 * x[, 1] - x[, 2] + rnorm(100)

  mu <- 0.75

  fit <- csrr(x, y, mu = mu)
  path <- csrr_path(x, y, mu = mu)

  expect_equal(
    as.numeric(path$coefficients[, 1]),
    as.numeric(coef(fit, include_intercept = FALSE)),
    tolerance = 1e-10
  )

  expect_equal(
    unname(path$intercepts[1]),
    unname(coef(fit)[1]),
    tolerance = 1e-10
  )
})

test_that("suppression path agrees with single-fit diagnostics", {
  set.seed(202)

  x <- matrix(rnorm(720), 80, 9)
  y <- x[, 1] - x[, 2] + rnorm(80)

  mu <- 2
  fit <- csrr(x, y, mu = mu)
  path <- csrr_path(x, y, mu = mu)

  one <- suppression_diagnostics(fit, fraction = 0.25)
  many <- suppression_path(path, fraction = 0.25)$data[1, ]

  expect_equal(many$D_W, one$D_W, tolerance = 1e-10)
  expect_equal(many$omega_W, one$omega_W, tolerance = 1e-10)
  expect_equal(many$pi_hat_W, one$pi_hat_W, tolerance = 1e-10)
  expect_equal(many$psi_W, one$psi_W, tolerance = 1e-10)
})

test_that("suppression path obeys diagnostic bounds", {
  set.seed(303)

  x <- matrix(rnorm(600), 60, 10)
  y <- rnorm(60)

  path <- csrr_path(
    x, y,
    mu_ratio = c(0.01, 0.1, 1, 10, 100)
  )

  sp <- suppression_path(path)$data

  expect_true(all(sp$omega_W >= 0 & sp$omega_W <= 1))
  expect_true(all(sp$pi_hat_W >= 0 & sp$pi_hat_W <= 1))
  expect_true(all(sp$psi_W >= 0))
  expect_true(all(sp$psi_W <= sp$omega_W + 1e-12))
})

test_that("cross-validation returns valid minimum and one-SE models", {
  set.seed(404)

  x <- matrix(rnorm(300), 60, 5)
  y <- 1 + x[, 1] - x[, 2] + rnorm(60)

  cv <- cv_csrr(
    x, y,
    mu_ratio = c(0.01, 0.1, 1, 10),
    k = 5,
    repeats = 2,
    seed = 99
  )

  expect_s3_class(cv, "cv_csrr")
  expect_s3_class(cv$fit_min, "csrr")
  expect_s3_class(cv$fit_1se, "csrr")
  expect_true(cv$mu_ratio_min %in% c(0.01, 0.1, 1, 10))
  expect_true(cv$mu_ratio_1se %in% c(0.01, 0.1, 1, 10))
  expect_equal(length(predict(cv, x, rule = "min")), nrow(x))
})
