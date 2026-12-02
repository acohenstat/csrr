test_that("tidy and glance outputs are data frames", {
  set.seed(601)

  x <- matrix(rnorm(400), 80, 5)
  y <- 1 + x[, 1] - x[, 2] + rnorm(80)

  fit <- csrr(x, y, mu = 1)

  td <- tidy_csrr(fit)
  gl <- glance_csrr(fit)
  sp <- tidy_csrr_spectral(fit)

  expect_s3_class(td, "data.frame")
  expect_s3_class(gl, "data.frame")
  expect_s3_class(sp, "data.frame")

  expect_true(all(c("term", "estimate", "component") %in% names(td)))
  expect_true(all(c("mu", "effective_df", "condition_number") %in%
                    names(gl)))
  expect_true(all(c("theta_real", "theta_suppressed") %in% names(sp)))
})


test_that("suppression diagnostics have tidy and summary methods", {
  set.seed(602)

  x <- matrix(rnorm(600), 60, 10)
  y <- rnorm(60)

  fit <- csrr(x, y, mu = 2)
  d <- suppression_diagnostics(fit)

  td <- tidy_csrr(d)
  sm <- summary(d)

  expect_s3_class(td, "data.frame")
  expect_s3_class(sm, "summary.csrr_suppression")
  expect_equal(as.data.frame(d), td)

  expect_true(all(c(
    "D_W", "omega_W", "pi_hat_W", "psi_W"
  ) %in% names(td)))
})


test_that("CV tidy and glance outputs mark selected tuning values", {
  set.seed(603)

  x <- matrix(rnorm(400), 80, 5)
  y <- x[, 1] + rnorm(80)

  cv <- cv_csrr(
    x, y,
    mu_ratio = c(0.01, 0.1, 1, 10),
    k = 4,
    repeats = 2,
    seed = 10
  )

  td <- tidy_csrr(cv)
  gl <- glance_csrr(cv)
  sm <- summary(cv)

  expect_equal(sum(td$selected_min), 1)
  expect_equal(sum(td$selected_1se), 1)
  expect_s3_class(gl, "data.frame")
  expect_s3_class(sm, "summary.cv_csrr")
})


test_that("benchmark tidy methods expose requested tables", {
  set.seed(604)

  x <- matrix(rnorm(500), 100, 5)
  y <- x[, 1] + rnorm(100)

  out <- benchmark_csrr(
    x[1:80, , drop = FALSE],
    y[1:80],
    x_test = x[81:100, , drop = FALSE],
    y_test = y[81:100],
    mu_ratio = c(0.1, 1),
    ridge_ratio = c(0.1, 1),
    max_pcr = 2,
    include_pls = FALSE,
    k = 4,
    repeats = 2,
    seed = 11,
    bootstrap_B = 100
  )

  expect_s3_class(tidy_csrr(out, table = "cv"), "data.frame")
  expect_s3_class(tidy_csrr(out, table = "test"), "data.frame")
  expect_s3_class(tidy_csrr(out, table = "bootstrap"), "data.frame")
  expect_s3_class(glance_csrr(out), "data.frame")
  expect_s3_class(summary(out), "summary.csrr_benchmark")
})


test_that("plot methods return objects invisibly without error", {
  skip_if_not(capabilities("X11") || identical(Sys.getenv("CI"), "true"))

  set.seed(605)

  x <- matrix(rnorm(300), 60, 5)
  y <- x[, 1] + rnorm(60)
  fit <- csrr(x, y, mu = 1)
  d <- suppression_diagnostics(fit)

  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)

  expect_invisible(plot(fit, type = "spectrum"))
  expect_invisible(plot(fit, type = "decomposition"))
  expect_invisible(plot(fit, type = "coefficients"))
  expect_invisible(plot(d))

  grDevices::dev.off()
  unlink(tmp)
})
