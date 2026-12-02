test_that("benchmark uses exactly the CSRR fold assignments", {
  set.seed(123)

  x <- matrix(rnorm(500), 100, 5)
  y <- 1 + x[, 1] - 0.5 * x[, 2] + rnorm(100)

  out <- benchmark_csrr(
    x, y,
    mu_ratio = c(0.01, 0.1, 1),
    ridge_ratio = c(0.01, 0.1, 1),
    max_pcr = 3,
    include_pls = FALSE,
    k = 5,
    repeats = 2,
    seed = 91,
    bootstrap_B = 0
  )

  expect_s3_class(out, "csrr_benchmark")
  expect_identical(out$folds, out$cv$CSRR$folds)
  expect_true(all(c("CSRR", "Ridge", "PCR") %in% out$cv_summary$method))
})

test_that("benchmark returns held-out metrics and bootstrap contrasts", {
  set.seed(456)

  x <- matrix(rnorm(600), 120, 5)
  y <- 2 + x[, 1] - x[, 2] + rnorm(120)

  dev <- 1:90
  test <- 91:120

  out <- benchmark_csrr(
    x[dev, , drop = FALSE],
    y[dev],
    x_test = x[test, , drop = FALSE],
    y_test = y[test],
    mu_ratio = c(0.01, 0.1, 1),
    ridge_ratio = c(0.01, 0.1, 1),
    max_pcr = 3,
    include_pls = FALSE,
    k = 5,
    repeats = 2,
    seed = 92,
    bootstrap_B = 200
  )

  expect_true(all(c("CSRR", "Ridge", "PCR", "OLS") %in%
                    out$test_summary$method))
  expect_true(all(is.finite(out$test_summary$test_RMSE)))
  expect_true(all(c("CSRR - Ridge", "CSRR - PCR") %in%
                    out$bootstrap$contrast))
})

test_that("PLS benchmark works when the optional package is installed", {
  skip_if_not_installed("pls")

  set.seed(789)

  x <- matrix(rnorm(400), 80, 5)
  y <- x[, 1] + rnorm(80)

  out <- benchmark_csrr(
    x, y,
    mu_ratio = c(0.1, 1),
    ridge_ratio = c(0.1, 1),
    max_pcr = 2,
    max_pls = 2,
    include_pls = TRUE,
    k = 4,
    repeats = 2,
    seed = 93,
    bootstrap_B = 0
  )

  expect_true("PLS" %in% out$cv_summary$method)
  expect_true(out$cv$PLS$selected_components %in% 1:2)
})
