test_that("formula and matrix interfaces agree for numeric predictors", {
  set.seed(501)

  dat <- data.frame(
    y = rnorm(80),
    x1 = rnorm(80),
    x2 = rnorm(80)
  )

  X <- model.matrix(y ~ x1 + x2, dat)[, -1, drop = FALSE]

  fit_formula <- csrr(y ~ x1 + x2, data = dat, mu = 0.5)
  fit_matrix <- csrr(X, dat$y, mu = 0.5)

  expect_equal(
    unname(coef(fit_formula)),
    unname(coef(fit_matrix)),
    tolerance = 1e-10
  )

  expect_equal(
    predict(fit_formula, newdata = dat),
    predict(fit_matrix, newdata = X),
    tolerance = 1e-10
  )
})


test_that("formula interface handles factors and interactions", {
  set.seed(502)

  dat <- data.frame(
    y = rnorm(90),
    x = rnorm(90),
    g = factor(rep(c("A", "B", "C"), each = 30))
  )

  fit <- csrr(y ~ x * g, data = dat, mu = 1)

  expect_s3_class(fit, "csrr")
  expect_true(!is.null(fit$terms))
  expect_true("g" %in% names(fit$xlevels))
  expect_equal(length(predict(fit, newdata = dat)), nrow(dat))

  newdat <- data.frame(
    x = c(-1, 0, 1),
    g = factor(c("A", "B", "C"), levels = levels(dat$g))
  )

  expect_equal(length(predict(fit, newdat)), 3)
})


test_that("formula intercept convention is respected", {
  set.seed(503)

  dat <- data.frame(
    y = rnorm(60),
    x1 = rnorm(60),
    x2 = rnorm(60)
  )

  fit_int <- csrr(y ~ x1 + x2, dat, mu = 1)
  fit_no_int <- csrr(y ~ x1 + x2 - 1, dat, mu = 1)

  expect_true(fit_int$intercept)
  expect_false(fit_no_int$intercept)
})


test_that("formula path and CV return prediction-ready objects", {
  set.seed(504)

  dat <- data.frame(
    y = rnorm(60),
    x1 = rnorm(60),
    x2 = rnorm(60)
  )

  path <- csrr_path(
    y ~ x1 + x2,
    data = dat,
    mu_ratio = c(0.1, 1, 10)
  )

  expect_s3_class(path, "csrr_path")
  expect_equal(
    length(predict(path, newdata = dat, index = 2)),
    nrow(dat)
  )

  cv <- cv_csrr(
    y ~ x1 + x2,
    data = dat,
    mu_ratio = c(0.1, 1, 10),
    k = 5,
    repeats = 2,
    seed = 77
  )

  expect_s3_class(cv, "cv_csrr")
  expect_equal(
    length(predict(cv, newdata = dat, rule = "min")),
    nrow(dat)
  )
})


test_that("formula benchmark accepts development and test data frames", {
  set.seed(505)

  dat <- data.frame(
    y = rnorm(90),
    x1 = rnorm(90),
    x2 = rnorm(90)
  )

  dev <- dat[1:70, ]
  tst <- dat[71:90, ]

  out <- benchmark_csrr(
    y ~ x1 + x2,
    data = dev,
    test_data = tst,
    mu_ratio = c(0.1, 1),
    ridge_ratio = c(0.1, 1),
    max_pcr = 2,
    include_pls = FALSE,
    k = 5,
    repeats = 2,
    seed = 88,
    bootstrap_B = 0
  )

  expect_s3_class(out, "csrr_benchmark")
  expect_true(all(c("CSRR", "Ridge", "PCR", "OLS") %in%
                    out$test_summary$method))
  expect_true(!is.null(out$terms))
})


test_that("unseen factor levels produce a prediction error", {
  set.seed(506)

  dat <- data.frame(
    y = rnorm(40),
    g = factor(rep(c("A", "B"), 20)),
    x = rnorm(40)
  )

  fit <- csrr(y ~ g + x, data = dat, mu = 1)

  newdat <- data.frame(
    g = factor("C"),
    x = 0
  )

  expect_error(predict(fit, newdat))
})


test_that("benchmark formula currently requires an intercept", {
  set.seed(507)

  dat <- data.frame(
    y = rnorm(50),
    x1 = rnorm(50),
    x2 = rnorm(50)
  )

  expect_error(
    benchmark_csrr(
      y ~ x1 + x2 - 1,
      data = dat,
      mu_ratio = c(0.1, 1),
      ridge_ratio = c(0.1, 1),
      max_pcr = 2,
      include_pls = FALSE,
      k = 5,
      repeats = 2,
      bootstrap_B = 0
    ),
    "requires a formula with an intercept"
  )
})
