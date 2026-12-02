test_that("prediction_metrics returns exact simple-case values", {
  truth <- c(1, 2, 3)
  pred <- c(1, 2, 4)

  out <- prediction_metrics(truth, pred)

  expect_equal(unname(out["RMSE"]), sqrt(1 / 3), tolerance = 1e-12)
  expect_equal(unname(out["MAE"]), 1 / 3, tolerance = 1e-12)
  expect_true(is.finite(out["R2"]))
})

test_that("paired bootstrap gives zero for identical predictions", {
  truth <- 1:20
  pred <- truth + rep(c(-0.5, 0.5), 10)

  out <- paired_rmse_bootstrap(
    truth,
    pred,
    pred,
    B = 200,
    seed = 10
  )

  expect_equal(out$observed, 0, tolerance = 1e-14)
  expect_equal(out$median, 0, tolerance = 1e-14)
  expect_equal(out$lower, 0, tolerance = 1e-14)
  expect_equal(out$upper, 0, tolerance = 1e-14)
})
