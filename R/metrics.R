#' Prediction Performance Metrics
#'
#' Computes common prediction metrics for a continuous outcome.
#'
#' @param truth Numeric vector of observed outcomes.
#' @param prediction Numeric vector of predicted outcomes.
#'
#' @return A named numeric vector containing RMSE, MAE, and R-squared.
#' @export
prediction_metrics <- function(truth, prediction) {
  truth <- as.numeric(truth)
  prediction <- as.numeric(prediction)

  if (length(truth) != length(prediction)) {
    stop("'truth' and 'prediction' must have equal length.",
         call. = FALSE)
  }
  if (!length(truth)) {
    stop("'truth' and 'prediction' must be nonempty.",
         call. = FALSE)
  }
  if (anyNA(truth) || anyNA(prediction) ||
      any(!is.finite(truth)) || any(!is.finite(prediction))) {
    stop("'truth' and 'prediction' must contain finite, nonmissing values.",
         call. = FALSE)
  }

  err <- truth - prediction
  rmse <- sqrt(mean(err^2))
  mae <- mean(abs(err))

  sst <- sum((truth - mean(truth))^2)
  r2 <- if (sst > 0) {
    1 - sum(err^2) / sst
  } else {
    NA_real_
  }

  c(RMSE = rmse, MAE = mae, R2 = r2)
}


#' Paired Bootstrap for a Difference in RMSE
#'
#' Uses paired resampling of held-out observations to summarize uncertainty
#' in the RMSE difference between two fixed sets of predictions.
#'
#' @param truth Numeric vector of observed outcomes.
#' @param prediction_a Predictions from method A.
#' @param prediction_b Predictions from method B.
#' @param B Number of bootstrap resamples.
#' @param conf Confidence level for the percentile interval.
#' @param seed Optional random seed.
#'
#' @return An object of class `"csrr_rmse_bootstrap"`.
#' @export
paired_rmse_bootstrap <- function(truth, prediction_a, prediction_b,
                                  B = 2000L, conf = 0.95,
                                  seed = 20261014) {
  truth <- as.numeric(truth)
  prediction_a <- as.numeric(prediction_a)
  prediction_b <- as.numeric(prediction_b)

  n <- length(truth)
  if (length(prediction_a) != n || length(prediction_b) != n) {
    stop("All vectors must have equal length.", call. = FALSE)
  }
  if (n < 2L) {
    stop("At least two paired observations are required.", call. = FALSE)
  }
  if (anyNA(c(truth, prediction_a, prediction_b)) ||
      any(!is.finite(c(truth, prediction_a, prediction_b)))) {
    stop("Inputs must contain finite, nonmissing values.", call. = FALSE)
  }

  B <- as.integer(B)
  if (!is.finite(B) || B < 100L) {
    stop("'B' must be an integer >= 100.", call. = FALSE)
  }
  if (!is.finite(conf) || conf <= 0 || conf >= 1) {
    stop("'conf' must lie strictly between 0 and 1.", call. = FALSE)
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }

  rmse <- function(y, p) sqrt(mean((y - p)^2))

  observed <- rmse(truth, prediction_a) -
    rmse(truth, prediction_b)

  boot_diff <- numeric(B)

  for (b in seq_len(B)) {
    idx <- sample.int(n, size = n, replace = TRUE)
    boot_diff[b] <-
      rmse(truth[idx], prediction_a[idx]) -
      rmse(truth[idx], prediction_b[idx])
  }

  alpha <- 1 - conf
  ci <- as.numeric(stats::quantile(
    boot_diff,
    probs = c(alpha / 2, 1 - alpha / 2),
    names = FALSE,
    type = 7
  ))

  out <- list(
    observed = observed,
    median = stats::median(boot_diff),
    conf = conf,
    lower = ci[1],
    upper = ci[2],
    B = B,
    seed = seed,
    bootstrap = boot_diff
  )

  class(out) <- "csrr_rmse_bootstrap"
  out
}


#' @export
print.csrr_rmse_bootstrap <- function(x, ...) {
  cat("Paired Bootstrap Difference in RMSE\n")
  cat("  definition: RMSE(A) - RMSE(B)\n")
  cat("  observed:", format(x$observed, digits = 6), "\n")
  cat("  bootstrap median:", format(x$median, digits = 6), "\n")
  cat(" ", format(100 * x$conf, digits = 4),
      "% percentile interval: [",
      format(x$lower, digits = 6), ", ",
      format(x$upper, digits = 6), "]\n", sep = "")
  cat("  bootstrap resamples:", x$B, "\n")
  invisible(x)
}
