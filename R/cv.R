#' Repeated K-Fold Cross-Validation for CSRR
#'
#' Tunes CSRR using either a numeric design matrix or a formula/data interface.
#'
#' @param x Numeric design matrix/data frame or formula.
#' @param ... Additional method arguments.
#' @return An object of class `"cv_csrr"`.
#' @export
cv_csrr <- function(x, ...) {
  UseMethod("cv_csrr")
}


#' @rdname cv_csrr
#' @param data Data frame for the formula method.
#' @param mu_ratio Positive candidate tuning ratios.
#' @param n_mu Number of automatically generated tuning values.
#' @param min_ratio Minimum ratio.
#' @param max_ratio Maximum ratio.
#' @param k Number of folds.
#' @param repeats Number of repeated fold partitions.
#' @param seed Random seed.
#' @param subset Optional row subset.
#' @param na.action Missing-data action.
#' @param contrasts Optional formula contrasts.
#' @param standardize Standardize within each training fold.
#' @param tol Relative numerical rank tolerance.
#' @param model Retain the formula model frame.
#' @export
cv_csrr.formula <- function(
    x, data = parent.frame(),
    mu_ratio = NULL,
    n_mu = 100L, min_ratio = 1e-4, max_ratio = 1e4,
    k = 10L, repeats = 5L, seed = 20261014,
    subset = NULL,
    na.action = stats::na.omit,
    contrasts = NULL,
    standardize = FALSE,
    tol = sqrt(.Machine$double.eps),
    model = TRUE, ...) {

  call <- match.call()

  design <- .csrr_formula_design(
    formula = x,
    data = data,
    subset = subset,
    na.action = na.action,
    contrasts = contrasts
  )

  fit <- cv_csrr.default(
    x = design$x,
    y = design$y,
    mu_ratio = mu_ratio,
    n_mu = n_mu,
    min_ratio = min_ratio,
    max_ratio = max_ratio,
    k = k,
    repeats = repeats,
    seed = seed,
    intercept = design$info$intercept,
    standardize = standardize,
    tol = tol
  )

  fit$call <- call
  fit$formula <- design$info$formula
  fit$terms <- design$info$terms
  fit$xlevels <- design$info$xlevels
  fit$contrasts <- design$info$contrasts
  fit$formula_columns <- design$info$column_names
  fit$na.action <- design$info$na.action
  fit$formula_info <- design$info

  fit$fit_min <- .csrr_attach_formula(
    fit$fit_min, design, call, keep_model = model
  )
  fit$fit_1se <- .csrr_attach_formula(
    fit$fit_1se, design, call, keep_model = model
  )
  fit$path <- .csrr_attach_formula(
    fit$path, design, call, keep_model = model
  )

  if (model) {
    fit$model <- design$model
  }

  fit
}



#' Repeated K-Fold Cross-Validation for CSRR
#'
#' Tunes the dimensionless ratio `mu / median(d)` rather than a single
#' absolute `mu`. Within each training fold the ratio is translated to the
#' fold-specific spectral scale. This avoids using validation-fold predictor
#' geometry to determine the absolute regularization scale.
#'
#' @param x Numeric design matrix or data frame.
#' @param y Numeric response vector.
#' @param mu_ratio Positive vector of candidate ratios. If NULL, a logarithmic
#'   default grid is used.
#' @param n_mu Number of default grid points.
#' @param min_ratio Minimum default ratio.
#' @param max_ratio Maximum default ratio.
#' @param k Number of folds.
#' @param repeats Number of repeated K-fold partitions.
#' @param seed Random seed used to generate folds.
#' @param intercept Include an unpenalized intercept.
#' @param standardize Standardize within each training fold.
#' @param tol Relative singular-value tolerance.
#'
#' @param ... Reserved for method dispatch; currently unused.
#' @return An object of class `"cv_csrr"`.
#' @export
cv_csrr.default <- function(x, y, mu_ratio = NULL,
                    n_mu = 100L, min_ratio = 1e-4,
                    max_ratio = 1e4,
                    k = 10L, repeats = 5L,
                    seed = 20261014,
                    intercept = TRUE,
                    standardize = FALSE,
                    tol = sqrt(.Machine$double.eps), ...) {

  x <- .csrr_numeric_matrix(x)
  y <- as.numeric(y)

  if (length(y) != nrow(x)) {
    stop("Length of 'y' must equal nrow(x).", call. = FALSE)
  }
  if (anyNA(x) || anyNA(y)) {
    stop("Missing values are not supported.", call. = FALSE)
  }

  if (is.null(mu_ratio)) {
    mu_ratio <- .csrr_mu_ratio_grid(
      n_mu = n_mu,
      min_ratio = min_ratio,
      max_ratio = max_ratio
    )
  } else {
    mu_ratio <- sort(unique(as.numeric(mu_ratio)))
    if (!length(mu_ratio) || any(!is.finite(mu_ratio)) ||
        any(mu_ratio <= 0)) {
      stop("'mu_ratio' must contain finite positive values.",
           call. = FALSE)
    }
  }

  n <- nrow(x)
  folds <- .csrr_make_folds(n, k, repeats, seed)

  m <- length(mu_ratio)
  repeat_rmse <- matrix(
    NA_real_,
    nrow = repeats,
    ncol = m,
    dimnames = list(
      paste0("repeat", seq_len(repeats)),
      paste0("ratio", seq_len(m))
    )
  )

  for (b in seq_len(repeats)) {
    pred <- matrix(NA_real_, nrow = n, ncol = m)

    for (fold in seq_len(k)) {
      test_idx <- which(folds[[b]] == fold)
      train_idx <- setdiff(seq_len(n), test_idx)

      path <- csrr_path.default(
        x = x[train_idx, , drop = FALSE],
        y = y[train_idx],
        mu_ratio = mu_ratio,
        intercept = intercept,
        standardize = standardize,
        tol = tol
      )

      pred[test_idx, ] <- sweep(
        x[test_idx, , drop = FALSE] %*% path$coefficients,
        2L,
        path$intercepts,
        FUN = "+"
      )
    }

    repeat_rmse[b, ] <- sqrt(
      colMeans((y - pred)^2)
    )
  }

  mean_rmse <- colMeans(repeat_rmse)
  se_rmse <- if (repeats > 1L) {
    apply(repeat_rmse, 2L, stats::sd) / sqrt(repeats)
  } else {
    rep(NA_real_, m)
  }

  index_min <- which.min(mean_rmse)

  if (all(is.na(se_rmse))) {
    index_1se <- index_min
  } else {
    cutoff <- mean_rmse[index_min] + se_rmse[index_min]
    eligible <- which(mean_rmse <= cutoff)
    index_1se <- eligible[which.max(mu_ratio[eligible])]
  }

  full_path <- csrr_path.default(
    x = x,
    y = y,
    mu_ratio = mu_ratio,
    intercept = intercept,
    standardize = standardize,
    tol = tol
  )

  fit_min <- csrr.default(
    x = x,
    y = y,
    mu = full_path$mu[index_min],
    intercept = intercept,
    standardize = standardize,
    tol = tol
  )

  fit_1se <- csrr.default(
    x = x,
    y = y,
    mu = full_path$mu[index_1se],
    intercept = intercept,
    standardize = standardize,
    tol = tol
  )

  cv_table <- data.frame(
    index = seq_len(m),
    mu_ratio = mu_ratio,
    mu_full = full_path$mu,
    mean_rmse = mean_rmse,
    se_rmse = se_rmse,
    effective_df_full = full_path$effective_df
  )

  structure(
    list(
      call = match.call(),
      cv = cv_table,
      repeat_rmse = repeat_rmse,
      folds = folds,
      k = k,
      repeats = repeats,
      seed = seed,
      index_min = index_min,
      index_1se = index_1se,
      mu_ratio_min = mu_ratio[index_min],
      mu_ratio_1se = mu_ratio[index_1se],
      mu_min = full_path$mu[index_min],
      mu_1se = full_path$mu[index_1se],
      fit_min = fit_min,
      fit_1se = fit_1se,
      path = full_path
    ),
    class = "cv_csrr"
  )
}

#' @export
print.cv_csrr <- function(x, ...) {
  cat("Repeated K-Fold Cross-Validation for CSRR\n")
  cat(" ", x$repeats, "x", x$k, "-fold CV\n", sep = "")
  cat("  minimum-RMSE mu ratio =",
      format(x$mu_ratio_min, digits = 6), "\n")
  cat("  one-SE mu ratio =",
      format(x$mu_ratio_1se, digits = 6), "\n")
  cat("  minimum CV RMSE =",
      format(x$cv$mean_rmse[x$index_min], digits = 6), "\n")
  invisible(x)
}

#' @export
coef.cv_csrr <- function(object, rule = c("min", "1se"), ...) {
  rule <- match.arg(rule)
  fit <- if (rule == "min") object$fit_min else object$fit_1se
  stats::coef(fit, ...)
}

#' @export
predict.cv_csrr <- function(object, newdata = NULL,
                            rule = c("min", "1se"), ...) {
  rule <- match.arg(rule)
  fit <- if (rule == "min") object$fit_min else object$fit_1se
  stats::predict(fit, newdata = newdata, ...)
}

#' Plot the CSRR Cross-Validation Curve
#'
#' @param x A `"cv_csrr"` object.
#' @param log_x Plot `mu_ratio` on a logarithmic axis.
#' @param show_1se Show the one-standard-error selection.
#' @param ... Additional graphical arguments.
#' @export
plot.cv_csrr <- function(x, log_x = TRUE, show_1se = TRUE, ...) {
  dat <- x$cv

  graphics::plot(
    dat$mu_ratio,
    dat$mean_rmse,
    type = "l",
    log = if (log_x) "x" else "",
    xlab = expression(mu / median(d)),
    ylab = "Repeated-CV RMSE",
    ...
  )

  if (!all(is.na(dat$se_rmse))) {
    graphics::segments(
      dat$mu_ratio,
      dat$mean_rmse - dat$se_rmse,
      dat$mu_ratio,
      dat$mean_rmse + dat$se_rmse
    )
  }

  graphics::abline(v = x$mu_ratio_min, lty = 2)

  if (show_1se) {
    graphics::abline(v = x$mu_ratio_1se, lty = 3)
  }

  invisible(x)
}
