#' Fit a CSRR Regularization Path
#'
#' Fits a CSRR path using either a numeric design matrix or a standard
#' formula/data interface.
#'
#' @param x Numeric design matrix/data frame or formula.
#' @param ... Additional method arguments.
#' @return An object of class `"csrr_path"`.
#' @export
csrr_path <- function(x, ...) {
  UseMethod("csrr_path")
}


#' @rdname csrr_path
#' @param data Data frame for the formula method.
#' @param mu Optional positive vector of absolute regularization parameters.
#' @param mu_ratio Optional positive vector of dimensionless ratios.
#' @param n_mu Number of automatically generated path points.
#' @param min_ratio Minimum automatically generated ratio.
#' @param max_ratio Maximum automatically generated ratio.
#' @param subset Optional row subset.
#' @param na.action Missing-data action.
#' @param contrasts Optional contrasts passed to `model.matrix()`.
#' @param standardize Standardize predictor columns.
#' @param tol Relative numerical rank tolerance.
#' @param model Retain the formula model frame.
#' @export
csrr_path.formula <- function(
    x, data = parent.frame(),
    mu = NULL, mu_ratio = NULL,
    n_mu = 100L, min_ratio = 1e-4, max_ratio = 1e4,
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

  fit <- csrr_path.default(
    x = design$x,
    y = design$y,
    mu = mu,
    mu_ratio = mu_ratio,
    n_mu = n_mu,
    min_ratio = min_ratio,
    max_ratio = max_ratio,
    intercept = design$info$intercept,
    standardize = standardize,
    tol = tol
  )

  .csrr_attach_formula(
    fit,
    design = design,
    call = call,
    keep_model = model
  )
}



#' Fit a CSRR Regularization Path
#'
#' Fits CSRR over a sequence of regularization parameters using one singular
#' value decomposition of the design matrix. By default, the path is defined
#' on the scale `mu_ratio = mu / median(d)`, where `d` contains the positive
#' eigenvalues of the centered/scaled cross-product matrix.
#'
#' @param x Numeric design matrix or data frame.
#' @param y Numeric response vector.
#' @param mu Optional positive vector of absolute CSRR regularization
#'   parameters.
#' @param mu_ratio Optional positive vector of ratios relative to the median
#'   nonzero eigenvalue. Ignored when `mu` is supplied.
#' @param n_mu Number of default path points.
#' @param min_ratio Minimum default `mu_ratio`.
#' @param max_ratio Maximum default `mu_ratio`.
#' @param intercept Include an unpenalized intercept.
#' @param standardize Standardize predictors within the supplied data.
#' @param tol Relative singular-value tolerance for numerical rank.
#'
#' @param ... Reserved for method dispatch; currently unused.
#' @return An object of class `"csrr_path"`.
#' @export
csrr_path.default <- function(x, y, mu = NULL, mu_ratio = NULL,
                      n_mu = 100L, min_ratio = 1e-4,
                      max_ratio = 1e4, intercept = TRUE,
                      standardize = FALSE,
                      tol = sqrt(.Machine$double.eps), ...) {

  prep <- .csrr_prepare_xy(
    x, y,
    intercept = intercept,
    standardize = standardize,
    tol = tol
  )

  if (!is.null(mu)) {
    mu <- sort(unique(as.numeric(mu)))
    if (!length(mu) || any(!is.finite(mu)) || any(mu <= 0)) {
      stop("'mu' must contain finite positive values.", call. = FALSE)
    }
    mu_ratio <- mu / prep$spectrum_scale
  } else {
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
    mu <- mu_ratio * prep$spectrum_scale
  }

  m <- length(mu)
  r <- prep$rank
  p <- prep$p

  filter_mat <- outer(
    prep$d, mu,
    FUN = function(d, m) d^2 / (d^2 + m^2)
  )

  suppress_mat <- 1 - filter_mat

  imag_factor <- outer(
    prep$d, mu,
    FUN = function(d, m) -(m * d) / (d^2 + m^2)
  )

  theta_real <- filter_mat * prep$theta_ls
  theta_suppressed <- suppress_mat * prep$theta_ls
  theta_imag <- imag_factor * prep$theta_ls

  beta_real_work <- prep$V %*% theta_real
  beta_suppressed_work <- prep$V %*% theta_suppressed
  beta_imag_work <- prep$V %*% theta_imag

  beta_real <- beta_real_work / prep$x_scale
  beta_suppressed <- beta_suppressed_work / prep$x_scale
  beta_imag <- beta_imag_work / prep$x_scale

  rownames(beta_real) <- rownames(beta_suppressed) <-
    rownames(beta_imag) <- prep$names
  colnames(beta_real) <- colnames(beta_suppressed) <-
    colnames(beta_imag) <- paste0("mu", seq_len(m))

  intercept_real <- if (intercept) {
    prep$y_center - as.vector(crossprod(prep$x_center, beta_real))
  } else {
    rep(0, m)
  }

  fitted_mat <- sweep(prep$x %*% beta_real, 2L,
                      intercept_real, FUN = "+")
  residual_mat <- prep$y - fitted_mat
  train_rmse <- sqrt(colMeans(residual_mat^2))

  effective_df_path <- colSums(filter_mat) + as.integer(intercept)

  structure(
    list(
      call = match.call(),
      n = prep$n,
      p = prep$p,
      rank = prep$rank,
      intercept = intercept,
      standardize = standardize,
      tol = tol,
      mu = mu,
      mu_ratio = mu_ratio,
      spectrum_scale = prep$spectrum_scale,
      effective_df = effective_df_path,
      train_rmse = train_rmse,
      coefficients = beta_real,
      coefficients_imaginary = beta_imag,
      coefficients_suppressed = beta_suppressed,
      intercepts = intercept_real,
      spectral = list(
        d = prep$d,
        singular_values = prep$singular_values,
        theta_ls = prep$theta_ls,
        theta_real = theta_real,
        theta_imag = theta_imag,
        theta_suppressed = theta_suppressed,
        filter = filter_mat,
        suppression = suppress_mat,
        V = prep$V
      ),
      x_center = prep$x_center,
      x_scale = prep$x_scale,
      y_center = prep$y_center,
      sigma2_hat = prep$sigma2_hat,
      df_residual_ls = prep$df_resid_ls,
      condition_number = prep$condition_number
    ),
    class = "csrr_path"
  )
}

#' @export
print.csrr_path <- function(x, ...) {
  cat("CSRR Regularization Path\n")
  cat("  n =", x$n, " p =", x$p, " rank =", x$rank, "\n")
  cat("  path points =", length(x$mu), "\n")
  cat("  mu ratio range =",
      format(min(x$mu_ratio), digits = 5), "to",
      format(max(x$mu_ratio), digits = 5), "\n")
  cat("  effective df range =",
      format(min(x$effective_df), digits = 5), "to",
      format(max(x$effective_df), digits = 5), "\n")
  invisible(x)
}

#' @export
coef.csrr_path <- function(object, index = NULL, mu = NULL,
                           type = c("real", "imaginary", "suppressed"),
                           include_intercept = TRUE, ...) {
  type <- match.arg(type)

  if (!is.null(mu)) {
    index <- which.min(abs(log(object$mu) - log(mu)))
  }
  if (is.null(index)) {
    stop("Supply either 'index' or 'mu'.", call. = FALSE)
  }
  index <- as.integer(index)[1L]
  if (index < 1L || index > length(object$mu)) {
    stop("'index' is outside the fitted path.", call. = FALSE)
  }

  b <- switch(
    type,
    real = object$coefficients[, index],
    imaginary = object$coefficients_imaginary[, index],
    suppressed = object$coefficients_suppressed[, index]
  )

  if (!include_intercept) return(b)

  int <- switch(
    type,
    real = object$intercepts[index],
    imaginary = -sum(object$x_center * b),
    suppressed = NA_real_
  )

  c("(Intercept)" = int, b)
}

#' @export
predict.csrr_path <- function(object, newdata, index = NULL,
                              mu = NULL,
                              na.action = stats::na.pass, ...) {
  if (!is.null(mu)) {
    index <- which.min(abs(log(object$mu) - log(mu)))
  }
  if (is.null(index)) {
    stop("Supply either 'index' or 'mu'.", call. = FALSE)
  }

  x_new <- .csrr_predict_matrix(
    object,
    newdata = newdata,
    na.action = na.action
  )

  if (ncol(x_new) != object$p) {
    stop("'newdata' has the wrong predictor design.", call. = FALSE)
  }

  index <- as.integer(index)[1L]

  as.vector(
    object$intercepts[index] +
      x_new %*% object$coefficients[, index]
  )
}

#' Plot a CSRR Path
#'
#' @param x A `"csrr_path"` object.
#' @param what Either `"coefficients"` or `"df"`.
#' @param x_axis Either `"mu_ratio"` or `"mu"`.
#' @param log_x Plot the horizontal axis on the log scale.
#' @param ... Additional graphical arguments.
#' @export
plot.csrr_path <- function(x,
                           what = c("coefficients", "df"),
                           x_axis = c("mu_ratio", "mu"),
                           log_x = TRUE, ...) {
  what <- match.arg(what)
  x_axis <- match.arg(x_axis)

  xx <- if (x_axis == "mu_ratio") x$mu_ratio else x$mu
  xlab <- if (x_axis == "mu_ratio") expression(mu / median(d)) else expression(mu)

  if (what == "df") {
    graphics::plot(
      xx, x$effective_df,
      type = "l",
      log = if (log_x) "x" else "",
      xlab = xlab,
      ylab = "Effective degrees of freedom",
      ...
    )
    return(invisible(x))
  }

  graphics::matplot(
    xx, t(x$coefficients),
    type = "l",
    lty = 1,
    log = if (log_x) "x" else "",
    xlab = xlab,
    ylab = "Real CSRR coefficient",
    ...
  )

  invisible(x)
}
