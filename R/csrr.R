#' Fit Complex-Shift Regularized Regression
#'
#' Fits complex-shift regularized regression using either a numeric
#' design matrix and response or a standard R formula/data interface.
#'
#' @param x A numeric design matrix/data frame or a model formula.
#' @param ... Additional arguments passed to a method.
#'
#' @return An object of class `"csrr"`.
#' @export
csrr <- function(x, ...) {
  UseMethod("csrr")
}


#' @rdname csrr
#' @param data Data frame used with the formula method.
#' @param mu Positive regularization parameter.
#' @param subset Optional row subset for the formula method.
#' @param na.action Missing-data action for the formula method.
#' @param contrasts Optional contrasts passed to [stats::model.matrix()].
#' @param standardize Logical; standardize predictor columns after formula
#'   expansion.
#' @param tol Relative singular-value tolerance.
#' @param model Logical; retain the formula model frame.
#' @export
csrr.formula <- function(x, data = parent.frame(), mu,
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

  fit <- csrr.default(
    x = design$x,
    y = design$y,
    mu = mu,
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


#' @rdname csrr
#' @param y Numeric response vector for the default matrix method.
#' @param intercept Logical; include an unpenalized intercept in the matrix
#'   interface.
#' @export
csrr.default <- function(x, y, mu, intercept = TRUE, standardize = FALSE,
                         tol = sqrt(.Machine$double.eps), ...) {

  x <- .csrr_numeric_matrix(x)
  y <- as.numeric(y)

  n <- nrow(x)
  p <- ncol(x)

  if (length(y) != n) {
    stop("Length of 'y' must equal nrow(x).", call. = FALSE)
  }
  if (anyNA(x) || anyNA(y)) {
    stop("Missing values are not supported in csrr() version 0.0.1.",
         call. = FALSE)
  }
  if (!is.finite(mu) || length(mu) != 1L || mu <= 0) {
    stop("'mu' must be one finite positive number.", call. = FALSE)
  }
  if (!is.finite(tol) || length(tol) != 1L || tol <= 0) {
    stop("'tol' must be one finite positive number.", call. = FALSE)
  }

  nm <- colnames(x)
  if (is.null(nm)) {
    nm <- paste0("x", seq_len(p))
    colnames(x) <- nm
  }

  x_center <- if (intercept) colMeans(x) else rep(0, p)
  y_center <- if (intercept) mean(y) else 0

  x_work <- sweep(x, 2L, x_center, FUN = "-")

  if (standardize) {
    x_scale <- apply(x_work, 2L, stats::sd)
    bad <- !is.finite(x_scale) | x_scale == 0
    if (any(bad)) {
      stop(
        "Cannot standardize constant or zero-variance predictor(s): ",
        paste(nm[bad], collapse = ", "),
        call. = FALSE
      )
    }
    x_work <- sweep(x_work, 2L, x_scale, FUN = "/")
  } else {
    x_scale <- rep(1, p)
  }

  y_work <- y - y_center

  sv <- svd(x_work, nu = min(n, p), nv = min(n, p))
  if (!length(sv$d) || max(sv$d) == 0) {
    stop("The design matrix has numerical rank zero.", call. = FALSE)
  }

  keep <- sv$d > tol * max(sv$d)
  r <- sum(keep)
  if (r < 1L) {
    stop("No singular values exceed the numerical rank tolerance.",
         call. = FALSE)
  }

  U <- sv$u[, keep, drop = FALSE]
  V <- sv$v[, keep, drop = FALSE]
  singular_values <- sv$d[keep]
  d <- singular_values^2

  theta_ls <- as.vector(crossprod(U, y_work) / singular_values)

  f_cs <- d^2 / (d^2 + mu^2)
  a_cs <- mu^2 / (d^2 + mu^2)

  theta_real <- f_cs * theta_ls
  theta_imag <- -(mu * d / (d^2 + mu^2)) * theta_ls
  theta_suppressed <- a_cs * theta_ls

  beta_ls_work <- as.vector(V %*% theta_ls)
  beta_real_work <- as.vector(V %*% theta_real)
  beta_imag_work <- as.vector(V %*% theta_imag)
  beta_suppressed_work <- as.vector(V %*% theta_suppressed)

  beta_ls <- beta_ls_work / x_scale
  beta_real <- beta_real_work / x_scale
  beta_imag <- beta_imag_work / x_scale
  beta_suppressed <- beta_suppressed_work / x_scale

  names(beta_ls) <- names(beta_real) <- names(beta_imag) <-
    names(beta_suppressed) <- nm

  intercept_ls <- if (intercept) {
    y_center - sum(x_center * beta_ls)
  } else 0

  intercept_real <- if (intercept) {
    y_center - sum(x_center * beta_real)
  } else 0

  # This preserves the centered-coordinate representation of the
  # imaginary and suppressed components on the original predictor scale.
  intercept_imag <- if (intercept) {
    -sum(x_center * beta_imag)
  } else 0

  intercept_suppressed <- if (intercept) {
    intercept_ls - intercept_real
  } else 0

  fitted_values <- as.vector(intercept_real + x %*% beta_real)
  residual_values <- y - fitted_values

  ls_fitted_work <- as.vector(x_work %*% beta_ls_work)
  ls_resid_work <- y_work - ls_fitted_work

  df_resid_ls <- n - r - as.integer(intercept)
  rss_ls <- sum(ls_resid_work^2)
  sigma2_hat <- if (df_resid_ls > 0) rss_ls / df_resid_ls else NA_real_

  kappa_x <- if (length(d) > 1L) max(d) / min(d) else 1

  identity_spectral <- max(abs(theta_ls - theta_real -
                                 theta_suppressed))
  identity_coefficient <- max(abs(beta_ls_work - beta_real_work -
                                    beta_suppressed_work))

  score_residual_work <- y_work - as.vector(x_work %*% beta_real_work)
  score_identity <- max(abs(
    as.vector(crossprod(x_work, score_residual_work)) +
      mu * beta_imag_work
  ))

  structure(
    list(
      call = match.call(),
      n = n,
      p = p,
      rank = r,
      mu = mu,
      intercept = intercept,
      standardize = standardize,
      tol = tol,
      x_center = x_center,
      x_scale = x_scale,
      y_center = y_center,
      coefficients = list(
        real = beta_real,
        imaginary = beta_imag,
        least_squares = beta_ls,
        suppressed = beta_suppressed
      ),
      intercepts = c(
        real = intercept_real,
        imaginary = intercept_imag,
        least_squares = intercept_ls,
        suppressed = intercept_suppressed
      ),
      spectral = list(
        U = U,
        V = V,
        singular_values = singular_values,
        d = d,
        theta_ls = theta_ls,
        theta_real = theta_real,
        theta_imag = theta_imag,
        theta_suppressed = theta_suppressed,
        filter = f_cs,
        suppression = a_cs
      ),
      beta_real_work = beta_real_work,
      beta_imag_work = beta_imag_work,
      beta_ls_work = beta_ls_work,
      beta_suppressed_work = beta_suppressed_work,
      x_work = x_work,
      y_work = y_work,
      fitted.values = fitted_values,
      residuals = residual_values,
      sigma2_hat = sigma2_hat,
      df_residual_ls = df_resid_ls,
      rss_ls = rss_ls,
      condition_number = kappa_x,
      identity_error = c(
        spectral = identity_spectral,
        coefficient = identity_coefficient,
        residual_score = score_identity
      )
    ),
    class = "csrr"
  )
}
