#' @export
coef.csrr <- function(object,
                      type = c("real", "imaginary",
                               "least_squares", "suppressed"),
                      include_intercept = TRUE, ...) {
  type <- match.arg(type)
  b <- object$coefficients[[type]]

  if (!include_intercept) {
    return(b)
  }

  c("(Intercept)" = unname(object$intercepts[[type]]), b)
}

#' @export
fitted.csrr <- function(object, ...) {
  object$fitted.values
}

#' @export
residuals.csrr <- function(object, ...) {
  object$residuals
}

#' @export
predict.csrr <- function(object, newdata = NULL,
                         na.action = stats::na.pass, ...) {
  if (is.null(newdata)) {
    return(object$fitted.values)
  }

  x_new <- .csrr_predict_matrix(
    object,
    newdata = newdata,
    na.action = na.action
  )

  if (ncol(x_new) != object$p) {
    stop(
      "'newdata' must reproduce the same predictor design used to fit the model.",
      call. = FALSE
    )
  }

  as.vector(
    object$intercepts[["real"]] +
      x_new %*% object$coefficients$real
  )
}

#' Effective Degrees of Freedom for CSRR
#'
#' Computes the spectral effective degrees of freedom of a fitted CSRR model
#' as the sum of the real-component filter factors, plus one when an
#' unpenalized intercept is included.
#'
#' @param object A fitted object returned by [csrr()].
#' @param ... Reserved for future methods; currently unused.
#'
#' @return A single numeric effective-degrees-of-freedom value.
#' @export
effective_df <- function(object, ...) {
  if (!inherits(object, "csrr")) {
    stop("'object' must inherit from class 'csrr'.", call. = FALSE)
  }
  sum(object$spectral$filter) + as.integer(object$intercept)
}

#' @export
print.csrr <- function(x, ...) {
  cat("Complex-Shift Regularized Regression\n")
  cat("  n =", x$n, " p =", x$p, " rank =", x$rank, "\n")
  cat("  mu =", format(x$mu, digits = 6), "\n")
  cat("  effective df =", format(effective_df(x), digits = 6), "\n")
  cat("  condition number =",
      format(x$condition_number, scientific = TRUE, digits = 5), "\n")
  invisible(x)
}

#' @export
summary.csrr <- function(object, ...) {
  out <- list(
    call = object$call,
    n = object$n,
    p = object$p,
    rank = object$rank,
    mu = object$mu,
    effective_df = effective_df(object),
    condition_number = object$condition_number,
    sigma2_hat = object$sigma2_hat,
    df_residual_ls = object$df_residual_ls,
    identity_error = object$identity_error,
    coefficients = stats::coef(object, type = "real")
  )
  class(out) <- "summary.csrr"
  out
}

#' @export
print.summary.csrr <- function(x, ...) {
  cat("Complex-Shift Regularized Regression\n\n")
  cat("Call:\n")
  print(x$call)
  cat("\n")
  cat("n:", x$n, " p:", x$p, " rank:", x$rank, "\n")
  cat("mu:", format(x$mu, digits = 6), "\n")
  cat("effective df:", format(x$effective_df, digits = 6), "\n")
  cat("condition number:",
      format(x$condition_number, scientific = TRUE, digits = 5), "\n")
  cat("OLS residual df:", x$df_residual_ls, "\n")
  cat("OLS sigma^2 estimate:", format(x$sigma2_hat, digits = 6), "\n")
  cat("\nIdentity errors:\n")
  print(x$identity_error)
  cat("\nReal coefficients:\n")
  print(x$coefficients)
  invisible(x)
}
