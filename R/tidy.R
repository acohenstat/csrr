#' Tidy CSRR Objects
#'
#' Returns compact data-frame representations of CSRR model objects,
#' suppression diagnostics, cross-validation results, and benchmark results.
#'
#' @param object A supported CSRR object.
#' @param ... Additional arguments passed to a method.
#'
#' @return A data frame.
#' @export
tidy_csrr <- function(object, ...) {
  UseMethod("tidy_csrr")
}


#' @rdname tidy_csrr
#' @param component Coefficient component for a fitted CSRR model.
#' @param include_intercept Include the intercept row when applicable.
#' @export
tidy_csrr.csrr <- function(
    object,
    component = c("real", "imaginary", "least_squares", "suppressed"),
    include_intercept = TRUE, ...) {

  component <- match.arg(component)

  est <- stats::coef(
    object,
    type = component,
    include_intercept = include_intercept
  )

  data.frame(
    term = names(est),
    estimate = as.numeric(est),
    component = component,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}


#' @rdname tidy_csrr
#' @export
tidy_csrr.csrr_suppression <- function(object, ...) {
  data.frame(
    mu = object$mu,
    n_directions = object$n_directions,
    D_W = object$D_W,
    LS_energy_W = object$LS_energy_W,
    Nhat_W = object$Nhat_W,
    omega_W = object$omega_W,
    pi_hat_W = object$pi_hat_W,
    psi_W = object$psi_W,
    sigma2 = object$sigma2,
    stringsAsFactors = FALSE
  )
}


#' @rdname tidy_csrr
#' @export
tidy_csrr.csrr_suppression_path <- function(object, ...) {
  object$data
}


#' @rdname tidy_csrr
#' @export
tidy_csrr.cv_csrr <- function(object, ...) {
  out <- object$cv
  out$selected_min <- seq_len(nrow(out)) == object$index_min
  out$selected_1se <- seq_len(nrow(out)) == object$index_1se
  out
}


#' @rdname tidy_csrr
#' @param table For benchmark objects, return either the selected-model
#'   cross-validation summary, held-out performance table, or bootstrap
#'   contrasts.
#' @export
tidy_csrr.csrr_benchmark <- function(
    object,
    table = c("test", "cv", "bootstrap"), ...) {

  table <- match.arg(table)

  if (table == "test") {
    if (is.null(object$test_summary)) {
      stop(
        "No held-out test summary is available in this benchmark object.",
        call. = FALSE
      )
    }
    return(object$test_summary)
  }

  if (table == "bootstrap") {
    if (is.null(object$bootstrap)) {
      stop(
        "No paired bootstrap contrasts are available in this benchmark object.",
        call. = FALSE
      )
    }
    return(object$bootstrap)
  }

  object$cv_summary
}


#' Tidy the Spectral Decomposition of a CSRR Fit
#'
#' @param object A fitted [csrr()] object.
#'
#' @return A data frame with one row per nonzero spectral direction.
#' @export
tidy_csrr_spectral <- function(object) {
  csrr_spectral(object)
}


#' Glance at a CSRR Fit
#'
#' Returns one-row model-level summaries suitable for manuscript tables or
#' downstream data manipulation.
#'
#' @param object A supported CSRR object.
#' @param ... Additional arguments.
#'
#' @return A one-row data frame.
#' @export
glance_csrr <- function(object, ...) {
  UseMethod("glance_csrr")
}


#' @rdname glance_csrr
#' @export
glance_csrr.csrr <- function(object, ...) {
  data.frame(
    n = object$n,
    p = object$p,
    rank = object$rank,
    mu = object$mu,
    effective_df = effective_df(object),
    condition_number = object$condition_number,
    sigma2_hat = object$sigma2_hat,
    df_residual_ls = object$df_residual_ls,
    identity_error_spectral =
      unname(object$identity_error[["spectral"]]),
    identity_error_coefficient =
      unname(object$identity_error[["coefficient"]]),
    identity_error_residual_score =
      unname(object$identity_error[["residual_score"]]),
    stringsAsFactors = FALSE
  )
}


#' @rdname glance_csrr
#' @export
glance_csrr.cv_csrr <- function(object, ...) {
  data.frame(
    k = object$k,
    repeats = object$repeats,
    seed = object$seed,
    mu_ratio_min = object$mu_ratio_min,
    mu_ratio_1se = object$mu_ratio_1se,
    mu_min = object$mu_min,
    mu_1se = object$mu_1se,
    cv_rmse_min =
      object$cv$mean_rmse[object$index_min],
    effective_df_min =
      effective_df(object$fit_min),
    effective_df_1se =
      effective_df(object$fit_1se),
    stringsAsFactors = FALSE
  )
}


#' @rdname glance_csrr
#' @export
glance_csrr.csrr_benchmark <- function(object, ...) {
  out <- data.frame(
    k = object$k,
    repeats = object$repeats,
    seed = object$seed,
    n_methods_cv = nrow(object$cv_summary),
    has_test = !is.null(object$test_summary),
    has_bootstrap = !is.null(object$bootstrap),
    stringsAsFactors = FALSE
  )

  if (!is.null(object$test_summary)) {
    i <- which(object$test_summary$method == "CSRR")
    if (length(i) == 1L) {
      out$csrr_test_RMSE <- object$test_summary$test_RMSE[i]
      out$csrr_test_R2 <- object$test_summary$test_R2[i]
    }
  }

  out
}
