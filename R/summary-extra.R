#' @export
summary.csrr_suppression <- function(object, ...) {
  out <- list(
    mu = object$mu,
    n_directions = object$n_directions,
    diagnostics = tidy_csrr(object),
    interpretation = c(
      omega_W = "fraction of weak-space LS energy suppressed",
      pi_hat_W = "noise-adjusted composition of suppressed energy",
      psi_W = "noise-adjusted suppressed energy relative to weak-space LS energy"
    ),
    note = object$note
  )
  class(out) <- "summary.csrr_suppression"
  out
}


#' @export
print.summary.csrr_suppression <- function(x, ...) {
  cat("CSRR Suppression Diagnostics\n\n")
  cat("mu:", format(x$mu, digits = 7), "\n")
  cat("weak directions:", x$n_directions, "\n\n")

  d <- x$diagnostics

  cat("Observed suppressed energy (D_W):",
      format(d$D_W, digits = 7), "\n")
  cat("Weak-space LS energy:",
      format(d$LS_energy_W, digits = 7), "\n")
  cat("Estimated suppressed-noise energy:",
      format(d$Nhat_W, digits = 7), "\n\n")

  cat("omega_W :", format(d$omega_W, digits = 7),
      " - amount suppressed\n")
  cat("pi_hat_W:", format(d$pi_hat_W, digits = 7),
      " - noise-adjusted composition\n")
  cat("psi_W   :", format(d$psi_W, digits = 7),
      " - combined suppression score\n")

  if (!is.null(x$note)) {
    cat("\nNote:", x$note, "\n")
  }

  invisible(x)
}


#' @export
summary.cv_csrr <- function(object, ...) {
  out <- list(
    call = object$call,
    selection = data.frame(
      rule = c("minimum", "one-SE"),
      mu_ratio = c(object$mu_ratio_min, object$mu_ratio_1se),
      mu = c(object$mu_min, object$mu_1se),
      effective_df = c(
        effective_df(object$fit_min),
        effective_df(object$fit_1se)
      ),
      cv_rmse = c(
        object$cv$mean_rmse[object$index_min],
        object$cv$mean_rmse[object$index_1se]
      ),
      stringsAsFactors = FALSE
    ),
    k = object$k,
    repeats = object$repeats,
    seed = object$seed
  )

  class(out) <- "summary.cv_csrr"
  out
}


#' @export
print.summary.cv_csrr <- function(x, ...) {
  cat("Repeated K-Fold Cross-Validation for CSRR\n\n")
  cat(x$repeats, " repeats of ", x$k, "-fold CV\n", sep = "")
  cat("Seed:", x$seed, "\n\n")
  print(x$selection, row.names = FALSE)
  invisible(x)
}


#' @export
summary.csrr_benchmark <- function(object, ...) {
  out <- list(
    call = object$call,
    cv = object$cv_summary,
    test = object$test_summary,
    bootstrap = object$bootstrap,
    k = object$k,
    repeats = object$repeats,
    seed = object$seed
  )
  class(out) <- "summary.csrr_benchmark"
  out
}


#' @export
print.summary.csrr_benchmark <- function(x, ...) {
  cat("CSRR Benchmark Summary\n\n")
  cat(x$repeats, " repeats of ", x$k, "-fold shared CV\n", sep = "")
  cat("Seed:", x$seed, "\n\n")

  cat("Selected models:\n")
  print(x$cv, row.names = FALSE)

  if (!is.null(x$test)) {
    cat("\nHeld-out performance:\n")
    print(x$test, row.names = FALSE)
  }

  if (!is.null(x$bootstrap)) {
    cat("\nPaired RMSE bootstrap contrasts:\n")
    print(x$bootstrap, row.names = FALSE)
  }

  invisible(x)
}
