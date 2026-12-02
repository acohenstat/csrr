#' Plot a Fitted CSRR Model
#'
#' Provides dependency-light diagnostic plots for the fitted spectral
#' decomposition.
#'
#' @param x A fitted [csrr()] object.
#' @param type One of `"spectrum"`, `"decomposition"`, or `"coefficients"`.
#' @param top_n Number of coefficient terms shown for `type = "coefficients"`.
#' @param log_spectrum Plot eigenvalues on a log scale.
#' @param ... Additional graphical arguments.
#'
#' @return The input object, invisibly.
#' @export
plot.csrr <- function(
    x,
    type = c("spectrum", "decomposition", "coefficients"),
    top_n = 20L,
    log_spectrum = TRUE, ...) {

  type <- match.arg(type)

  if (type == "spectrum") {
    d <- x$spectral$d
    ord <- order(d, decreasing = TRUE)

    graphics::plot(
      seq_along(d),
      d[ord],
      type = "b",
      log = if (log_spectrum) "y" else "",
      xlab = "Spectral direction (strong to weak)",
      ylab = expression(d[j]),
      ...
    )

    return(invisible(x))
  }

  if (type == "decomposition") {
    sp <- csrr_spectral(x)
    ord <- order(sp$d, decreasing = TRUE)

    yy <- cbind(
      Least_squares = sp$theta_ls[ord],
      Retained = sp$theta_real[ord],
      Suppressed = sp$theta_suppressed[ord]
    )

    graphics::matplot(
      seq_len(nrow(yy)),
      yy,
      type = "l",
      lty = 1:3,
      xlab = "Spectral direction (strong to weak)",
      ylab = expression(theta),
      ...
    )

    graphics::legend(
      "topright",
      legend = c("Least squares", "Retained", "Suppressed"),
      lty = 1:3,
      bty = "n"
    )

    return(invisible(x))
  }

  top_n <- as.integer(top_n)
  if (!is.finite(top_n) || top_n < 1L) {
    stop("'top_n' must be a positive integer.", call. = FALSE)
  }

  retained <- stats::coef(
    x,
    type = "real",
    include_intercept = FALSE
  )
  suppressed <- stats::coef(
    x,
    type = "suppressed",
    include_intercept = FALSE
  )

  score <- abs(retained) + abs(suppressed)
  keep <- order(score, decreasing = TRUE)[
    seq_len(min(top_n, length(score)))
  ]

  mat <- cbind(
    Retained = retained[keep],
    Suppressed = suppressed[keep]
  )

  graphics::barplot(
    t(mat),
    beside = TRUE,
    names.arg = names(retained)[keep],
    las = 2,
    ylab = "Coefficient",
    ...
  )

  graphics::legend(
    "topright",
    legend = c("Retained", "Suppressed"),
    pch = 15:16,
    bty = "n"
  )

  invisible(x)
}


#' Plot CSRR Suppression Diagnostics
#'
#' @param x An object returned by [suppression_diagnostics()].
#' @param ... Additional arguments passed to [graphics::barplot()].
#'
#' @return The input object, invisibly.
#' @export
plot.csrr_suppression <- function(x, ...) {
  values <- c(
    omega_W = x$omega_W,
    pi_hat_W = x$pi_hat_W,
    psi_W = x$psi_W
  )

  if (all(!is.finite(values))) {
    stop("No finite suppression diagnostics are available to plot.",
         call. = FALSE)
  }

  graphics::barplot(
    values,
    ylim = c(0, 1),
    ylab = "Diagnostic value",
    ...
  )

  invisible(x)
}
