#' Suppression Diagnostics Along a CSRR Path
#'
#' @param object A fitted object from [csrr_path()].
#' @param fraction Fraction of spectral directions defining the weak subspace
#'   when `indices` is not supplied.
#' @param indices Optional integer indices of spectral directions.
#' @param sigma2 Optional error-variance estimate. Defaults to the
#'   minimum-norm least-squares residual estimate from the full fit.
#'
#' @return An object of class `"csrr_suppression_path"` containing a data
#'   frame in `$data`.
#' @export
suppression_path <- function(object, fraction = 0.25,
                             indices = NULL, sigma2 = NULL) {
  if (!inherits(object, "csrr_path")) {
    stop("'object' must inherit from class 'csrr_path'.",
         call. = FALSE)
  }

  r <- object$rank
  s <- object$spectral

  if (is.null(indices)) {
    if (!is.finite(fraction) || length(fraction) != 1L ||
        fraction <= 0 || fraction > 1) {
      stop("'fraction' must lie in (0, 1].", call. = FALSE)
    }
    k <- max(1L, ceiling(fraction * r))
    indices <- order(s$d)[seq_len(k)]
  } else {
    indices <- unique(as.integer(indices))
    if (!length(indices) || anyNA(indices) ||
        any(indices < 1L | indices > r)) {
      stop("'indices' must identify valid nonzero spectral directions.",
           call. = FALSE)
    }
  }

  theta_ls_W <- s$theta_ls[indices]
  ls_energy <- sum(theta_ls_W^2)

  delta_W <- s$theta_suppressed[indices, , drop = FALSE]
  a_W <- s$suppression[indices, , drop = FALSE]
  d_W <- s$d[indices]

  D_W <- colSums(delta_W^2)
  omega_W <- if (ls_energy > 0) D_W / ls_energy else rep(NA_real_, length(D_W))

  if (is.null(sigma2)) sigma2 <- object$sigma2_hat

  if (is.finite(sigma2)) {
    Nhat_W <- colSums(
      a_W^2 * (sigma2 / d_W)
    )
    pi_hat_W <- ifelse(
      D_W > 0,
      pmax(D_W - Nhat_W, 0) / D_W,
      0
    )
    psi_W <- omega_W * pi_hat_W
    note <- NULL
  } else {
    Nhat_W <- pi_hat_W <- psi_W <- rep(NA_real_, length(D_W))
    note <- paste0(
      "Noise-adjusted diagnostics unavailable because sigma^2 could not ",
      "be estimated. Supply 'sigma2' explicitly."
    )
  }

  dat <- data.frame(
    index = seq_along(object$mu),
    mu = object$mu,
    mu_ratio = object$mu_ratio,
    effective_df = object$effective_df,
    D_W = D_W,
    LS_energy_W = rep(ls_energy, length(D_W)),
    Nhat_W = Nhat_W,
    omega_W = omega_W,
    pi_hat_W = pi_hat_W,
    psi_W = psi_W
  )

  structure(
    list(
      data = dat,
      indices = indices,
      fraction = if (is.null(indices)) fraction else NA_real_,
      sigma2 = sigma2,
      note = note
    ),
    class = "csrr_suppression_path"
  )
}

#' @export
print.csrr_suppression_path <- function(x, ...) {
  cat("CSRR Suppression Path\n")
  cat("  path points:", nrow(x$data), "\n")
  cat("  weak directions:", length(x$indices), "\n")
  if (!is.null(x$note)) cat("  note:", x$note, "\n")
  invisible(x)
}

#' Plot Suppression Diagnostics Along the CSRR Path
#'
#' @param x A `"csrr_suppression_path"` object.
#' @param metric One of `"omega"`, `"pi"`, `"psi"`, or `"all"`.
#' @param x_axis Either `"mu_ratio"` or `"mu"`.
#' @param log_x Plot the horizontal axis on a log scale.
#' @param ... Additional graphical arguments.
#' @export
plot.csrr_suppression_path <- function(
    x,
    metric = c("all", "omega", "pi", "psi"),
    x_axis = c("mu_ratio", "mu"),
    log_x = TRUE, ...) {

  metric <- match.arg(metric)
  x_axis <- match.arg(x_axis)

  dat <- x$data
  xx <- dat[[x_axis]]
  xlab <- if (x_axis == "mu_ratio") expression(mu / median(d)) else expression(mu)

  if (metric != "all") {
    yy <- switch(
      metric,
      omega = dat$omega_W,
      pi = dat$pi_hat_W,
      psi = dat$psi_W
    )

    graphics::plot(
      xx, yy,
      type = "l",
      ylim = c(0, 1),
      log = if (log_x) "x" else "",
      xlab = xlab,
      ylab = switch(
        metric,
        omega = expression(omega[W]),
        pi = expression(hat(pi)[W]),
        psi = expression(psi[W])
      ),
      ...
    )

    return(invisible(x))
  }

  yy <- cbind(dat$omega_W, dat$pi_hat_W, dat$psi_W)

  graphics::matplot(
    xx, yy,
    type = "l",
    lty = 1:3,
    ylim = c(0, 1),
    log = if (log_x) "x" else "",
    xlab = xlab,
    ylab = "Suppression diagnostic",
    ...
  )

  graphics::legend(
    "topleft",
    legend = c("omega_W", "pi_hat_W", "psi_W"),
    lty = 1:3,
    bty = "n"
  )

  invisible(x)
}
