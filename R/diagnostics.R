#' Suppression Diagnostics for a Weak Spectral Subspace
#'
#' Computes observed suppressed energy, the fraction of weak-space
#' least-squares energy suppressed, a noise-adjusted suppression diagnostic,
#' and the combined suppression score.
#'
#' @param object A fitted object from [csrr()].
#' @param fraction Fraction of nonzero spectral directions assigned to the
#'   weak subspace when `indices` is NULL. Default 0.25.
#' @param indices Optional integer indices of spectral directions to use.
#' @param sigma2 Optional error-variance estimate. By default, the
#'   minimum-norm least-squares residual estimate stored in `object` is used.
#'
#' @return An object of class "csrr_suppression".
#' @export
suppression_diagnostics <- function(object, fraction = 0.25,
                                    indices = NULL, sigma2 = NULL) {
  if (!inherits(object, "csrr")) {
    stop("'object' must inherit from class 'csrr'.", call. = FALSE)
  }

  s <- object$spectral
  r <- object$rank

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

  theta_ls <- s$theta_ls[indices]
  delta <- s$theta_suppressed[indices]
  a <- s$suppression[indices]
  d <- s$d[indices]

  D_W <- sum(delta^2)
  LS_energy_W <- sum(theta_ls^2)
  omega_W <- if (LS_energy_W > 0) D_W / LS_energy_W else NA_real_

  if (is.null(sigma2)) {
    sigma2 <- object$sigma2_hat
  }

  if (!is.finite(sigma2)) {
    Nhat_W <- pi_hat_W <- psi_W <- NA_real_
    variance_note <- paste0(
      "Noise-adjusted diagnostics unavailable because sigma^2 could not ",
      "be estimated from residual degrees of freedom. Supply 'sigma2' ",
      "explicitly."
    )
  } else {
    if (sigma2 < 0) {
      stop("'sigma2' must be nonnegative.", call. = FALSE)
    }

    Nhat_W <- sum(a^2 * sigma2 / d)

    pi_hat_W <- if (D_W > 0) {
      max(D_W - Nhat_W, 0) / D_W
    } else {
      0
    }

    psi_W <- if (is.finite(omega_W)) {
      omega_W * pi_hat_W
    } else {
      NA_real_
    }

    variance_note <- NULL
  }

  out <- list(
    mu = object$mu,
    indices = indices,
    n_directions = length(indices),
    D_W = D_W,
    LS_energy_W = LS_energy_W,
    Nhat_W = Nhat_W,
    omega_W = omega_W,
    pi_hat_W = pi_hat_W,
    psi_W = psi_W,
    sigma2 = sigma2,
    note = variance_note
  )

  class(out) <- "csrr_suppression"
  out
}

#' @export
print.csrr_suppression <- function(x, ...) {
  cat("CSRR Suppression Diagnostics\n")
  cat("  weak directions:", x$n_directions, "\n")
  cat("  D_W:", format(x$D_W, digits = 7), "\n")
  cat("  LS energy W:", format(x$LS_energy_W, digits = 7), "\n")
  cat("  Nhat_W:", format(x$Nhat_W, digits = 7), "\n")
  cat("  omega_W:", format(x$omega_W, digits = 7), "\n")
  cat("  pi_hat_W:", format(x$pi_hat_W, digits = 7), "\n")
  cat("  psi_W:", format(x$psi_W, digits = 7), "\n")
  if (!is.null(x$note)) cat("  note:", x$note, "\n")
  invisible(x)
}
