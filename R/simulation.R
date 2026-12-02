#' Construct a Synthetic Design with a Prespecified Spectrum
#'
#' Generates a design matrix with user-specified positive eigenvalues of
#' X'X. The construction uses random orthonormal left and right singular
#' vectors, so the nonzero eigenvalues are exactly `d` up to numerical error.
#'
#' @param n Number of observations.
#' @param d Positive eigenvalues of X'X.
#' @param seed Optional random seed.
#' @param center Logical; center columns of the generated design.
#'
#' @return A list containing `X`, `U`, `V`, singular values, and realized
#' eigenvalues.
#' @export
simulate_csrr_design <- function(n, d, seed = NULL, center = FALSE) {
  n <- as.integer(n)
  d <- as.numeric(d)

  if (n < 2L) {
    stop("'n' must be at least 2.", call. = FALSE)
  }
  if (!length(d) || any(!is.finite(d)) || any(d <= 0)) {
    stop("'d' must contain finite positive eigenvalues.", call. = FALSE)
  }

  r <- length(d)
  if (r > n) {
    stop("The number of positive eigenvalues cannot exceed 'n'.",
         call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)

  # Random orthonormal U.
  q_u <- qr.Q(qr(matrix(stats::rnorm(n * r), nrow = n, ncol = r)))

  # Random orthonormal V in R^r for a square coefficient-space basis.
  q_v <- qr.Q(qr(matrix(stats::rnorm(r * r), nrow = r, ncol = r)))

  singular_values <- sqrt(d)
  X <- q_u %*% diag(singular_values, nrow = r) %*% t(q_v)

  if (isTRUE(center)) {
    X <- scale(X, center = TRUE, scale = FALSE)

    sv <- svd(X, nu = min(n, r), nv = r)
    tol <- sqrt(.Machine$double.eps) * max(sv$d)
    keep <- sv$d > tol

    U <- sv$u[, keep, drop = FALSE]
    V <- sv$v[, keep, drop = FALSE]
    singular_values <- sv$d[keep]
    d_realized <- singular_values^2
  } else {
    U <- q_u
    V <- q_v
    d_realized <- d
  }

  list(
    X = unname(X),
    U = unname(U),
    V = unname(V),
    singular_values = unname(singular_values),
    d = unname(d_realized)
  )
}


#' Define Weak Spectral Directions
#'
#' Selects a weak spectral subspace from positive eigenvalues.
#'
#' @param d Positive eigenvalues.
#' @param fraction Fraction of directions assigned to the weak set.
#' @param n_weak Optional exact number of weak directions. If supplied,
#'   overrides `fraction`.
#'
#' @return Integer indices of weak spectral directions.
#' @export
weak_spectral_set <- function(d, fraction = 0.25, n_weak = NULL) {
  d <- as.numeric(d)

  if (!length(d) || any(!is.finite(d)) || any(d <= 0)) {
    stop("'d' must contain finite positive values.", call. = FALSE)
  }

  r <- length(d)

  if (!is.null(n_weak)) {
    n_weak <- as.integer(n_weak)
    if (n_weak < 1L || n_weak > r) {
      stop("'n_weak' must be between 1 and length(d).", call. = FALSE)
    }
    k <- n_weak
  } else {
    if (!is.finite(fraction) || length(fraction) != 1L ||
        fraction <= 0 || fraction > 1) {
      stop("'fraction' must lie in (0, 1].", call. = FALSE)
    }
    k <- max(1L, ceiling(fraction * r))
  }

  order(d)[seq_len(k)]
}


#' Allocate Signal Between Strong and Weak Spectral Subspaces
#'
#' Constructs a spectral coefficient vector whose squared Euclidean norm is
#' partitioned between the weak and strong spectral subspaces.
#'
#' This helper is an explicit package simulation convention. It is not
#' asserted to reproduce any historical manuscript simulation unless the same
#' definition is stated in that manuscript.
#'
#' @param d Positive eigenvalues.
#' @param W Integer indices defining the weak spectral subspace.
#' @param eta Fraction of total squared spectral coefficient norm assigned to
#'   the weak subspace. Must lie between 0 and 1, inclusive.
#' @param signal_norm Total Euclidean norm of the spectral coefficient vector.
#' @param weak_direction Optional unit vector within the weak subspace.
#' @param strong_direction Optional unit vector within the complementary
#'   strong subspace.
#'
#' @return A spectral coefficient vector `theta`.
#' @export
allocate_csrr_signal <- function(
    d, W, eta,
    signal_norm = 1,
    weak_direction = NULL,
    strong_direction = NULL) {

  d <- as.numeric(d)
  r <- length(d)
  W <- sort(unique(as.integer(W)))
  eta <- as.numeric(eta)

  if (!length(d) || any(!is.finite(d)) || any(d <= 0)) {
    stop("'d' must contain finite positive eigenvalues.", call. = FALSE)
  }
  if (!length(W) || anyNA(W) || any(W < 1L | W > r)) {
    stop("'W' must identify valid spectral directions.", call. = FALSE)
  }
  if (length(eta) != 1L || !is.finite(eta) || eta < 0 || eta > 1) {
    stop("'eta' must lie in [0, 1].", call. = FALSE)
  }
  if (length(signal_norm) != 1L || !is.finite(signal_norm) ||
      signal_norm < 0) {
    stop("'signal_norm' must be finite and nonnegative.", call. = FALSE)
  }

  S <- setdiff(seq_len(r), W)

  normalize <- function(z, expected_length, name) {
    if (is.null(z)) {
      z <- rep(1, expected_length)
    } else {
      z <- as.numeric(z)
      if (length(z) != expected_length ||
          any(!is.finite(z))) {
        stop(
          "'", name, "' must have length ", expected_length,
          " and contain finite values.",
          call. = FALSE
        )
      }
    }

    nz <- sqrt(sum(z^2))
    if (nz == 0) {
      stop("'", name, "' must have positive norm.", call. = FALSE)
    }

    z / nz
  }

  theta <- numeric(r)

  if (length(W)) {
    wdir <- normalize(weak_direction, length(W), "weak_direction")
    theta[W] <- signal_norm * sqrt(eta) * wdir
  }

  if (length(S)) {
    sdir <- normalize(strong_direction, length(S), "strong_direction")
    theta[S] <- signal_norm * sqrt(1 - eta) * sdir
  } else if (eta < 1) {
    stop("No strong subspace exists, so eta must equal 1.",
         call. = FALSE)
  }

  theta
}


#' Population Suppression Quantities Under Known Truth
#'
#' Computes the expected suppressed-signal energy, expected suppressed-noise
#' energy, and population signal share for a fixed CSRR regularization
#' parameter.
#'
#' @param theta True spectral coefficients.
#' @param d Positive eigenvalues of X'X.
#' @param mu Positive CSRR regularization parameter.
#' @param sigma2 Error variance.
#' @param W Weak spectral indices.
#'
#' @return A one-row data frame containing `S_W`, `N_W`, and `pi_star_W`.
#' @export
csrr_truth_diagnostics <- function(theta, d, mu, sigma2, W) {
  theta <- as.numeric(theta)
  d <- as.numeric(d)
  W <- sort(unique(as.integer(W)))

  if (length(theta) != length(d)) {
    stop("'theta' and 'd' must have equal length.", call. = FALSE)
  }
  if (any(!is.finite(theta)) || any(!is.finite(d)) || any(d <= 0)) {
    stop("'theta' and 'd' must be finite and all 'd' values positive.",
         call. = FALSE)
  }
  if (length(mu) != 1L || !is.finite(mu) || mu <= 0) {
    stop("'mu' must be finite and positive.", call. = FALSE)
  }
  if (length(sigma2) != 1L || !is.finite(sigma2) || sigma2 < 0) {
    stop("'sigma2' must be finite and nonnegative.", call. = FALSE)
  }
  if (!length(W) || anyNA(W) || any(W < 1L | W > length(d))) {
    stop("'W' contains invalid indices.", call. = FALSE)
  }

  a <- mu^2 / (d^2 + mu^2)

  S_W <- sum(a[W]^2 * theta[W]^2)
  N_W <- sum(a[W]^2 * sigma2 / d[W])

  pi_star_W <- if ((S_W + N_W) > 0) {
    S_W / (S_W + N_W)
  } else {
    0
  }

  data.frame(
    mu = mu,
    sigma2 = sigma2,
    n_weak = length(W),
    S_W = S_W,
    N_W = N_W,
    pi_star_W = pi_star_W,
    stringsAsFactors = FALSE
  )
}


#' Simulate Data Under a Known CSRR Spectral Model
#'
#' Simulates a Gaussian linear model with a user-specified design spectrum and
#' spectral regression coefficients.
#'
#' @param n Number of observations.
#' @param d Positive eigenvalues of X'X.
#' @param theta True spectral coefficients.
#' @param sigma Error standard deviation.
#' @param seed Optional random seed.
#' @param intercept Numeric intercept.
#'
#' @return A list containing the simulated `X`, `y`, true coefficient vector
#' `beta`, spectral truth `theta`, and design decomposition.
#' @export
simulate_csrr_data <- function(
    n, d, theta,
    sigma = 1,
    seed = NULL,
    intercept = 0) {

  d <- as.numeric(d)
  theta <- as.numeric(theta)

  if (length(theta) != length(d)) {
    stop("'theta' and 'd' must have equal length.", call. = FALSE)
  }
  if (length(sigma) != 1L || !is.finite(sigma) || sigma < 0) {
    stop("'sigma' must be finite and nonnegative.", call. = FALSE)
  }
  if (length(intercept) != 1L || !is.finite(intercept)) {
    stop("'intercept' must be one finite number.", call. = FALSE)
  }

  design <- simulate_csrr_design(
    n = n,
    d = d,
    seed = seed,
    center = FALSE
  )

  beta <- as.vector(design$V %*% theta)

  if (!is.null(seed)) {
    set.seed(seed + 1L)
  }

  eps <- stats::rnorm(n, mean = 0, sd = sigma)
  y <- as.vector(intercept + design$X %*% beta + eps)

  list(
    X = design$X,
    y = y,
    beta = beta,
    theta = theta,
    d = design$d,
    U = design$U,
    V = design$V,
    sigma = sigma,
    sigma2 = sigma^2,
    intercept = intercept,
    epsilon = eps
  )
}


#' Evaluate CSRR Suppression Diagnostics Under Known Truth
#'
#' Fits CSRR to a simulated data set and returns observed suppression
#' diagnostics together with their known population targets.
#'
#' @param sim Object returned by [simulate_csrr_data()].
#' @param mu Positive CSRR regularization parameter.
#' @param W Weak spectral indices.
#' @param sigma2_hat Optional variance estimate supplied to the observed
#' diagnostic. By default the true simulation variance is used so estimator
#' behavior can be isolated from variance-estimation error.
#'
#' @return A one-row data frame containing observed and population quantities.
#' @export
evaluate_csrr_simulation <- function(
    sim, mu, W,
    sigma2_hat = NULL) {

  if (is.null(sim$X) || is.null(sim$y) ||
      is.null(sim$theta) || is.null(sim$d) ||
      is.null(sim$sigma2)) {
    stop("'sim' must be an object returned by simulate_csrr_data().",
         call. = FALSE)
  }

  fit <- csrr(
    sim$X,
    sim$y,
    mu = mu,
    intercept = FALSE
  )

  if (is.null(sigma2_hat)) {
    sigma2_hat <- sim$sigma2
  }

  obs <- suppression_diagnostics(
    fit,
    indices = W,
    sigma2 = sigma2_hat
  )

  truth <- csrr_truth_diagnostics(
    theta = sim$theta,
    d = sim$d,
    mu = mu,
    sigma2 = sim$sigma2,
    W = W
  )

  data.frame(
    mu = mu,
    D_W = obs$D_W,
    LS_energy_W = obs$LS_energy_W,
    Nhat_W = obs$Nhat_W,
    omega_W = obs$omega_W,
    pi_hat_W = obs$pi_hat_W,
    psi_W = obs$psi_W,
    S_W = truth$S_W,
    N_W = truth$N_W,
    pi_star_W = truth$pi_star_W,
    pi_error = obs$pi_hat_W - truth$pi_star_W,
    identity_error_spectral =
      unname(fit$identity_error[["spectral"]]),
    identity_error_coefficient =
      unname(fit$identity_error[["coefficient"]]),
    identity_error_residual_score =
      unname(fit$identity_error[["residual_score"]]),
    stringsAsFactors = FALSE
  )
}


#' Run a Known-Truth CSRR Simulation Study
#'
#' Repeats a user-defined spectral signal-allocation experiment over values of
#' `eta`. The function deliberately requires an explicit `theta_fun` so the
#' mathematical definition of eta is never hidden inside the package.
#'
#' @param eta Numeric vector of simulation conditions.
#' @param n Number of observations.
#' @param d Positive eigenvalues of X'X.
#' @param W Weak spectral indices.
#' @param mu Positive CSRR regularization parameter.
#' @param sigma Error standard deviation.
#' @param theta_fun Function with arguments `(eta, d, W)` returning a true
#' spectral coefficient vector.
#' @param reps Number of Monte Carlo replications per eta.
#' @param seed Base random seed.
#'
#' @return An object of class `"csrr_simulation"` containing replicate-level
#' and summarized results.
#' @export
run_csrr_simulation <- function(
    eta, n, d, W, mu, sigma,
    theta_fun,
    reps = 100L,
    seed = 20261014) {

  eta <- as.numeric(eta)
  reps <- as.integer(reps)

  if (!length(eta) || any(!is.finite(eta))) {
    stop("'eta' must contain finite values.", call. = FALSE)
  }
  if (!is.function(theta_fun)) {
    stop("'theta_fun' must be a function of (eta, d, W).",
         call. = FALSE)
  }
  if (reps < 1L) {
    stop("'reps' must be at least 1.", call. = FALSE)
  }

  rows <- vector("list", length(eta) * reps)
  counter <- 1L

  for (i in seq_along(eta)) {
    theta_i <- theta_fun(eta[i], d, W)

    if (length(theta_i) != length(d)) {
      stop(
        "'theta_fun' must return a vector with length equal to length(d).",
        call. = FALSE
      )
    }

    for (b in seq_len(reps)) {
      sim_seed <- seed + (i - 1L) * reps + b

      sim <- simulate_csrr_data(
        n = n,
        d = d,
        theta = theta_i,
        sigma = sigma,
        seed = sim_seed
      )

      res <- evaluate_csrr_simulation(
        sim = sim,
        mu = mu,
        W = W,
        sigma2_hat = sigma^2
      )

      res$eta <- eta[i]
      res$replicate <- b
      rows[[counter]] <- res
      counter <- counter + 1L
    }
  }

  replicates <- do.call(rbind, rows)
  rownames(replicates) <- NULL

  summary_rows <- lapply(
    split(replicates, replicates$eta),
    function(z) {
      data.frame(
        eta = z$eta[1],
        n = nrow(z),
        mean_pi_hat = mean(z$pi_hat_W),
        mean_pi_star = mean(z$pi_star_W),
        bias_pi = mean(z$pi_error),
        mae_pi = mean(abs(z$pi_error)),
        rmse_pi = sqrt(mean(z$pi_error^2)),
        mean_omega = mean(z$omega_W),
        mean_psi = mean(z$psi_W),
        max_identity_error =
          max(z$identity_error_spectral,
              z$identity_error_coefficient,
              z$identity_error_residual_score),
        stringsAsFactors = FALSE
      )
    }
  )

  summary <- do.call(rbind, summary_rows)
  rownames(summary) <- NULL

  out <- list(
    replicates = replicates,
    summary = summary,
    eta = eta,
    n = n,
    d = d,
    W = W,
    mu = mu,
    sigma = sigma,
    reps = reps,
    seed = seed,
    theta_fun = theta_fun
  )

  class(out) <- "csrr_simulation"
  out
}


#' @export
print.csrr_simulation <- function(x, ...) {
  cat("Known-Truth CSRR Simulation\n")
  cat("  eta conditions:", length(x$eta), "\n")
  cat("  replications per eta:", x$reps, "\n")
  cat("  total replications:", nrow(x$replicates), "\n")
  cat("  weak directions:", length(x$W), "\n")
  cat("  mu:", format(x$mu, digits = 6), "\n")
  cat("  sigma:", format(x$sigma, digits = 6), "\n\n")
  print(x$summary, row.names = FALSE)
  invisible(x)
}


#' @export
summary.csrr_simulation <- function(object, ...) {
  out <- list(
    design = data.frame(
      n = object$n,
      rank = length(object$d),
      n_weak = length(object$W),
      mu = object$mu,
      sigma = object$sigma,
      reps = object$reps,
      seed = object$seed
    ),
    performance = object$summary,
    overall = data.frame(
      correlation_pi =
        stats::cor(
          object$replicates$pi_hat_W,
          object$replicates$pi_star_W
        ),
      bias_pi = mean(object$replicates$pi_error),
      mae_pi = mean(abs(object$replicates$pi_error)),
      rmse_pi =
        sqrt(mean(object$replicates$pi_error^2)),
      max_identity_error =
        max(
          object$replicates$identity_error_spectral,
          object$replicates$identity_error_coefficient,
          object$replicates$identity_error_residual_score
        )
    )
  )

  class(out) <- "summary.csrr_simulation"
  out
}


#' @export
print.summary.csrr_simulation <- function(x, ...) {
  cat("CSRR Simulation Summary\n\n")
  cat("Design:\n")
  print(x$design, row.names = FALSE)
  cat("\nPerformance by eta:\n")
  print(x$performance, row.names = FALSE)
  cat("\nOverall:\n")
  print(x$overall, row.names = FALSE)
  invisible(x)
}


#' @export
tidy_csrr.csrr_simulation <- function(
    object,
    level = c("summary", "replicates"), ...) {

  level <- match.arg(level)

  if (level == "replicates") {
    return(object$replicates)
  }

  object$summary
}
