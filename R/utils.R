.csrr_numeric_matrix <- function(x) {
  if (is.data.frame(x)) {
    ok <- vapply(x, is.numeric, logical(1))
    if (!all(ok)) {
      stop("All columns of 'x' must be numeric in version 0.0.1.",
           call. = FALSE)
    }
    x <- as.matrix(x)
  } else {
    x <- as.matrix(x)
  }

  storage.mode(x) <- "double"

  if (length(dim(x)) != 2L || nrow(x) < 2L || ncol(x) < 1L) {
    stop("'x' must be a numeric matrix with at least two rows.",
         call. = FALSE)
  }
  x
}


.csrr_mu_ratio_grid <- function(n_mu = 100L,
                                min_ratio = 1e-4,
                                max_ratio = 1e4) {
  n_mu <- as.integer(n_mu)
  if (!is.finite(n_mu) || n_mu < 2L) {
    stop("'n_mu' must be an integer >= 2.", call. = FALSE)
  }
  if (!is.finite(min_ratio) || !is.finite(max_ratio) ||
      min_ratio <= 0 || max_ratio <= min_ratio) {
    stop("Require 0 < 'min_ratio' < 'max_ratio'.", call. = FALSE)
  }

  exp(seq(log(min_ratio), log(max_ratio), length.out = n_mu))
}

.csrr_prepare_xy <- function(x, y, intercept = TRUE,
                             standardize = FALSE,
                             tol = sqrt(.Machine$double.eps)) {
  x <- .csrr_numeric_matrix(x)
  y <- as.numeric(y)

  n <- nrow(x)
  p <- ncol(x)

  if (length(y) != n) {
    stop("Length of 'y' must equal nrow(x).", call. = FALSE)
  }
  if (anyNA(x) || anyNA(y)) {
    stop("Missing values are not supported.", call. = FALSE)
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
  beta_ls_work <- as.vector(V %*% theta_ls)

  ls_resid_work <- y_work - as.vector(x_work %*% beta_ls_work)
  df_resid_ls <- n - r - as.integer(intercept)
  rss_ls <- sum(ls_resid_work^2)
  sigma2_hat <- if (df_resid_ls > 0) rss_ls / df_resid_ls else NA_real_

  list(
    x = x,
    y = y,
    n = n,
    p = p,
    names = nm,
    rank = r,
    intercept = intercept,
    standardize = standardize,
    tol = tol,
    x_center = x_center,
    x_scale = x_scale,
    y_center = y_center,
    x_work = x_work,
    y_work = y_work,
    U = U,
    V = V,
    singular_values = singular_values,
    d = d,
    theta_ls = theta_ls,
    beta_ls_work = beta_ls_work,
    df_resid_ls = df_resid_ls,
    rss_ls = rss_ls,
    sigma2_hat = sigma2_hat,
    spectrum_scale = stats::median(d),
    condition_number = if (length(d) > 1L) max(d) / min(d) else 1
  )
}

.csrr_make_folds <- function(n, k, repeats, seed) {
  k <- as.integer(k)
  repeats <- as.integer(repeats)

  if (k < 2L || k > n) {
    stop("'k' must satisfy 2 <= k <= n.", call. = FALSE)
  }
  if (repeats < 1L) {
    stop("'repeats' must be >= 1.", call. = FALSE)
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }

  out <- vector("list", repeats)

  for (b in seq_len(repeats)) {
    out[[b]] <- sample(rep(seq_len(k), length.out = n))
  }

  out
}
