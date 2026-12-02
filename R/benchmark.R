#' Benchmark CSRR Against Ridge, PCR, PLS, and OLS
#'
#' Uses identical repeated cross-validation folds across methods and supports
#' either a numeric matrix interface or a standard formula/data interface.
#'
#' @param x Numeric design matrix/data frame or formula.
#' @param ... Additional method arguments.
#' @return An object of class `"csrr_benchmark"`.
#' @export
benchmark_csrr <- function(x, ...) {
  UseMethod("benchmark_csrr")
}


#' @rdname benchmark_csrr
#' @param data Development data frame for the formula method.
#' @param test_data Optional untouched test data frame containing the response.
#' @param subset Optional development-data subset.
#' @param na.action Missing-data action.
#' @param contrasts Optional formula contrasts.
#' @param model Retain the development model frame.
#' @export
benchmark_csrr.formula <- function(
    x, data = parent.frame(),
    test_data = NULL,
    subset = NULL,
    na.action = stats::na.omit,
    contrasts = NULL,
    model = TRUE, ...) {

  call <- match.call()

  design <- .csrr_formula_design(
    formula = x,
    data = data,
    subset = subset,
    na.action = na.action,
    contrasts = contrasts
  )

  if (!isTRUE(design$info$intercept)) {
    stop(
      "benchmark_csrr() currently requires a formula with ",
      "an intercept so CSRR, ridge, PCR, and PLS use matched preprocessing.",
      call. = FALSE
    )
  }

  x_test <- NULL
  y_test <- NULL

  if (!is.null(test_data)) {
    test_design <- .csrr_formula_newdata(
      design$info,
      newdata = test_data,
      na.action = na.action,
      response = TRUE
    )
    x_test <- test_design$x
    y_test <- test_design$y
  }

  out <- benchmark_csrr.default(
    x = design$x,
    y = design$y,
    x_test = x_test,
    y_test = y_test,
    ...
  )

  out$call <- call
  out$formula <- design$info$formula
  out$terms <- design$info$terms
  out$xlevels <- design$info$xlevels
  out$contrasts <- design$info$contrasts
  out$formula_columns <- design$info$column_names
  out$na.action <- design$info$na.action
  out$formula_info <- design$info

  out$cv$CSRR$fit_min <- .csrr_attach_formula(
    out$cv$CSRR$fit_min, design, call, keep_model = model
  )
  out$cv$CSRR$fit_1se <- .csrr_attach_formula(
    out$cv$CSRR$fit_1se, design, call, keep_model = model
  )
  out$cv$CSRR$path <- .csrr_attach_formula(
    out$cv$CSRR$path, design, call, keep_model = model
  )

  if (model) {
    out$model <- design$model
  }

  out
}



# Internal ridge path fit using the same preprocessing conventions as CSRR.
.ridge_path_fit <- function(x, y, lambda_ratio,
                            intercept = TRUE,
                            standardize = FALSE,
                            tol = sqrt(.Machine$double.eps)) {
  prep <- .csrr_prepare_xy(
    x, y,
    intercept = intercept,
    standardize = standardize,
    tol = tol
  )

  lambda <- lambda_ratio * prep$spectrum_scale

  filter <- outer(
    prep$d,
    lambda,
    FUN = function(d, lam) d / (d + lam)
  )

  theta <- filter * prep$theta_ls
  beta_work <- prep$V %*% theta
  beta <- beta_work / prep$x_scale

  intercepts <- if (intercept) {
    prep$y_center - as.vector(crossprod(prep$x_center, beta))
  } else {
    rep(0, length(lambda))
  }

  list(
    coefficients = beta,
    intercepts = intercepts,
    lambda = lambda,
    lambda_ratio = lambda_ratio,
    effective_df = colSums(filter) + as.integer(intercept),
    prep = prep
  )
}


.ridge_path_predict <- function(fit, newdata) {
  newdata <- .csrr_numeric_matrix(newdata)

  if (ncol(newdata) != nrow(fit$coefficients)) {
    stop("'newdata' has the wrong number of predictors.",
         call. = FALSE)
  }

  sweep(
    newdata %*% fit$coefficients,
    2L,
    fit$intercepts,
    FUN = "+"
  )
}


# Internal PCR path. Singular values are returned in decreasing order by svd().
.pcr_path_fit <- function(x, y, max_components,
                          intercept = TRUE,
                          standardize = FALSE,
                          tol = sqrt(.Machine$double.eps)) {
  prep <- .csrr_prepare_xy(
    x, y,
    intercept = intercept,
    standardize = standardize,
    tol = tol
  )

  max_components <- min(as.integer(max_components), prep$rank)

  if (max_components < 1L) {
    stop("PCR requires at least one available spectral component.",
         call. = FALSE)
  }

  component_grid <- seq_len(max_components)

  beta_work <- vapply(
    component_grid,
    FUN.VALUE = numeric(prep$p),
    FUN = function(k) {
      as.vector(
        prep$V[, seq_len(k), drop = FALSE] %*%
          prep$theta_ls[seq_len(k)]
      )
    }
  )

  beta <- beta_work / prep$x_scale

  intercepts <- if (intercept) {
    prep$y_center - as.vector(crossprod(prep$x_center, beta))
  } else {
    rep(0, max_components)
  }

  list(
    coefficients = beta,
    intercepts = intercepts,
    components = component_grid,
    prep = prep
  )
}


.pcr_path_predict <- function(fit, newdata) {
  newdata <- .csrr_numeric_matrix(newdata)

  if (ncol(newdata) != nrow(fit$coefficients)) {
    stop("'newdata' has the wrong number of predictors.",
         call. = FALSE)
  }

  sweep(
    newdata %*% fit$coefficients,
    2L,
    fit$intercepts,
    FUN = "+"
  )
}


# Minimum-norm least-squares reference.
.ols_min_norm_fit <- function(x, y,
                              intercept = TRUE,
                              standardize = FALSE,
                              tol = sqrt(.Machine$double.eps)) {
  prep <- .csrr_prepare_xy(
    x, y,
    intercept = intercept,
    standardize = standardize,
    tol = tol
  )

  beta <- prep$beta_ls_work / prep$x_scale

  intercept_value <- if (intercept) {
    prep$y_center - sum(prep$x_center * beta)
  } else {
    0
  }

  list(
    coefficients = beta,
    intercept = intercept_value,
    rank = prep$rank
  )
}


.ols_min_norm_predict <- function(fit, newdata) {
  newdata <- .csrr_numeric_matrix(newdata)
  as.vector(fit$intercept + newdata %*% fit$coefficients)
}


.select_cv_min <- function(repeat_rmse, tuning,
                           stronger_is_larger = TRUE) {
  mean_rmse <- colMeans(repeat_rmse)

  se_rmse <- if (nrow(repeat_rmse) > 1L) {
    apply(repeat_rmse, 2L, stats::sd) / sqrt(nrow(repeat_rmse))
  } else {
    rep(NA_real_, ncol(repeat_rmse))
  }

  index_min <- which.min(mean_rmse)

  if (all(is.na(se_rmse))) {
    index_1se <- index_min
  } else {
    cutoff <- mean_rmse[index_min] + se_rmse[index_min]
    eligible <- which(mean_rmse <= cutoff)

    if (stronger_is_larger) {
      index_1se <- eligible[which.max(tuning[eligible])]
    } else {
      index_1se <- eligible[which.min(tuning[eligible])]
    }
  }

  list(
    table = data.frame(
      index = seq_along(tuning),
      tuning = tuning,
      mean_rmse = mean_rmse,
      se_rmse = se_rmse
    ),
    index_min = index_min,
    index_1se = index_1se
  )
}


.pls_fit <- function(x, y, ncomp,
                     standardize = FALSE) {
  if (!requireNamespace("pls", quietly = TRUE)) {
    stop(
      "Package 'pls' is required for the PLS benchmark. ",
      "Install it or set include_pls = FALSE.",
      call. = FALSE
    )
  }

  x <- .csrr_numeric_matrix(x)
  y <- as.numeric(y)

  dat <- as.data.frame(x)
  names(dat) <- make.names(
    if (is.null(colnames(x))) {
      paste0("x", seq_len(ncol(x)))
    } else {
      colnames(x)
    },
    unique = TRUE
  )
  dat$.response <- y

  fit <- pls::plsr(
    .response ~ .,
    data = dat,
    ncomp = ncomp,
    scale = standardize,
    validation = "none",
    method = "simpls"
  )

  list(
    fit = fit,
    predictor_names = setdiff(names(dat), ".response"),
    ncomp = ncomp
  )
}


.pls_predict_components <- function(fit, newdata, components) {
  newdata <- .csrr_numeric_matrix(newdata)

  dat <- as.data.frame(newdata)
  names(dat) <- fit$predictor_names

  out <- vapply(
    components,
    FUN.VALUE = numeric(nrow(newdata)),
    FUN = function(k) {
      as.numeric(
        stats::predict(
          fit$fit,
          newdata = dat,
          ncomp = k
        )
      )
    }
  )

  if (is.null(dim(out))) {
    out <- matrix(out, ncol = 1L)
  }

  out
}


#' Benchmark CSRR Against Ridge, PCR, PLS, and OLS
#'
#' Uses identical repeated K-fold partitions for CSRR, ridge regression,
#' principal component regression (PCR), and partial least squares (PLS).
#' Optional held-out test data can be supplied to produce a manuscript-ready
#' performance table and paired bootstrap RMSE contrasts.
#'
#' Ridge is tuned on the dimensionless ratio
#' \eqn{\lambda / \mathrm{median}(d)}, matching the scale normalization used
#' for CSRR. PCR and PLS are tuned by their number of components.
#'
#' @param x Development-set design matrix.
#' @param y Development-set response.
#' @param x_test Optional untouched test-set design matrix.
#' @param y_test Optional untouched test-set response.
#' @param mu_ratio Candidate CSRR ratios. If NULL, the default [cv_csrr()]
#'   grid is used.
#' @param ridge_ratio Candidate ridge ratios. If NULL, the CSRR ratio grid
#'   is reused.
#' @param max_pcr Maximum PCR component count.
#' @param max_pls Maximum PLS component count.
#' @param k Number of CV folds.
#' @param repeats Number of repeated fold partitions.
#' @param seed Random seed controlling the shared folds.
#' @param intercept Include an unpenalized intercept.
#' @param standardize Standardize predictors within each training fold.
#' @param tol Numerical rank tolerance.
#' @param include_pls Include PLS in the comparison.
#' @param bootstrap_B Number of paired bootstrap resamples for test-set RMSE
#'   differences. Set to 0 to skip.
#' @param conf Confidence level for paired bootstrap intervals.
#'
#' @param ... Reserved for method dispatch; currently unused.
#' @return An object of class `"csrr_benchmark"`.
#' @export
benchmark_csrr.default <- function(
    x, y,
    x_test = NULL, y_test = NULL,
    mu_ratio = NULL,
    ridge_ratio = NULL,
    max_pcr = 30L,
    max_pls = 30L,
    k = 10L,
    repeats = 5L,
    seed = 20261014,
    intercept = TRUE,
    standardize = FALSE,
    tol = sqrt(.Machine$double.eps),
    include_pls = TRUE,
    bootstrap_B = 2000L,
    conf = 0.95, ...) {

  if (!isTRUE(intercept)) {
    stop(
      "benchmark_csrr() currently requires intercept = TRUE ",
      "so that the CSRR, ridge, PCR, and PLS preprocessing conventions match.",
      call. = FALSE
    )
  }

  x <- .csrr_numeric_matrix(x)
  y <- as.numeric(y)

  if (length(y) != nrow(x)) {
    stop("Length of 'y' must equal nrow(x).", call. = FALSE)
  }

  have_test <- !is.null(x_test) || !is.null(y_test)

  if (have_test) {
    if (is.null(x_test) || is.null(y_test)) {
      stop("Supply both 'x_test' and 'y_test', or neither.",
           call. = FALSE)
    }

    x_test <- .csrr_numeric_matrix(x_test)
    y_test <- as.numeric(y_test)

    if (ncol(x_test) != ncol(x) ||
        length(y_test) != nrow(x_test)) {
      stop("Test data dimensions are incompatible with development data.",
           call. = FALSE)
    }
  }

  # CSRR creates the shared repeated-fold structure.
  cv_cs <- cv_csrr.default(
    x = x,
    y = y,
    mu_ratio = mu_ratio,
    k = k,
    repeats = repeats,
    seed = seed,
    intercept = TRUE,
    standardize = standardize,
    tol = tol
  )

  folds <- cv_cs$folds
  mu_ratio <- cv_cs$cv$mu_ratio

  if (is.null(ridge_ratio)) {
    ridge_ratio <- mu_ratio
  } else {
    ridge_ratio <- sort(unique(as.numeric(ridge_ratio)))
    if (!length(ridge_ratio) ||
        any(!is.finite(ridge_ratio)) ||
        any(ridge_ratio <= 0)) {
      stop("'ridge_ratio' must contain finite positive values.",
           call. = FALSE)
    }
  }

  n <- nrow(x)
  p <- ncol(x)

  min_train_n <- min(vapply(
    folds,
    FUN.VALUE = integer(1),
    FUN = function(f) n - max(tabulate(f, nbins = k))
  ))

  max_component_allowed <- min(
    p,
    min_train_n - 1L
  )

  max_pcr <- min(as.integer(max_pcr), max_component_allowed)
  max_pls <- min(as.integer(max_pls), max_component_allowed)

  if (max_pcr < 1L) {
    stop("No PCR components are available.", call. = FALSE)
  }

  if (include_pls && max_pls < 1L) {
    stop("No PLS components are available.", call. = FALSE)
  }

  ridge_repeat_rmse <- matrix(
    NA_real_,
    nrow = repeats,
    ncol = length(ridge_ratio)
  )

  pcr_repeat_rmse <- matrix(
    NA_real_,
    nrow = repeats,
    ncol = max_pcr
  )

  pls_repeat_rmse <- if (include_pls) {
    matrix(
      NA_real_,
      nrow = repeats,
      ncol = max_pls
    )
  } else {
    NULL
  }

  for (b in seq_len(repeats)) {
    pred_ridge <- matrix(
      NA_real_,
      nrow = n,
      ncol = length(ridge_ratio)
    )

    pred_pcr <- matrix(
      NA_real_,
      nrow = n,
      ncol = max_pcr
    )

    pred_pls <- if (include_pls) {
      matrix(
        NA_real_,
        nrow = n,
        ncol = max_pls
      )
    } else {
      NULL
    }

    for (fold in seq_len(k)) {
      validation <- which(folds[[b]] == fold)
      training <- setdiff(seq_len(n), validation)

      ridge_fit <- .ridge_path_fit(
        x[training, , drop = FALSE],
        y[training],
        lambda_ratio = ridge_ratio,
        intercept = TRUE,
        standardize = standardize,
        tol = tol
      )

      pred_ridge[validation, ] <- .ridge_path_predict(
        ridge_fit,
        x[validation, , drop = FALSE]
      )

      pcr_fit <- .pcr_path_fit(
        x[training, , drop = FALSE],
        y[training],
        max_components = max_pcr,
        intercept = TRUE,
        standardize = standardize,
        tol = tol
      )

      available_pcr <- length(pcr_fit$components)

      pred_pcr[
        validation,
        seq_len(available_pcr)
      ] <- .pcr_path_predict(
        pcr_fit,
        x[validation, , drop = FALSE]
      )

      if (available_pcr < max_pcr) {
        pred_pcr[
          validation,
          (available_pcr + 1L):max_pcr
        ] <- NA_real_
      }

      if (include_pls) {
        pls_fit <- .pls_fit(
          x[training, , drop = FALSE],
          y[training],
          ncomp = max_pls,
          standardize = standardize
        )

        pred_pls[validation, ] <- .pls_predict_components(
          pls_fit,
          x[validation, , drop = FALSE],
          seq_len(max_pls)
        )
      }
    }

    ridge_repeat_rmse[b, ] <- sqrt(
      colMeans((y - pred_ridge)^2)
    )

    pcr_repeat_rmse[b, ] <- vapply(
      seq_len(max_pcr),
      FUN.VALUE = numeric(1),
      FUN = function(j) {
        if (anyNA(pred_pcr[, j])) {
          Inf
        } else {
          sqrt(mean((y - pred_pcr[, j])^2))
        }
      }
    )

    if (include_pls) {
      pls_repeat_rmse[b, ] <- sqrt(
        colMeans((y - pred_pls)^2)
      )
    }
  }

  ridge_selection <- .select_cv_min(
    ridge_repeat_rmse,
    tuning = ridge_ratio,
    stronger_is_larger = TRUE
  )

  pcr_selection <- .select_cv_min(
    pcr_repeat_rmse,
    tuning = seq_len(max_pcr),
    stronger_is_larger = FALSE
  )

  if (include_pls) {
    pls_selection <- .select_cv_min(
      pls_repeat_rmse,
      tuning = seq_len(max_pls),
      stronger_is_larger = FALSE
    )
  } else {
    pls_selection <- NULL
  }

  # Fit selected models to the full development sample.
  ridge_full <- .ridge_path_fit(
    x, y,
    lambda_ratio = ridge_ratio,
    intercept = TRUE,
    standardize = standardize,
    tol = tol
  )

  ridge_index <- ridge_selection$index_min
  ridge_selected <- list(
    coefficients = ridge_full$coefficients[, ridge_index],
    intercept = ridge_full$intercepts[ridge_index],
    lambda_ratio = ridge_ratio[ridge_index],
    lambda = ridge_full$lambda[ridge_index],
    effective_df = ridge_full$effective_df[ridge_index]
  )

  pcr_components <- pcr_selection$index_min

  pcr_full <- .pcr_path_fit(
    x, y,
    max_components = max_pcr,
    intercept = TRUE,
    standardize = standardize,
    tol = tol
  )

  pcr_selected <- list(
    coefficients = pcr_full$coefficients[, pcr_components],
    intercept = pcr_full$intercepts[pcr_components],
    components = pcr_components
  )

  if (include_pls) {
    pls_components <- pls_selection$index_min
    pls_full <- .pls_fit(
      x, y,
      ncomp = max_pls,
      standardize = standardize
    )
  } else {
    pls_components <- NA_integer_
    pls_full <- NULL
  }

  ols_full <- .ols_min_norm_fit(
    x, y,
    intercept = TRUE,
    standardize = standardize,
    tol = tol
  )

  cv_rows <- list(
    data.frame(
      method = "CSRR",
      tuning = cv_cs$mu_ratio_min,
      tuning_name = "mu_ratio",
      cv_rmse = cv_cs$cv$mean_rmse[cv_cs$index_min],
      complexity = effective_df(cv_cs$fit_min)
    ),
    data.frame(
      method = "Ridge",
      tuning = ridge_selected$lambda_ratio,
      tuning_name = "lambda_ratio",
      cv_rmse = ridge_selection$table$mean_rmse[ridge_index],
      complexity = ridge_selected$effective_df
    ),
    data.frame(
      method = "PCR",
      tuning = pcr_components,
      tuning_name = "components",
      cv_rmse = pcr_selection$table$mean_rmse[pcr_components],
      complexity = pcr_components
    )
  )

  if (include_pls) {
    cv_rows[[length(cv_rows) + 1L]] <- data.frame(
      method = "PLS",
      tuning = pls_components,
      tuning_name = "components",
      cv_rmse = pls_selection$table$mean_rmse[pls_components],
      complexity = pls_components
    )
  }

  cv_summary <- do.call(rbind, cv_rows)
  rownames(cv_summary) <- NULL

  test_summary <- NULL
  test_predictions <- NULL
  bootstrap <- NULL

  if (have_test) {
    pred_csrr <- stats::predict(
      cv_cs$fit_min,
      newdata = x_test
    )

    pred_ridge <- as.vector(
      ridge_selected$intercept +
        x_test %*% ridge_selected$coefficients
    )

    pred_pcr <- as.vector(
      pcr_selected$intercept +
        x_test %*% pcr_selected$coefficients
    )

    pred_ols <- .ols_min_norm_predict(
      ols_full,
      x_test
    )

    pred_list <- list(
      CSRR = pred_csrr,
      Ridge = pred_ridge,
      PCR = pred_pcr
    )

    if (include_pls) {
      pred_list$PLS <- as.numeric(
        stats::predict(
          pls_full$fit,
          newdata = stats::setNames(
            as.data.frame(x_test),
            pls_full$predictor_names
          ),
          ncomp = pls_components
        )
      )
    }

    pred_list$OLS <- pred_ols

    test_summary <- do.call(
      rbind,
      lapply(names(pred_list), function(method) {
        met <- prediction_metrics(
          y_test,
          pred_list[[method]]
        )

        data.frame(
          method = method,
          test_RMSE = unname(met["RMSE"]),
          test_MAE = unname(met["MAE"]),
          test_R2 = unname(met["R2"])
        )
      })
    )
    rownames(test_summary) <- NULL

    complexity_lookup <- c(
      CSRR = effective_df(cv_cs$fit_min),
      Ridge = ridge_selected$effective_df,
      PCR = pcr_components,
      OLS = ols_full$rank + 1
    )

    if (include_pls) {
      complexity_lookup <- c(
        complexity_lookup,
        PLS = pls_components
      )
    }

    test_summary$complexity <- unname(
      complexity_lookup[test_summary$method]
    )

    test_predictions <- data.frame(
      truth = y_test,
      as.data.frame(pred_list, check.names = FALSE)
    )

    if (bootstrap_B > 0L) {
      contrasts <- setdiff(
        names(pred_list),
        c("CSRR", "OLS")
      )

      bootstrap <- do.call(
        rbind,
        lapply(contrasts, function(other) {
          boot <- paired_rmse_bootstrap(
            truth = y_test,
            prediction_a = pred_list$CSRR,
            prediction_b = pred_list[[other]],
            B = bootstrap_B,
            conf = conf,
            seed = seed
          )

          data.frame(
            contrast = paste0("CSRR - ", other),
            observed = boot$observed,
            median = boot$median,
            lower = boot$lower,
            upper = boot$upper,
            conf = conf,
            B = bootstrap_B
          )
        })
      )
      rownames(bootstrap) <- NULL
    }
  }

  out <- list(
    call = match.call(),
    folds = folds,
    cv = list(
      CSRR = cv_cs,
      Ridge = list(
        selection = ridge_selection,
        repeat_rmse = ridge_repeat_rmse,
        selected = ridge_selected
      ),
      PCR = list(
        selection = pcr_selection,
        repeat_rmse = pcr_repeat_rmse,
        selected = pcr_selected
      ),
      PLS = if (include_pls) {
        list(
          selection = pls_selection,
          repeat_rmse = pls_repeat_rmse,
          selected_components = pls_components,
          fit = pls_full
        )
      } else {
        NULL
      }
    ),
    cv_summary = cv_summary,
    test_summary = test_summary,
    test_predictions = test_predictions,
    bootstrap = bootstrap,
    include_pls = include_pls,
    seed = seed,
    k = k,
    repeats = repeats
  )

  class(out) <- "csrr_benchmark"
  out
}


#' @export
print.csrr_benchmark <- function(x, ...) {
  cat("CSRR Benchmark\n")
  cat(" ", x$repeats, "x", x$k,
      "-fold shared cross-validation\n", sep = "")
  cat("\nSelected models:\n")
  print(x$cv_summary, row.names = FALSE)

  if (!is.null(x$test_summary)) {
    cat("\nHeld-out performance:\n")
    print(x$test_summary, row.names = FALSE)
  }

  if (!is.null(x$bootstrap)) {
    cat("\nPaired held-out RMSE contrasts:\n")
    print(x$bootstrap, row.names = FALSE)
  }

  invisible(x)
}
