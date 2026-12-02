.csrr_formula_design <- function(formula, data,
                                 subset = NULL,
                                 na.action = stats::na.omit,
                                 contrasts = NULL) {
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula.", call. = FALSE)
  }

  if (is.null(subset)) {
    mf <- stats::model.frame(
      formula = formula,
      data = data,
      na.action = na.action,
      drop.unused.levels = TRUE
    )
  } else {
    mf <- stats::model.frame(
      formula = formula,
      data = data,
      subset = subset,
      na.action = na.action,
      drop.unused.levels = TRUE
    )
  }

  tt <- stats::terms(mf)

  if (length(attr(tt, "offset"))) {
    stop("Formula offsets are not supported in csrr version 0.0.5.",
         call. = FALSE)
  }

  y <- stats::model.response(mf)

  if (!is.numeric(y)) {
    stop("The response must be numeric for CSRR.", call. = FALSE)
  }

  mm_full <- stats::model.matrix(
    tt,
    data = mf,
    contrasts.arg = contrasts
  )

  has_intercept <- identical(attr(tt, "intercept"), 1L)

  if (has_intercept && "(Intercept)" %in% colnames(mm_full)) {
    mm <- mm_full[, colnames(mm_full) != "(Intercept)", drop = FALSE]
  } else {
    mm <- mm_full
  }

  if (ncol(mm) < 1L) {
    stop("The formula must define at least one predictor column.",
         call. = FALSE)
  }

  factor_vars <- names(mf)[vapply(mf, is.factor, logical(1))]
  xlevels <- lapply(mf[factor_vars], levels)

  info <- list(
    formula = formula,
    terms = tt,
    xlevels = xlevels,
    contrasts = attr(mm_full, "contrasts"),
    intercept = has_intercept,
    column_names = colnames(mm),
    na.action = attr(mf, "na.action")
  )

  list(
    x = mm,
    y = as.numeric(y),
    model = mf,
    info = info
  )
}


.csrr_formula_newdata <- function(info, newdata,
                                  na.action = stats::na.pass,
                                  response = FALSE) {
  if (is.null(info) || is.null(info$terms)) {
    stop("Formula metadata are unavailable.", call. = FALSE)
  }

  tt <- if (response) {
    info$terms
  } else {
    stats::delete.response(info$terms)
  }

  mf <- stats::model.frame(
    tt,
    data = newdata,
    na.action = na.action,
    xlev = info$xlevels,
    drop.unused.levels = FALSE
  )

  y <- if (response) {
    stats::model.response(mf)
  } else {
    NULL
  }

  tt_pred <- stats::delete.response(info$terms)

  mm_full <- stats::model.matrix(
    tt_pred,
    data = mf,
    contrasts.arg = info$contrasts
  )

  if (info$intercept && "(Intercept)" %in% colnames(mm_full)) {
    mm <- mm_full[, colnames(mm_full) != "(Intercept)", drop = FALSE]
  } else {
    mm <- mm_full
  }

  missing_cols <- setdiff(info$column_names, colnames(mm))
  if (length(missing_cols)) {
    stop(
      "New data could not reproduce design column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  mm <- mm[, info$column_names, drop = FALSE]

  list(
    x = mm,
    y = if (is.null(y)) NULL else as.numeric(y),
    model = mf
  )
}


.csrr_attach_formula <- function(object, design, call,
                                 keep_model = TRUE) {
  object$call <- call
  object$formula <- design$info$formula
  object$terms <- design$info$terms
  object$xlevels <- design$info$xlevels
  object$contrasts <- design$info$contrasts
  object$formula_columns <- design$info$column_names
  object$na.action <- design$info$na.action
  object$formula_info <- design$info

  if (keep_model) {
    object$model <- design$model
  }

  object
}


.csrr_predict_matrix <- function(object, newdata,
                                 na.action = stats::na.pass) {
  if (!is.null(object$formula_info)) {
    return(
      .csrr_formula_newdata(
        object$formula_info,
        newdata = newdata,
        na.action = na.action,
        response = FALSE
      )$x
    )
  }

  .csrr_numeric_matrix(newdata)
}
