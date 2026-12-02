#' Extract the CSRR Spectral Decomposition
#'
#' @param object A fitted object from [csrr()].
#' @return A data frame with one row per nonzero spectral direction.
#' @export
csrr_spectral <- function(object) {
  if (!inherits(object, "csrr")) {
    stop("'object' must inherit from class 'csrr'.", call. = FALSE)
  }

  s <- object$spectral

  data.frame(
    direction = seq_along(s$d),
    singular_value = s$singular_values,
    d = s$d,
    theta_ls = s$theta_ls,
    f_cs = s$filter,
    suppression_factor = s$suppression,
    theta_real = s$theta_real,
    theta_imag = s$theta_imag,
    theta_suppressed = s$theta_suppressed,
    stringsAsFactors = FALSE
  )
}
