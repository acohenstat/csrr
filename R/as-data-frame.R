#' @export
as.data.frame.csrr_suppression <- function(
    x, row.names = NULL, optional = FALSE, ...) {
  tidy_csrr(x)
}


#' @export
as.data.frame.csrr_suppression_path <- function(
    x, row.names = NULL, optional = FALSE, ...) {
  tidy_csrr(x)
}
