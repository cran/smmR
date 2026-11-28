#' Deprecated functions in package smmR
#'
#' @description These functions are provided for compatibility with older
#'   versions of smmR only, and will be removed in a future version.
#'
#'   * `getKernel()`: use [get.kernel] instead;
#'   * `getProcesses()`: use [get.processes] instead.
#'
#' @param ... Arguments passed to the new function.
#'
#' @return The value of the new function.
#'
#' @name smmR-deprecated
#' @keywords internal
NULL


#' @rdname smmR-deprecated
#' @export
getKernel <- function(...) {
  .Deprecated("get.kernel", package = "smmR")
  get.kernel(...)
}


#' @rdname smmR-deprecated
#' @export
getProcesses <- function(...) {
  .Deprecated("get.processes", package = "smmR")
  get.processes(...)
}
