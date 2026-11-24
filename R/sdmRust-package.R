#' sdmRust: sparse spatial models with a Rust numerical backend
#'
#' See [sdmRust()] for fitting and [benchmark_comparison()] for measurements.
#' Upstream help and vignette source snapshots are installed under
#' system.file("upstream", package = "sdmRust"). They document sdmTMB capabilities;
#' the companion vignettes identify the currently supported Rust subset.
#' @keywords internal
#' @import stats
#' @importFrom methods as
#' @importFrom utils getFromNamespace
#' @useDynLib sdmRust, .registration = TRUE
"_PACKAGE"
