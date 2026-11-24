#' Create an sdmTMB-compatible spatial mesh
#'
#' Uses the upstream fmesher preparation unchanged. Numeric model fitting is
#' handled by the Rust backend in [sdmRust()].
#' @param data A data frame with projected coordinates.
#' @param xy_cols Names of the two coordinate columns.
#' @param ... Arguments passed to [sdmTMB::make_mesh()].
#' @return An sdmTMBmesh object accepted by both packages.
#' @export
make_mesh <- function(data, xy_cols, ...) sdmTMB::make_mesh(data, xy_cols, ...)

#' Tweedie compound Poisson-gamma response family
#'
#' Uses the same family descriptor as sdmTMB. The Rust density supports power
#' parameters strictly between one and two and includes exact zeros.
#' @param link Link function; the Rust backend currently supports only log.
#' @return A family descriptor for [sdmRust()].
#' @export
tweedie <- function(link = "log") sdmTMB::tweedie(link = link)

#' Compare measured sdmTMB and sdmRust timings
#'
#' Returns saved local benchmark medians, not a prediction for other computers.
#' See the package vignettes for hardware, statistical scope and timing methods.
#' @return A data frame with example, operation, engine and elapsed seconds.
#' @export
benchmark_comparison <- function() {
  path <- system.file("benchmarks", "median.csv", package = "sdmRust")
  if (!nzchar(path)) {
    stop("Benchmark results are unavailable")
  }
  utils::read.csv(path)
}

#' Extract fitted coefficients
#' @param object A fitted sdmRust object.
#' @param ... Reserved for compatibility.
#' @return Named fixed-effect coefficients.
#' @export
coef.sdmRust <- function(object, ...) object$coefficients

#' Print a fitted sparse Rust model
#' @method print sdmRust
#' @param x A fitted sdmRust object.
#' @param ... Reserved for compatibility.
#' @return The input object invisibly.
#' @export
print.sdmRust <- function(x, ...) {
  cat("sdmRust", x$objective$prepared$family, "model\n")
  print(x$coefficients)
  cat(
    "Marginal NLL:",
    x$model$objective,
    " Maximum score:",
    x$max_gradient,
    "\n"
  )
  invisible(x)
}

#' Read the preserved upstream help files
#'
#' Prints a pinned, unchanged sdmTMB help snapshot with a reference notice.
#' These files document upstream features, including features pending in Rust.
#' @param topic An original upstream help filename without the Rd extension,
#'   for example sdmTMB, predict.sdmTMB, families, or surveydata.
#' @return The installed source-help path invisibly.
#' @export
upstream_help <- function(topic = "sdmTMB") {
  if (length(topic) != 1L || !is.character(topic) || basename(topic) != topic) {
    stop("Supply a single upstream help topic")
  }
  path <- system.file(
    "upstream",
    "man",
    paste0(topic, ".Rd"),
    package = "sdmRust"
  )
  if (!nzchar(path)) {
    stop("Unknown upstream help topic")
  }
  cat("sdmTMB reference help; see ?sdmRust for implemented Rust features.\n\n")
  tools::Rd2txt(path)
  invisible(path)
}
