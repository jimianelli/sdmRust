#' Annual area-weighted indices for a stationary Tweedie AR(1) fit
#'
#' Sums density times area by year on the response scale. Generalized delta
#' standard errors propagate uncertainty in the field and fitted parameters,
#' including their covariance. Epsilon bias correction differentiates the
#' Laplace marginal likelihood with respect to a perturbation of each total.
#'
#' @param object An intercept-only stationary Tweedie AR(1) [sdmRust()] fit
#'   prepared with version 0.2.3 or later.
#' @param newdata Data frame with the fitted coordinate and time column names.
#'   Supply one row per prediction cell and year, in the mesh coordinate units.
#'   Locations must lie inside the mesh. Survey-gap years can be included.
#' @param area Nonnegative area weights, one per row or a common scalar.
#'   Choose units to convert density to the desired units of the annual total.
#' @param bias_correct Logical. Apply the epsilon correction to the estimate?
#' @return A data frame in time order, with the fitted time column, selected
#'   estimate, generalized delta SE of the plug-in index, and plug-in estimate.
#'   Switching on the correction changes the estimate and preserves this SE.
#' @seealso [sdmTMB::get_index()]
#' @export
sdmrust_index <- function(object, newdata, area = 1, bias_correct = TRUE) {
  d <- object$objective$prepared
  setup <- d$index_grid
  if (!inherits(object, "sdmRust") || is.null(setup)) {
    stop("An intercept-only stationary Tweedie AR(1) fit from sdmRust >= 0.2.3 is required")
  }
  if (!is.logical(bias_correct) || length(bias_correct) != 1L || is.na(bias_correct)) {
    stop("bias_correct must be TRUE or FALSE")
  }
  if (!is.data.frame(newdata) || !nrow(newdata) ||
      !all(c(setup$xy, setup$time) %in% names(newdata))) {
    stop("Supply prediction rows with the fitted coordinate and time columns")
  }
  xy <- as.matrix(newdata[, setup$xy, drop = FALSE])
  year <- match(newdata[[setup$time]], setup$years)
  if (!is.numeric(xy) || any(!is.finite(xy)) || anyNA(year)) {
    stop("Supply finite coordinates and years in the fitted time sequence")
  }
  if (!is.numeric(area) || !is.null(dim(area)) || !length(area) ||
      !length(area) %in% c(1L, nrow(xy)) || any(!is.finite(area) | area < 0)) {
    stop("area must contain finite nonnegative weights, one per row or a common scalar")
  }
  area <- rep_len(as.double(area), nrow(xy))
  years <- sort(unique(year))
  group <- match(year, years)
  if (any(rowsum(area, group) <= 0)) stop("Each reported year needs positive total area")

  basis <- Matrix::drop0(fmesher::fm_basis(setup$mesh, loc = xy))
  if (any(abs(Matrix::rowSums(basis) - 1) > 1e-8)) stop("Prediction location outside the mesh")
  a <- as(basis, "TsparseMatrix")
  P <- Matrix::sparseMatrix(i = a@i + 1L,
    j = a@j + 1L + d$field_vertices * (year[a@i + 1L] - 1L),
    x = a@x, dims = c(nrow(xy), d$m))
  P <- as(P[, d$perm, drop = FALSE], "RsparseMatrix")
  theta <- object$model$par
  q <- .Call("sdm_index_report", list(d$dims, d$idx, d$packed, as.double(theta),
    object$objective$mode(theta), P@p, P@j, P@x, group - 1L, area,
    as.integer(c(length(years), bias_correct))), PACKAGE = "sdmRust")
  G <- t(q[4:9, , drop = FALSE])
  variance <- q[3, ] + rowSums(G * t(solve(object$hessian, t(G))))
  if (any(!is.finite(variance) | variance < 0)) stop("Invalid annual index variance")
  ans <- data.frame(time = setup$years[years], estimate = q[2, ], se = sqrt(variance),
    plugin = q[1, ])
  names(ans)[1L] <- setup$time
  ans
}
