# Source from the sdmRust project directory after cargo build --release.
#' Load a development Rust library
#' @param path Path to the development cdylib. Installed packages load automatically.
#' @return The library path invisibly.
#' @export
sdmrust_load <- function(
  path = file.path(
    "target",
    "release",
    paste0(
      "libsdmrust",
      if (Sys.info()[["sysname"]] == "Darwin") {
        ".dylib"
      } else {
        .Platform$dynlib.ext
      }
    )
  )
) {
  if ("sdmRust" %in% names(getLoadedDLLs())) {
    return(invisible(getLoadedDLLs()[["sdmRust"]][["path"]]))
  }
  dyn.load(normalizePath(path, mustWork = TRUE))
  invisible(path)
}

# Use Matrix/CHOLMOD once for a fill-reducing permutation and the
# symbolic envelope of Q and Q + A'A/sigma^2. Neither numeric factor
# at the fitted parameters is computed by Matrix in the Rust objective.
sdmrust_sparse_pack <- function(A, M, y, X, last = integer(), block_size = NULL) {
  m <- ncol(A)
  lower <- function(z) Matrix::drop0(Matrix::forceSymmetric(z, uplo = "L"))
  mats <- lapply(c(M, list(Matrix::crossprod(A))), lower)
  indicator <- function(z) {
    z@x[] <- 1
    z
  }
  graph <- Reduce(`+`, lapply(mats, indicator))
  graph@x[] <- -1
  diag(graph) <- 0
  diag(graph) <- Matrix::rowSums(abs(graph)) + 1
  graph <- Matrix::drop0(graph)
  order_factor <- function(z) Matrix::Cholesky(z, perm = TRUE, LDL = FALSE, super = FALSE)
  sym <- order_factor(graph)
  perm <- if (length(sym@perm)) sym@perm + 1L else seq_len(m)
  order_cost <- function(ch) sum(as.double(ch@colcount)^2)
  if (!is.null(block_size)) {
    field <- setdiff(seq_len(m), last)
    nt <- length(field) %/% block_size
    best <- order_cost(sym)
    spatial <- order_factor(graph[seq_len(block_size), seq_len(block_size)])
    spatial_order <- if (length(spatial@perm)) spatial@perm + 1L else seq_len(block_size)
    idx <- outer(spatial_order, seq_len(nt) - 1L, function(i, j) i + block_size * j)
    # Check structural cost before choosing generic AMD or time/space blocking.
    candidates <- list(c(setdiff(perm, last), last),
                       c(as.integer(idx), last), c(as.integer(t(idx)), last))
    for (candidate in candidates) {
      gp <- lower(as(graph, "generalMatrix")[candidate, candidate])
      ch <- Matrix::Cholesky(gp, perm = FALSE, LDL = FALSE, super = FALSE)
      cost <- order_cost(ch)
      if (cost < best) {
        best <- cost
        perm <- candidate
        sym <- ch
      }
    }
  }
  L <- Matrix::expand1(sym, "L")
  cp <- L@p
  rows <- L@i
  cols <- rep.int(seq_len(m) - 1L, diff(cp))
  pos <- which(rows != cols)
  pos <- pos[order(rows[pos], cols[pos])]
  rp <- c(0L, cumsum(tabulate(rows[pos] + 1L, nbins = m)))
  pattern <- as.integer(c(cp, rows, rp, cols[pos], pos - 1L))
  key <- as.double(cols) * m + rows
  align <- function(z) {
    zp <- lower(as(z, "generalMatrix")[perm, perm])
    k <- as.double(rep.int(seq_len(m) - 1L, diff(zp@p))) * m + zp@i
    at <- match(k, key)
    if (anyNA(at)) {
      stop("Sparse symbolic factor does not cover the input pattern")
    }
    out <- numeric(length(key))
    out[at] <- zp@x
    out
  }
  nums <- unlist(lapply(mats, align), use.names = FALSE)
  Ap <- A[, perm, drop = FALSE]
  packed <- c(
    nums,
    as.numeric(Matrix::crossprod(Ap, y)),
    as.double(t(as.matrix(Matrix::crossprod(Ap, X)))),
    as.double(t(crossprod(X))),
    drop(crossprod(X, y)),
    sum(y * y)
  )
  list(
    packed = packed,
    pattern = pattern,
    nz = length(rows),
    input_nz = length(graph@x),
    perm = perm
  )
}

# Exported numerical contract: numeric response, model.matrix() design,
# identical row order, and (for spatial Gaussian) the existing sdmTMB mesh.
#' Prepare sdmTMB-compatible inputs for Rust
#' @param formula An R model formula. One univariate smoother is supported for Tweedie.
#' @param data A data frame, without missing model values.
#' @param family A family descriptor. Supported: binomial/logit without fields,
#'   Gaussian/identity with a field, or Tweedie/log with a field.
#' @param mesh An sdmTMBmesh object with the same observation rows.
#' @param spatial Either on or off.
#' @param backend Sparse by default. Dense is a Gaussian test oracle. For Gaussian
#'   models, `laplace` tests the shared general-purpose spatial engine.
#' @param time For a spatiotemporal fit, the name of the numeric year column.
#' @param extra_time Unobserved years to retain in the latent AR(1) sequence.
#' @param spatiotemporal Either `"off"` or `"ar1"` (experimental). AR(1)
#'   requires Tweedie/log and `spatial = "off"`.
#' @return A version-specific numerical data list for [sdmrust_objective()].
#' @export
sdmrust_prepare <- function(
  formula,
  data,
  family = gaussian(),
  mesh = NULL,
  spatial = if (is.null(mesh)) "off" else "on",
  backend = c("sparse", "dense", "laplace"),
  time = NULL,
  extra_time = NULL,
  spatiotemporal = c("off", "ar1")
) {
  backend <- match.arg(backend)
  spatiotemporal <- match.arg(spatiotemporal)
  if (!inherits(formula, "formula") || !is.data.frame(data)) {
    stop("Supply a formula and data frame")
  }
  if (!spatial %in% c("on", "off")) {
    stop("spatial must be on or off")
  }
  if (spatial == "on" && is.null(mesh)) {
    stop("Spatial models require a mesh")
  }
  fam <- family$family
  if (spatiotemporal == "ar1") {
    if (backend == "dense") stop("AR(1) requires a sparse Laplace backend")
    return(sdmrust_prepare_laplace(formula, data, family, mesh, spatial,
                                   time = time, extra_time = extra_time, spatiotemporal = "ar1"))
  }
  if (!is.null(time) || !is.null(extra_time)) stop("Time arguments require spatiotemporal = 'ar1'")
  if (fam == "tweedie") {
    return(sdmrust_prepare_tweedie(formula, data, family, mesh, spatial))
  }
  if (
    !(fam == "binomial" && family$link == "logit" && spatial == "off") &&
      !(fam == "gaussian" && family$link == "identity" && spatial == "on")
  ) {
    stop(
      "Supported: Bernoulli/logit without fields; Gaussian/identity or Tweedie/log with an isotropic spatial field"
    )
  }
  if (backend == "laplace") {
    if (fam != "gaussian") stop("Use the Laplace backend for a spatial Gaussian model")
    return(sdmrust_prepare_laplace(formula, data, family, mesh, spatial))
  }
  mf <- model.frame(formula, data, na.action = na.fail)
  if (!is.null(model.offset(mf))) {
    stop("Offsets are outside the prototype contract")
  }
  X <- model.matrix(attr(mf, "terms"), mf)
  y <- model.response(mf)
  if (!is.numeric(y) || !is.null(dim(y)) || !all(is.finite(c(X, y)))) {
    stop("Finite numeric vector response and design required")
  }
  n <- length(y)
  p <- ncol(X)
  if (!n || !p || qr(X)$rank < p) {
    stop("A nonempty full-rank design is required")
  }
  if (fam == "binomial" && any(!y %in% c(0, 1))) {
    stop("Only unweighted Bernoulli 0/1 responses are supported")
  }
  base <- list(
    y = y,
    X = X,
    n = n,
    p = p,
    family = fam,
    backend = backend,
    terms = terms(mf),
    contrasts = attr(X, "contrasts"),
    xlevels = .getXlevels(terms(mf), mf)
  )
  if (spatial == "off") {
    base$packed <- as.double(t(X))
    base$m <- 0L
  } else {
    if (p > 8L) {
      stop("Spatial prototype supports at most eight design columns")
    }
    xy <- as.matrix(data[, mesh$xy_cols, drop = FALSE])
    if (
      nrow(xy) != n || !identical(unname(xy), unname(as.matrix(mesh$loc_xy)))
    ) {
      stop(
        "Mesh observation coordinates must match data rows exactly; rebuild mesh after subsetting or reordering"
      )
    }
    A <- if (backend == "dense") as.matrix(mesh$A_st) else mesh$A_st
    if (nrow(A) != n) {
      stop("Mesh projector rows must match data")
    }
    fem <- mesh$spde
    m <- ncol(A)
    M <- list(fem$c0, fem$g1, fem$g2)
    if (backend == "dense") {
      if (m > 4096L) {
        stop("Dense reference backend limited to 4096 vertices")
      }
      M <- lapply(M, as.matrix)
      pack <- function(z) as.double(t(as.matrix(z)))
      base$packed <- c(
        unlist(lapply(M, pack), use.names = FALSE),
        pack(crossprod(A)),
        drop(crossprod(A, y)),
        pack(crossprod(A, X)),
        pack(crossprod(X)),
        drop(crossprod(X, y)),
        sum(y * y)
      )
    } else {
      base <- c(base, sdmrust_sparse_pack(A, M, y, X))
    }
    base$m <- m
    base$A <- A
    base$M <- M
  }
  class(base) <- "sdmrust_data"
  base
}

#' Construct a Rust marginal likelihood and gradient
#' @param prepared A list returned by [sdmrust_prepare()].
#' @param newton_solver Newton linear solver. The experimental `supernodal` option uses
#'   CHOLMOD for stationary Tweedie AR(1) steps. The default is `rust`.
#' @return A list containing fn, gr, evaluate and prepared. Tweedie
#'   (and Gaussian with `backend = 'laplace'`) include diagnostics returning
#'   the conditional score, iteration count and mode.
#' @export
sdmrust_objective <- function(prepared, newton_solver = c("rust", "supernodal")) {
  newton_solver <- match.arg(newton_solver)
  if (newton_solver == "supernodal" && !isTRUE(prepared$ar1)) {
    stop("Supernodal Newton steps require stationary Tweedie AR(1) data")
  }
  d <- prepared
  stopifnot(inherits(d, "sdmrust_data"))
  if (d$family == "tweedie" || identical(d$backend, "laplace")) {
    return(sdmrust_laplace_objective(d, newton_solver = newton_solver))
  }
  k <- d$p + if (d$family == "gaussian") 3L else 0L
  evaluate <- function(theta) {
    if (!is.numeric(theta) || length(theta) != k || any(!is.finite(theta))) {
      stop("Invalid parameter vector")
    }
    if (d$family == "binomial") {
      z <- .sdmrust_C(
        "sdm_binomial",
        x = d$packed,
        y = as.double(d$y),
        n = as.integer(d$n),
        p = as.integer(d$p),
        theta = as.double(theta),
        out = double(k + 1L),
        status = integer(1)
      )
    } else if (identical(d$backend, "sparse")) {
      z <- .sdmrust_C(
        "sdm_spatial_sparse",
        data = d$packed,
        len = as.integer(length(d$packed)),
        pattern = d$pattern,
        pattern_len = as.integer(length(d$pattern)),
        nz = as.integer(d$nz),
        n = as.integer(d$n),
        m = as.integer(d$m),
        p = as.integer(d$p),
        theta = as.double(theta),
        out = double(k + 1L),
        status = integer(1)
      )
    } else {
      z <- .sdmrust_C(
        "sdm_spatial",
        data = d$packed,
        len = as.integer(length(d$packed)),
        n = as.integer(d$n),
        m = as.integer(d$m),
        p = as.integer(d$p),
        theta = as.double(theta),
        out = double(k + 1L),
        status = integer(1)
      )
    }
    if (z$status != 0L || any(!is.finite(z$out))) {
      stop("Native objective failed: nonfinite result or invalid dimensions")
    }
    z$out
  }
  # Cache exactly one parameter vector: nlminb requests fn then gr at the same point.
  last <- NULL
  value <- NULL
  cached <- function(theta) {
    if (!identical(as.double(theta), last)) {
      value <<- evaluate(theta)
      last <<- as.double(theta)
    }
    value
  }
  list(
    fn = function(theta) cached(theta)[1L],
    gr = function(theta) cached(theta)[-1L],
    evaluate = evaluate,
    prepared = d
  )
}

#' Fit a spatial model with the Rust backend
#'
#' Follows the formula, data, family and mesh conventions of sdmTMB.
#' Supports Bernoulli regression and Gaussian or Tweedie spatial models.
#' Tweedie models can include one univariate penalized smoother.
#' Spatial models use isotropic Matérn SPDE precision matrices.
#' Maximum likelihood uses exact Gaussian integration or a Tweedie Laplace
#' approximation, with a checked conditional mode and differentiated log determinant.
#' Unsupported families and structures raise an error.
#' @inheritParams sdmrust_prepare
#' @inheritParams sdmrust_objective
#' @param start Optional outer-parameter starting vector in the Rust ordering.
#'   For spatial and AR(1) Tweedie fits the automatic start sets the Matérn range
#'   to the mean coordinate standard deviation and the spatial field SD to one.
#'   For AR(1), this SD describes the stationary field.
#' @return An sdmRust object containing coefficients, optimizer details, Hessian,
#'   checked maximum gradient and prepared objective.
#' @seealso [sdmTMB::sdmTMB()], [predict.sdmRust()], [benchmark_comparison()]
#' @examples
#' d <- sdmTMB::pcod_2011
#' fit <- sdmRust(present ~ poly(log(depth)), data = d,
#'                family = binomial(), spatial = "off")
#' head(predict(fit))
#' @export
sdmRust <- function(
  formula,
  data,
  family = gaussian(),
  mesh = NULL,
  spatial = if (is.null(mesh)) "off" else "on",
  start = NULL,
  backend = c("sparse", "dense", "laplace"),
  time = NULL,
  extra_time = NULL,
  spatiotemporal = c("off", "ar1"),
  newton_solver = c("rust", "supernodal")
) {
  d <- sdmrust_prepare(formula, data, family, mesh, spatial, match.arg(backend),
                       time, extra_time, match.arg(spatiotemporal))
  obj <- sdmrust_objective(d, match.arg(newton_solver))
  if (is.null(start)) {
    start <- if (d$family == "tweedie") d$start else rep(0, d$p)
    if (d$family == "tweedie") {
      # Start the Matérn range at the mean coordinate SD and the field SD at one.
      distance <- mean(apply(mesh$loc_xy, 2L, sd))
      if (is.finite(distance) && distance > 0) {
        log_kappa <- log(sqrt(8)) - log(distance)
        start[d$p + c(2L, 3L)] <- c(log_kappa, -log_kappa - log(sqrt(4 * pi)))
      }
    }
    if (d$family == "gaussian") {
      start <- c(qr.solve(d$X, d$y), log(sd(d$y) / 2), log(sqrt(8) / 30), 0)
    }
  }
  opt <- sdmrust_optimize(
    obj,
    start,
    if (is.null(d$lower)) -Inf else d$lower,
    if (is.null(d$upper)) Inf else d$upper
  )
  H <- optimHess(opt$par, obj$fn, obj$gr)
  grad <- max(abs(obj$gr(opt$par)))
  pd <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values) > 0
  if (opt$convergence != 0L || grad >= 1e-4 || !pd) {
    stop("Fit failed convergence, score, or positive-definite Hessian check")
  }
  structure(
    list(
      model = opt,
      objective = obj,
      coefficients = setNames(opt$par[seq_len(d$p)], colnames(d$X)),
      max_gradient = grad,
      rho = if (isTRUE(d$ar1)) 2 * plogis(opt$par[d$p + 5L]) - 1 else NULL,
      hessian = H,
      pos_def_hessian = pd
    ),
    class = "sdmRust"
  )
}

#' Predict from a fitted Rust model
#' @param object A fitted sdmRust object.
#' @param newdata Optional data frame; currently available for Bernoulli fits only.
#' @param ... Reserved for compatibility.
#' @return Response-scale probabilities or conditional fitted means. A Gaussian
#'   transformed response remains on its transformed scale. Prediction standard
#'   errors and new-location spatial predictions are pending.
#' @export
predict.sdmRust <- function(object, newdata = NULL, ...) {
  d <- object$objective$prepared
  theta <- object$model$par
  X <- if (is.null(newdata)) {
    d$X
  } else {
    model.matrix(
      delete.response(d$terms),
      newdata,
      contrasts.arg = d$contrasts,
      xlev = d$xlevels
    )
  }
  if (!identical(colnames(X), colnames(d$X))) {
    stop("Prediction design columns differ from training")
  }
  eta <- drop(X %*% object$coefficients)
  if (d$family == "binomial") {
    return(plogis(eta))
  }
  if (d$family == "tweedie" || identical(d$backend, "laplace")) {
    if (!is.null(newdata)) {
      stop("Laplace new-location prediction is not implemented")
    }
    k <- length(theta)
    z <- object$objective$diagnostics(theta)
    u <- z[-seq_len(k + 3L)]
    original <- numeric(d$m)
    original[d$perm] <- u
    eta <- eta + as.numeric(d$B %*% original)
    return(if (d$family == "tweedie") exp(eta) else eta)
  }
  if (!is.null(newdata)) {
    stop(
      "Spatial newdata prediction requires a new mesh projector; this prototype returns training predictions only"
    )
  }
  k2 <- exp(2 * theta[d$p + 2L])
  tau2 <- exp(2 * theta[d$p + 3L])
  ss <- exp(2 * theta[d$p + 1L])
  Q <- tau2 * (k2 * k2 * d$M[[1]] + 2 * k2 * d$M[[2]] + d$M[[3]])
  if (identical(d$backend, "sparse")) {
    H <- Q + Matrix::crossprod(d$A) / ss
    u <- Matrix::solve(H, Matrix::crossprod(d$A, d$y - eta) / ss)
  } else {
    H <- Q + crossprod(d$A) / ss
    u <- solve(H, crossprod(d$A, d$y - eta) / ss)
  }
  eta + as.numeric(d$A %*% u)
}
