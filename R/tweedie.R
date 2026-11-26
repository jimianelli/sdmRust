# Reuse the pinned upstream formula/mesh/smoother preparation. The returned
# Rust objective never calls RTMB/TMB; all density, modes, factors and derivatives
# are native Rust. The reference object is available only to the benchmark.
sdmrust_prepare_tweedie <- function(
  formula,
  data,
  family,
  mesh,
  spatial,
  reference = NULL
) {
  sdmrust_prepare_laplace(formula, data, family, mesh, spatial, reference)
}

sdmrust_prepare_laplace <- function(
  formula,
  data,
  family,
  mesh,
  spatial,
  reference = NULL,
  time = NULL,
  extra_time = NULL,
  spatiotemporal = "off"
) {
  tw <- identical(family$family, 'tweedie')
  gauss <- identical(family$family, 'gaussian')
  ar1 <- identical(spatiotemporal, "ar1")
  if (
    !spatiotemporal %in% c("off", "ar1") ||
      (ar1 && (!tw || spatial != "off" || is.null(time) || length(time) != 1L))
  ) {
    stop(
      "The AR(1) prototype requires Tweedie/log, a time column, and spatial = 'off'"
    )
  }
  expected <- if (tw) 'log' else 'identity'
  if (
    (!tw && !gauss) ||
      family$link != expected ||
      (!ar1 && spatial != 'on') ||
      is.null(mesh)
  ) {
    stop(
      'Laplace prototype requires Gaussian/identity or Tweedie/log and one spatial field'
    )
  }
  extra <- (if (tw) 4L else 3L) + as.integer(ar1)
  if (anyNA(data)) {
    stop('Missing values must be resolved before mesh preparation')
  }
  xy <- as.matrix(data[, mesh$xy_cols, drop = FALSE])
  if (!identical(unname(xy), unname(as.matrix(mesh$loc_xy)))) {
    stop('Mesh and data row order differ')
  }
  if (is.null(reference)) {
    reference <- sdmTMB::sdmTMB(
      formula,
      data = data,
      family = family,
      mesh = mesh,
      spatial = spatial,
      time = time,
      extra_time = extra_time,
      spatiotemporal = spatiotemporal,
      do_fit = FALSE
    )
  }
  r <- reference
  td <- r$tmb_data
  if (
    any(td$offset_i != 0) ||
      any(td$weights_i != 1) ||
      length(r$tmb_params$bs) > 1 ||
      length(td$Zs) > 1 ||
      any(r$spatiotemporal != spatiotemporal) ||
      (ar1 &&
        !setequal(
          r$tmb_random,
          c('epsilon_st', if (length(td$Zs)) 'b_smooth')
        )) ||
      !identical(r$family$family, family$family)
  ) {
    stop('Unsupported Laplace preparation features')
  }
  y <- as.numeric(td$y_i)
  if (any(!is.finite(y)) || (tw && any(y < 0))) {
    stop('Responses must be finite and, for Tweedie, nonnegative')
  }
  X <- td$X_ij[[1]]
  if (ncol(td$Xs)) {
    X <- cbind(X, td$Xs)
  }
  n <- nrow(X)
  p <- ncol(X)
  ns <- length(td$Zs)
  if (!n || !p || qr(X)$rank != p) {
    stop('A nonempty full-rank design is required')
  }
  if (p + extra + ns > 16L) {
    stop('Laplace prototype supports at most 16 outer parameters')
  }
  if (gauss && ns) {
    stop('Gaussian Laplace prototype does not yet expose smoothers')
  }
  A <- mesh$A_st
  vertices <- ncol(A)
  nt <- if (ar1) nrow(r$time_lu) else 1L
  if (ar1) {
    years <- r$time_lu$time_from_data
    if (
      !is.numeric(years) ||
        nt < 2L ||
        any(diff(years) != 1) ||
        any(td$year_i < 0L | td$year_i >= nt)
    ) {
      stop(
        "AR(1) requires consecutive numeric years; use extra_time for survey gaps"
      )
    }
    # The projector rows are unchanged; columns select their exact time block.
    a <- as(Matrix::drop0(A), "TsparseMatrix")
    A <- Matrix::sparseMatrix(
      i = a@i + 1L,
      j = a@j + 1L + vertices * td$year_i[a@i + 1L],
      x = a@x,
      dims = c(n, vertices * nt)
    )
  }
  mf <- ncol(A)
  Z <- if (ns) {
    Matrix::Matrix(td$Zs[[1]], sparse = TRUE)
  } else {
    Matrix::Matrix(0, n, 0, sparse = TRUE)
  }
  B <- cbind(A, Z)
  s <- ncol(Z)
  m <- ncol(B)
  M <- list(mesh$spde$c0, mesh$spde$g1, mesh$spde$g2)
  prior <- NULL
  if (ar1) {
    # A separate symbolic factor for a single year's spatial precision.
    sp <- sdmrust_sparse_pack(
      Matrix::Diagonal(vertices),
      M,
      numeric(vertices),
      matrix(1, vertices, 1L)
    )
    prior <- list(
      pattern = sp$pattern,
      fem = sp$packed[seq_len(3L * sp$nz)],
      nz = sp$nz
    )
    # Unit entries on each temporal band expose the structural union.
    # Rust attaches the fitted AR coefficient to each corresponding slot.
    temporal <- Matrix::bandSparse(nt, k = -1L:1L)
    M <- lapply(M, function(g) Matrix::kronecker(temporal, g))
  }
  # The smoother diagonal is included in M0 only for symbolic discovery;
  # its actual numeric precision comes from exp(-2 log smooth SD).
  MM <- lapply(seq_along(M), function(j) {
    Matrix::bdiag(
      M[[j]],
      if (j == 1) {
        Matrix::Diagonal(s)
      } else {
        Matrix::Matrix(0, s, s, sparse = TRUE)
      }
    )
  })
  pack <- sdmrust_sparse_pack(
    B,
    MM,
    y,
    X,
    last = if (ar1 && s) mf + seq_len(s) else integer(),
    block_size = if (ar1) vertices else NULL
  )
  nz <- pack$nz
  perm <- pack$perm
  cp <- pack$pattern[seq_len(m + 1L)]
  rows <- pack$pattern[m + 1L + seq_len(nz)]
  cols <- rep.int(seq_len(m) - 1L, diff(cp))
  key <- as.double(cols) * m + rows
  group <- rep(-1L, nz)
  if (ar1) {
    yr_i <- (perm[rows + 1L] - 1L) %/% vertices
    yr_j <- (perm[cols + 1L] - 1L) %/% vertices
    group[yr_i != yr_j] <- -3L
    group[yr_i == yr_j & yr_i > 0L & yr_i < nt - 1L] <- -2L
  }
  diag_smooth <- which(rows == cols & perm[rows + 1L] > mf)
  group[diag_smooth] <- 0L
  q <- pack$packed[seq_len(3 * nz)]
  # Clear artificial symbolic smoother diagonal; group supplies actual precision.
  for (j in 0:2) {
    q[j * nz + diag_smooth] <- 0
  }
  Br <- as(B[, perm, drop = FALSE], 'RsparseMatrix')
  bp <- Br@p
  bi <- Br@j
  bv <- Br@x
  counts <- diff(bp)
  nh <- sum(counts * (counts + 1) / 2)
  oi <- hi <- integer(nh)
  hv <- keys <- numeric(nh)
  at <- 0L
  for (i in seq_len(n)) {
    if (counts[i] == 0L) {
      next
    }
    kk <- seq.int(bp[i] + 1L, bp[i + 1L])
    ids <- bi[kk]
    vals <- bv[kk]
    ij <- which(
      lower.tri(matrix(0, length(ids), length(ids)), diag = TRUE),
      arr.ind = TRUE
    )
    ii <- pmax(ids[ij[, 1]], ids[ij[, 2]])
    jj <- pmin(ids[ij[, 1]], ids[ij[, 2]])
    where <- at + seq_along(ii)
    at <- at + length(ii)
    oi[where] <- i - 1L
    keys[where] <- as.double(jj) * m + ii
    hv[where] <- vals[ij[, 1]] * vals[ij[, 2]]
  }
  hi <- match(keys, key) - 1L
  if (anyNA(hi)) {
    stop('Symbolic envelope does not cover the latent Hessian')
  }
  idx <- as.integer(c(pack$pattern, bp, bi, oi, hi, group))
  nums <- as.double(c(q, bv, hv, as.double(t(X)), y))
  dims <- as.integer(c(
    n,
    m,
    p,
    ns,
    nz,
    length(bv),
    nh,
    length(idx),
    length(nums)
  ))
  ord <- unlist(lapply(
    c(
      'b_j',
      'bs',
      'ln_phi',
      'ln_kappa',
      if (ar1) 'ln_tau_E' else 'ln_tau_O',
      'thetaf',
      if (ar1) 'ar1_phi',
      'ln_smooth_sigma'
    ),
    function(n) which(names(r$tmb_obj$par) == n)
  ))
  if (length(ord) != p + extra + ns) {
    stop('Unexpected upstream parameter map')
  }
  structure(
    list(
      family = family$family,
      backend = if (tw) 'sparse' else 'laplace',
      y = y,
      X = X,
      n = n,
      p = p,
      m = m,
      ns = ns,
      dims = dims,
      idx = idx,
      packed = nums,
      perm = perm,
      B = B,
      nz = nz,
      field_vertices = vertices,
      ar1 = ar1,
      index_grid = if (ar1 && p == 1L && ns == 0L &&
          identical(colnames(X), "(Intercept)")) {
        list(mesh = mesh$mesh, xy = mesh$xy_cols, time = time, years = years)
      },
      n_time = nt,
      spatial_prior = prior,
      start = unname(r$tmb_obj$par[ord]),
      lower = r$lower[ord],
      upper = r$upper[ord],
      upstream_order = ord,
      formula = formula,
      terms = r$terms,
      contrasts = r$contrasts
    ),
    class = 'sdmrust_data'
  )
}

# The packed Rust Hessian contains all Cholesky fill entries. Give CHOLMOD
# just the structural prior and observation entries, in that same ordering.
sdmrust_super_workspace <- function(d) {
  nz <- d$nz
  slots <- seq_len(nz)
  cp <- d$idx[seq_len(d$m + 1L)]
  rows <- d$idx[d$m + 1L + slots]
  packed_pattern <- 3 * nz + 2
  after_design <- packed_pattern + d$n + 1 + d$dims[6L]
  nh <- d$dims[7L]
  keep <- d$packed[slots] != 0 | d$packed[nz + slots] != 0 |
    d$packed[2 * nz + slots] != 0
  keep[cp[seq_len(d$m)] + 1L] <- TRUE
  keep[d$idx[after_design + nh + seq_len(nh)] + 1L] <- TRUE
  slots <- which(keep)
  counts <- diff(c(0L, cumsum(keep))[as.double(cp) + 1])
  graph <- list(as.integer(c(0, cumsum(counts))), rows[slots], slots - 1L, nz)
  loadNamespace("Matrix")
  .Call("sdm_super_prepare", graph, PACKAGE = "sdmRust")
}

sdmrust_laplace_objective <- function(
  d,
  warm = TRUE,
  structured = TRUE,
  reverse = TRUE,
  newton_solver = "rust",
  direct = newton_solver == "supernodal" ||
    (isTRUE(d$ar1) && !is.null(d$spatial_prior) && is.loaded("sdm_ar1_eval", PACKAGE = "sdmRust"))
) {
  seed <- NULL
  profile <- NULL
  tw <- identical(d$family, 'tweedie')
  ar1 <- isTRUE(d$ar1)
  k <- d$p + (if (tw) 4L else 3L) + d$ns + as.integer(ar1)
  sp <- d$spatial_prior
  optimized <- ar1 && !is.null(sp)
  stopifnot(
    length(d$dims) == 9L,
    length(d$idx) == d$dims[8L],
    length(d$packed) == d$dims[9L],
    all(d$dims[1:4] == c(d$n, d$m, d$p, d$ns))
  )
  if (optimized) {
    stopifnot(
      length(sp$nz) == 1L,
      length(d$field_vertices) == 1L,
      length(d$n_time) == 1L,
      sp$nz >= d$field_vertices,
      length(sp$pattern) == 3 * sp$nz + 2,
      is.integer(sp$pattern),
      length(sp$fem) == 3 * sp$nz,
      is.double(sp$fem)
    )
  }
  workspace <- if (newton_solver == "supernodal") {
    if (!optimized) stop("Supernodal Newton steps require prepared stationary Tweedie AR(1) data")
    sdmrust_super_workspace(d)
  }
  symbol <- if (optimized) {
    'sdm_ar1_fast'
  } else if (ar1) {
    'sdm_tweedie_ar1'
  } else if (tw) {
    'sdm_tweedie'
  } else {
    'sdm_gaussian_laplace'
  }
  evaluate <- function(theta) {
    if (length(theta) != k || !is.numeric(theta) || any(!is.finite(theta))) {
      stop('Invalid Laplace parameter vector')
    }
    args <- list(
      dims = d$dims,
      idx = d$idx,
      nums = d$packed,
      theta = as.double(theta),
      out = double(1 + k + 2 + d$m),
      status = integer(1)
    )
    if (optimized) {
      args <- c(
        args,
        list(
          control = as.integer(c(
            d$field_vertices,
            d$n_time,
            sp$nz,
            warm && !is.null(seed),
            structured,
            reverse
          )),
          sp_idx = sp$pattern,
          sp_fem = sp$fem,
          initial = if (warm && !is.null(seed)) seed else 0.,
          profile = double(9)
        )
      )
    }
    z <- if (!direct) {
      do.call(.sdmrust_C, c(list(symbol), args))
    } else {
      .Call("sdm_ar1_eval", workspace, args, PACKAGE = "sdmRust")
    }
    if (z$status != 0 || any(!is.finite(z$out))) {
      stop('Laplace mode, density evaluation or sparse factorization failed')
    }
    if (optimized) {
      if (warm) {
        seed <<- z$out[-seq_len(k + 3L)]
      }
      profile <<- setNames(
        z$profile,
        c(
          "mode_assembly",
          "mode_factor",
          "mode_solve_search",
          "partial_assembly",
          "mode_sensitivities",
          "total_assembly",
          "normalizer",
          "prior_logdet",
          "posterior_logdet"
        )
      )
    }
    c(
      z$out[seq_len(k + 1L)],
      inner_score = z$out[k + 2L],
      inner_iterations = z$out[k + 3L],
      z$out[-seq_len(k + 3L)]
    )
  }
  last <- value <- NULL
  cached <- function(t) {
    if (!identical(as.double(t), last)) {
      value <<- evaluate(t)
      last <<- as.double(t)
    }
    value
  }
  list(
    fn = function(t) unname(cached(t)[1L]),
    gr = function(t) unname(cached(t)[1L + seq_len(k)]),
    evaluate = function(t) unname(evaluate(t)[seq_len(k + 1L)]),
    diagnostics = evaluate,
    mode = function(t) unname(utils::tail(cached(t), d$m)),
    profile = function() profile,
    prepared = d
  )
}
