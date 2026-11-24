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
  if (family$link != 'log' || spatial != 'on' || is.null(mesh)) {
    stop('Tweedie currently requires log link and one spatial field')
  }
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
      spatial = 'on',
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
      any(r$spatiotemporal != 'off') ||
      !identical(r$family$family, family$family)
  ) {
    stop('Unsupported Tweedie preparation features')
  }
  y <- as.numeric(td$y_i)
  if (any(!is.finite(y)) || any(y < 0)) {
    stop('Tweedie requires nonnegative finite responses')
  }
  X <- td$X_ij[[1]]
  if (ncol(td$Xs)) {
    X <- cbind(X, td$Xs)
  }
  n <- nrow(X)
  p <- ncol(X)
  ns <- length(td$Zs)
  if (p + 4L + ns > 16L) {
    stop('Tweedie prototype supports at most 16 outer parameters')
  }
  A <- mesh$A_st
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
  pack <- sdmrust_sparse_pack(B, MM, y, X)
  nz <- pack$nz
  perm <- pack$perm
  cp <- pack$pattern[seq_len(m + 1L)]
  rows <- pack$pattern[m + 1L + seq_len(nz)]
  cols <- rep.int(seq_len(m) - 1L, diff(cp))
  key <- as.double(cols) * m + rows
  group <- rep(-1L, nz)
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
  hv <- numeric(nh)
  at <- 0L
  for (i in seq_len(n)) {
    kk <- seq.int(bp[i] + 1L, bp[i + 1L])
    ids <- bi[kk]
    vals <- bv[kk]
    ij <- which(
      lower.tri(matrix(0, length(ids), length(ids)), diag = TRUE),
      arr.ind = TRUE
    )
    ii <- pmax(ids[ij[, 1]], ids[ij[, 2]])
    jj <- pmin(ids[ij[, 1]], ids[ij[, 2]])
    slots <- match(as.double(jj) * m + ii, key) - 1L
    if (anyNA(slots)) {
      stop('Symbolic envelope does not cover Tweedie Hessian')
    }
    where <- at + seq_along(slots)
    at <- at + length(slots)
    oi[where] <- i - 1L
    hi[where] <- slots
    hv[where] <- vals[ij[, 1]] * vals[ij[, 2]]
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
      'ln_tau_O',
      'thetaf',
      'ln_smooth_sigma'
    ),
    function(n) which(names(r$tmb_obj$par) == n)
  ))
  if (length(ord) != p + 4 + ns) {
    stop('Unexpected upstream parameter map')
  }
  structure(
    list(
      family = 'tweedie',
      backend = 'sparse',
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
      field_vertices = mf,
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

sdmrust_tweedie_objective <- function(d) {
  k <- d$p + 4L + d$ns
  evaluate <- function(theta) {
    if (length(theta) != k || !is.numeric(theta) || any(!is.finite(theta))) {
      stop('Invalid Tweedie parameter vector')
    }
    z <- .sdmrust_C(
      'sdm_tweedie',
      dims = d$dims,
      idx = d$idx,
      nums = d$packed,
      theta = as.double(theta),
      out = double(1 + k + 2 + d$m),
      status = integer(1)
    )
    if (z$status != 0 || any(!is.finite(z$out))) {
      stop('Tweedie mode, density series or sparse factorization failed')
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
    evaluate = function(t) evaluate(t)[seq_len(k + 1L)],
    diagnostics = evaluate,
    prepared = d
  )
}
