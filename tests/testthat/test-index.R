test_that("annual delta SEs and epsilon totals agree with dense finite differences", {
  d <- subset(sdmTMB::pcod, year %in% 2003:2004)
  d$year[d$year == 2004] <- 2005
  years <- 2003:2005
  knots <- expand.grid(X = seq(min(d$X) - 1, max(d$X) + 1, length.out = 5),
    Y = seq(min(d$Y) - 1, max(d$Y) + 1, length.out = 5))
  tri <- fmesher::fm_rcdt_2d_inla(loc = as.matrix(knots), refine = list(), extend = list())
  mesh <- make_mesh(d, c("X", "Y"), mesh = tri)
  p <- sdmrust_prepare(density ~ 1, d, tweedie(), mesh, spatial = "off",
    time = "year", extra_time = years, spatiotemporal = "ar1")
  obj <- sdmrust_objective(p)
  theta <- c(0, 0, log(0.04), -log(sqrt(4 * pi) * 0.04), 0, 0.3)
  fit <- structure(list(objective = obj, model = list(par = theta),
    hessian = diag(seq_along(theta))), class = "sdmRust")
  grid <- d[rep(1:4, times = 3), c("X", "Y", "year")]
  grid$year <- rep(years, each = 4)
  area <- rep(c(0.2, 0.5, 1, 2), 3)
  A <- as.matrix(fmesher::fm_basis(mesh$mesh, loc = as.matrix(grid[1:4, c("X", "Y")])))
  P <- kronecker(diag(3), A)[, p$perm]
  B <- as.matrix(p$B[, p$perm])
  totals <- function(t) {
    rowSums(matrix(area * exp(drop(t[1] + P %*% obj$mode(t))), nrow = 3, byrow = TRUE))
  }
  step <- 1e-5
  G <- vapply(seq_along(theta), function(j) {
    h <- diag(6)[j, ] * step
    (totals(theta + h) - totals(theta - h)) / (2 * step)
  }, numeric(3))
  u <- obj$mode(theta)
  k <- exp(theta[3])
  fem <- mesh$spde
  Qs <- as.matrix(exp(2 * theta[4]) * (k^4 * fem$c0 + 2*k^2 * fem$g1 + fem$g2))
  rho <- 2 * plogis(theta[6]) - 1
  Qt <- solve(rho ^ abs(outer(1:3, 1:3, "-")))
  Q <- kronecker(Qt, Qs)[p$perm, p$perm]
  H <- function(v) {
    mu <- exp(drop(theta[1] + B %*% v))
    # At power 1.5 and dispersion one, this is the observation curvature.
    Q + crossprod(B, B * (0.5 * (sqrt(mu) + p$y / sqrt(mu))))
  }
  cov_u <- solve(H(u))
  value <- area * exp(drop(theta[1] + P %*% u))
  ans <- sdmrust_index(fit, grid, area)
  expect_equal(ans$plugin, totals(theta), tolerance = 1e-8)
  for (i in seq_along(years)) {
    idx <- grid$year == years[i]
    Pi <- P[idx, , drop = FALSE]
    du <- drop(crossprod(Pi, value[idx]))
    direction <- -drop(cov_u %*% du)
    index_hessian <- crossprod(Pi, Pi * value[idx])
    ld <- function(eps) {
      as.numeric(determinant(H(u + eps * direction) + eps * index_hessian, logarithm = TRUE)$modulus)
    }
    corrected <- sum(value[idx]) + (ld(step) - ld(-step)) / (4 * step)
    expect_equal(ans$estimate[i], corrected, tolerance = 1e-6)
    variance <- sum(du * (cov_u %*% du)) + sum(G[i, ]^2 / seq_along(theta))
    expect_equal(ans$se[i], sqrt(variance), tolerance = 1e-5)
  }
  sub <- c(12:9, 4:1)
  plain <- sdmrust_index(fit, grid[sub, ], 2 * area[sub], bias_correct = FALSE)
  expect_equal(plain$year, c(2003, 2005))
  expect_equal(plain$estimate, 2 * ans$plugin[c(1, 3)])
  expect_equal(plain$se, 2 * ans$se[c(1, 3)])
  expect_error(sdmrust_index(fit, grid, -1), "nonnegative weights")
  expect_error(sdmrust_index(fit, transform(grid, X = 1e8), area), "outside the mesh")
})
