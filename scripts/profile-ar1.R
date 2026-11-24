# Run in a separate process after benchmark-ar1.R, with a release Rust build.
library(sdmTMB)
for (f in c("tweedie", "native", "bridge", "optimize")) {
  source(file.path("R", paste0(f, ".R")))
}
sdmrust_load()
out <- "results/ar1-speed"
stopifnot(file.exists(file.path(out, "status.txt")))
data <- pcod
mesh <- make_mesh(data, c("X", "Y"), cutoff = 10)
p <- sdmrust_prepare_laplace(
  density ~ s(depth, k = 5),
  data,
  tweedie(),
  mesh,
  "off",
  time = "year",
  extra_time = 2003:2017,
  spatiotemporal = "ar1"
)
tab <- read.csv(file.path(out, "parameters.csv"))
t0 <- tab$sdmTMB
pts <- list(
  fit = t0,
  nearby = t0 + 0.01,
  negative = replace(t0, tab$parameter == "ar1_phi", qlogis(0.325))
)
variants <- list(
  original = c(FALSE, FALSE, FALSE),
  warm_only = c(TRUE, FALSE, FALSE),
  warm_prior = c(TRUE, TRUE, FALSE),
  all = c(TRUE, TRUE, TRUE)
)
# Compare each variant with the old six-argument ABI (also serves old saved data).
previous <- p
previous$spatial_prior <- NULL
original <- sdmrust_objective(previous)
ref <- lapply(pts, original$diagnostics)
records <- list()
for (trial in 1:3) {
  for (name in if (trial %% 2) names(variants) else rev(names(variants))) {
    flags <- variants[[name]]
    obj <- sdmrust_laplace_objective(p, flags[1], flags[2], flags[3])
    order <- if (trial %% 2) names(pts) else rev(names(pts))
    for (point in order) {
      sec <- system.time(z <- obj$diagnostics(pts[[point]]), gcFirst = FALSE)[[
        'elapsed'
      ]]
      delta <- unname(z - ref[[point]])
      k <- length(t0)
      values <- c(
        objective_abs = abs(delta[1]),
        grad_abs = max(abs(delta[1 + seq_len(k)])),
        mode_abs = max(abs(delta[-seq_len(k + 3)]))
      )
      stopifnot(
        values[1] < 1e-6,
        values[2] < 1e-5,
        values[3] < 1e-7,
        z['inner_score'] < 1e-9
      )
      records[[length(records) + 1L]] <- data.frame(
        variant = name,
        trial,
        point,
        inner_steps = unname(z['inner_iterations']),
        seconds = sec,
        as.list(obj$profile()),
        as.list(values)
      )
    }
  }
}
profile <- do.call(rbind, records)
write.csv(profile, file.path(out, "component-profile.csv"), row.names = FALSE)
print(aggregate(
  cbind(
    seconds,
    inner_steps,
    mode_factor,
    prior_logdet,
    posterior_logdet
  ) ~ variant,
  profile,
  median
))

# Compare two numeric CHOLMOD kernels on the fitted Hessian. Freeze the Rust
# permutation and symbolic ordering, and verify determinants and solve residuals.
z <- ref$fit
u <- numeric(p$m)
u[p$perm] <- z[-seq_len(length(t0) + 3L)]
beta <- t0[seq_len(p$p)]
eta <- as.numeric(p$X %*% beta + p$B %*% u)
rho <- 2 * plogis(t0[tab$parameter == "ar1_phi"]) - 1
pow <- 1 + plogis(t0[tab$parameter == "thetaf"])
phi <- exp(t0[tab$parameter == "ln_phi"])
k2 <- exp(2 * t0[tab$parameter == "ln_kappa"])
tau2 <- exp(2 * t0[tab$parameter == "ln_tau_E"])
fem <- mesh$spde
Qs <- tau2 * (k2^2 * fem$c0 + 2 * k2 * fem$g1 + fem$g2)
nt <- p$n_time
Qt <- Matrix::bandSparse(
  nt,
  k = -1:1,
  diagonals = list(
    rep(-rho, nt - 1),
    c(1, rep(1 + rho^2, nt - 2), 1),
    rep(-rho, nt - 1)
  )
) /
  (1 - rho^2)
Q <- Matrix::bdiag(
  Matrix::kronecker(Qt, Qs),
  Matrix::Diagonal(
    length(u) - nt * p$field_vertices,
    exp(-2 * t0[tab$parameter == "ln_smooth_sigma"])
  )
)
w <- ((2 - pow) *
  exp((2 - pow) * eta) +
  (pow - 1) * p$y * exp((1 - pow) * eta)) /
  phi
H <- Matrix::forceSymmetric((Q +
  Matrix::crossprod(p$B, Matrix::Diagonal(x = w) %*% p$B))[p$perm, p$perm])
kernels <- lapply(c(simplicial = FALSE, supernodal = TRUE), function(super) {
  Matrix::Cholesky(H, perm = FALSE, LDL = FALSE, super = super)
})
rhs <- sin(seq_along(u))
dets <- numeric()
times <- list()
for (trial in 1:5) {
  for (name in if (trial %% 2) names(kernels) else rev(names(kernels))) {
    sec <- system.time(
      for (i in 1:4) {
        ch <- Matrix::update(kernels[[name]], H)
      },
      gcFirst = FALSE
    )[['elapsed']] /
      4
    dets[name] <- as.numeric(Matrix::determinant(ch, sqrt = FALSE)$modulus)
    residual <- max(abs(H %*% Matrix::solve(ch, rhs) - rhs))
    stopifnot(residual < 1e-7)
    times[[length(times) + 1L]] <- data.frame(
      trial,
      kernel = name,
      seconds = sec,
      logdet = dets[name],
      residual
    )
  }
}
stopifnot(diff(range(dets)) < 1e-6)
write.csv(
  do.call(rbind, times),
  file.path(out, "cholmod.csv"),
  row.names = FALSE
)
