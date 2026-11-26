test_that('installed Bernoulli model matches the upstream example', {
  d <- sdmTMB::pcod_2011
  fit <- sdmRust(present ~ poly(log(depth)), d, binomial(), spatial = 'off')
  ref <- glm(present ~ poly(log(depth)), data = d, family = binomial())
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-7)
  expect_equal(
    unname(predict(fit)),
    unname(predict(ref, type = 'response')),
    tolerance = 1e-7
  )
  expect_lt(fit$max_gradient, 1e-4)
  expect_gt(min(eigen(fit$hessian, symmetric = TRUE)$values), 0)
})

test_that('sparse Gaussian and dense oracle agree after installation', {
  d <- transform(sdmTMB::pcod_2011, depth_scaled = depth / 100)
  mesh <- make_mesh(d, c('X', 'Y'), cutoff = 20)
  f <- log1p(density) ~ depth_scaled
  sparse <- sdmRust(f, d, mesh = mesh)
  dense <- sdmRust(f, d, mesh = mesh, backend = 'dense')
  expect_identical(sparse$objective$prepared$backend, 'sparse')
  expect_equal(sparse$model$par, dense$model$par, tolerance = 1e-6)
  expect_equal(predict(sparse), predict(dense), tolerance = 1e-6)
})

test_that('Tweedie smoother fit and derivatives agree with upstream', {
  d <- sdmTMB::pcod_2011
  mesh <- make_mesh(d, c('X', 'Y'), cutoff = 20)
  fit <- sdmRust(density ~ s(depth), d, tweedie(), mesh)
  ref <- sdmTMB::sdmTMB(
    density ~ s(depth),
    data = d,
    mesh = mesh,
    family = sdmTMB::tweedie()
  )
  o <- fit$objective
  ord <- o$prepared$upstream_order
  t <- ref$model$par[ord]
  expect_equal(o$fn(t), ref$model$objective, tolerance = 1e-8)
  perturbed <- t + c(.02, -.01, .03, -.02, .01, -.01, .02)
  rt <- ref$model$par
  rt[ord] <- perturbed
  expect_equal(
    o$gr(perturbed),
    as.numeric(ref$tmb_obj$gr(rt))[ord],
    tolerance = 1e-7
  )
  expect_equal(unname(log(predict(fit))), predict(ref)$est, tolerance = 1e-6)
  expect_identical(fit$model$convergence, 0L)
  expect_lt(fit$max_gradient, 1e-4)
  z <- o$diagnostics(fit$model$par)
  expect_lt(unname(z[length(t) + 2]), 1e-8)
})

test_that('unsupported and misaligned data are rejected', {
  d <- sdmTMB::pcod_2011
  mesh <- make_mesh(d, c('X', 'Y'), cutoff = 20)
  expect_snapshot(
    error = TRUE,
    cran = TRUE,
    sdmRust(density ~ depth, d, poisson(), mesh)
  )
  expect_snapshot(
    error = TRUE,
    cran = TRUE,
    sdmRust(log1p(density) ~ depth, d[nrow(d):1, ], mesh = mesh)
  )
})

test_that('installed data and reference help preserve upstream material', {
  expect_identical(sdmRust::pcod_2011, sdmTMB::pcod_2011)
  text <- capture.output(path <- upstream_help('families'))
  expect_match(text[1], 'sdmTMB reference help')
  expect_match(path, 'families.Rd$')
  expect_gt(length(text), 10)
})

test_that('packaged measurements identify both numerical backends', {
  tab <- benchmark_comparison()
  expect_setequal(unique(tab$engine), c('Rust dense', 'Rust sparse', 'sdmTMB'))
  expect_gt(min(tab$seconds), 0)
})

test_that("the common native Laplace engine matches exact Gaussian integration", {
  d <- transform(sdmTMB::pcod_2011, depth_scaled = depth/100)
  m <- make_mesh(d, c("X", "Y"), cutoff = 10)
  f <- log1p(density) ~ depth_scaled
  shared <- sdmRust(f, d, mesh = m, backend = "laplace")
  exact <- sdmRust(f, d, mesh = m)
  t <- shared$model$par + c(0.02, -0.01, 0.02, 0.01, -0.03)
  expect_equal(shared$objective$evaluate(t), exact$objective$evaluate(t), tolerance = 1e-8)
  expect_equal(shared$model$par, exact$model$par, tolerance = 1e-6)
  expect_equal(predict(shared), predict(exact), tolerance = 1e-6)
  expect_lt(unname(shared$objective$diagnostics(t)["inner_score"]), 1e-8)
})

test_that("stationary AR(1) Tweedie handles unsampled years and both rho signs", {
  d <- subset(sdmTMB::pcod, year <= 2007)
  m <- make_mesh(d, c("X", "Y"), cutoff = 30)
  f <- density ~ s(depth, k = 5)
  yrs <- 2003:2007
  r <- sdmTMB::sdmTMB(f, data=d, mesh=m, family=tweedie(), spatial="off",
                       time="year", extra_time=yrs, spatiotemporal="ar1", do_fit=FALSE)
  p <- sdmrust_prepare(f, d, tweedie(), m, spatial="off", time="year",
                       extra_time=yrs, spatiotemporal="ar1")
  expect_equal(p$n_time, 5L)
  expect_equal(p$m, p$field_vertices * 5L + 3L)
  o <- sdmrust_objective(p)
  super <- sdmrust_objective(p, newton_solver = "supernodal")
  copied <- sdmrust_laplace_objective(p, direct = FALSE)
  ord <- p$upstream_order
  key <- names(r$tmb_obj$par)[ord]
  for (rho in c(-0.4, 0, 0.65)) {
    t <- p$start
    t[key=="ar1_phi"] <- qlogis((1+rho)/2)
    rt <- r$tmb_obj$par
    rt[ord] <- t
    want <- c(r$tmb_obj$fn(rt), as.numeric(r$tmb_obj$gr(rt))[ord])
    expect_lt(max(abs(o$evaluate(t)-want)), 1e-6)
    expect_equal(o$evaluate(t), copied$evaluate(t), tolerance = 1e-8)
    expect_lt(max(abs(super$evaluate(t)-want)), 1e-6)
    expect_lt(unname(o$diagnostics(t)["inner_score"]), 1e-8)
  }
  # The scalar adjoint also differentiates the prior and fitted field when
  # the smooth, linear predictor, dispersion and range move together.
  forward <- sdmrust_laplace_objective(p, warm = FALSE, reverse = FALSE)
  t <- p$start + seq_along(p$start) * 0.025
  expect_equal(o$evaluate(t), forward$evaluate(t), tolerance = 1e-7)
  restored <- unserialize(serialize(super, NULL))
  expect_equal(restored$evaluate(t), super$evaluate(t), tolerance = 1e-8)
  expect_error(sdmrust_prepare(f, d, tweedie(), m, spatial="off", time="year",
                                spatiotemporal="ar1"), "consecutive numeric years")
})

test_that("the optimized AR(1) matches saved inputs without a separate prior", {
  d <- subset(sdmTMB::pcod, year %in% 2003:2004)
  m <- make_mesh(d, c("X", "Y"), cutoff = 30)
  p <- sdmrust_prepare(density ~ 1, d, tweedie(), m, spatial = "off",
                       time = "year", spatiotemporal = "ar1")
  optimized <- sdmrust_objective(p)
  p$spatial_prior <- NULL
  oracle <- sdmrust_objective(p)
  # Two years exercise both endpoints, with no interior year or smoother.
  for (raw in c(1, -0.8, 0, 1)) {
    theta <- p$start
    theta[length(theta)] <- raw
    a <- optimized$diagnostics(theta)
    b <- oracle$diagnostics(theta)
    inner_iterations <- length(theta) + 3L
    expect_equal(a[-inner_iterations], b[-inner_iterations], tolerance = 1e-8)
    expect_lt(unname(a["inner_score"]), 1e-9)
  }
})
