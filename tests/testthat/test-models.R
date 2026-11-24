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
