library(sdmTMB)
library(dplyr)
if (Sys.getenv('SDMRUST_INSTALLED') == 'true') {
  library(sdmRust)
  sdmrust_prepare_tweedie <- getFromNamespace(
    'sdmrust_prepare_tweedie',
    'sdmRust'
  )
  sdmrust_optimize <- getFromNamespace('sdmrust_optimize', 'sdmRust')
} else {
  source('R/tweedie.R')
  source('R/bridge.R')
  source('R/native.R')
  source('R/optimize.R')
  sdmrust_load()
}

out <- 'results/tweedie'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, 'status.txt'))
set.seed(20261123)
timing <- checks <- parameters <- setup <- list()
time <- function(expr) {
  unname(system.time(force(expr), gcFirst = FALSE)['elapsed'])
}
for (case in c('help-tweedie', 'readme-tweedie')) {
  cat('\nCASE', case, '\n')
  data <- if (case == 'help-tweedie') pcod_2011 else pcod
  cutoff <- if (case == 'help-tweedie') 20 else 10
  mesh <- make_mesh(data, c('X', 'Y'), cutoff = cutoff)
  shared_time <- time(
    ref <- sdmTMB(
      density ~ s(depth),
      data = data,
      mesh = mesh,
      family = tweedie(link = 'log'),
      do_fit = FALSE
    )
  )
  prep_time <- time(
    d <- sdmrust_prepare_tweedie(
      density ~ s(depth),
      data,
      tweedie(),
      mesh,
      'on',
      reference = ref
    )
  )
  o <- sdmrust_objective(d)
  so <- ref$tmb_obj
  ord <- d$upstream_order
  tot <- function(t) {
    z <- so$par
    z[ord] <- t
    z
  }
  sf <- function(t) so$fn(tot(t))
  sg <- function(t) as.numeric(so$gr(tot(t)))[ord]
  sobj <- list(fn = sf, gr = sg, evaluate = function(t) c(sf(t), sg(t)))
  objs <- list('Rust sparse' = o, sdmTMB = sobj)
  fits <- list()
  initial <- d$start
  for (trial in 1:5) {
    for (engine in if (trial %% 2) names(objs) else rev(names(objs))) {
      gc()
      sec <- time(
        z <- sdmrust_optimize(objs[[engine]], initial, d$lower, d$upper)
      )
      fits[[engine]] <- z
      timing[[length(timing) + 1]] <- data.frame(
        case,
        engine,
        phase = 'optimization',
        trial,
        observations = d$n,
        vertices = d$field_vertices,
        random_effects = d$m,
        seconds = sec
      )
    }
  }
  truth <- fits$sdmTMB$par
  pts <- c(
    list(initial, truth),
    replicate(4, truth + rnorm(length(truth), sd = 0.025), simplify = FALSE)
  )
  for (engine in names(objs)) {
    obj <- objs[[engine]]
    z <- fits[[engine]]
    delta <- do.call(
      rbind,
      lapply(pts, function(t) obj$evaluate(t) - sobj$evaluate(t))
    )
    at <- pts[[3]]
    eps <- 1e-5
    fd <- vapply(
      seq_along(at),
      function(j) {
        h <- numeric(length(at))
        h[j] <- eps
        (obj$fn(at + h) - obj$fn(at - h)) / (2 * eps)
      },
      0.
    )
    H <- optimHess(z$par, obj$fn, obj$gr)
    ck <- data.frame(
      case,
      engine,
      objective_abs = max(abs(delta[, 1])),
      gradient_abs = max(abs(delta[, -1])),
      fd_gradient_abs = max(abs(fd - obj$gr(at))),
      parameter_abs = max(abs(z$par - truth)),
      optimizer_exit = z$convergence,
      max_gradient = max(abs(obj$gr(z$par))),
      min_hessian = min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
    )
    print(ck)
    stopifnot(
      ck$objective_abs < 1e-6,
      ck$gradient_abs < 1e-5,
      ck$fd_gradient_abs < 1e-3,
      ck$parameter_abs < 1e-4,
      ck$optimizer_exit == 0,
      ck$max_gradient < 1e-4,
      ck$min_hessian > 0
    )
    checks[[length(checks) + 1]] <- ck
    parameters[[length(parameters) + 1]] <- data.frame(
      case,
      engine,
      parameter = names(tot(z$par))[ord],
      estimate = unname(z$par)
    )
  }
  diag <- o$diagnostics(fits[['Rust sparse']]$par)
  k <- length(truth)
  stopifnot(diag[k + 2] < 1e-8)
  # Validate prediction by writing the matched fixed and random parameters into
  # a fitted upstream object. This checks the projector, smoother and link.
  upstream_fit <- sdmTMB(
    density ~ s(depth),
    data = data,
    mesh = mesh,
    family = tweedie()
  )
  f <- structure(
    list(
      objective = o,
      model = fits[['Rust sparse']],
      coefficients = fits[['Rust sparse']]$par[seq_len(d$p)]
    ),
    class = 'sdmRust'
  )
  pdiff <- max(abs(log(predict(f)) - predict(upstream_fit)$est))
  cat(
    'Prediction log-scale difference:',
    pdiff,
    'Inner score:',
    diag[k + 2],
    '\n'
  )
  stopifnot(pdiff < 1e-4)
  checks[[length(checks)]]$prediction_log_abs <- pdiff
  checks[[length(checks) - 1]]$prediction_log_abs <- pdiff
  setup[[length(setup) + 1]] <- data.frame(
    case,
    n = d$n,
    vertices = d$field_vertices,
    random_effects = d$m,
    factor_nnz = d$nz,
    shared_reference_preparation = shared_time,
    rust_additional_preparation = prep_time,
    inner_score = diag[k + 2],
    inner_iterations = diag[k + 3]
  )
  points <- pts[-1]
  loops <- 100L
  for (trial in 1:7) {
    for (engine in if (trial %% 2) names(objs) else rev(names(objs))) {
      obj <- objs[[engine]]
      gc()
      sec <- time(
        for (i in seq_len(loops)) {
          obj$evaluate(points[[1 + (i %% length(points))]])
        }
      ) /
        loops
      timing[[length(timing) + 1]] <- data.frame(
        case,
        engine,
        phase = 'objective + gradient',
        trial,
        observations = d$n,
        vertices = d$field_vertices,
        random_effects = d$m,
        seconds = sec
      )
    }
  }
  # Persist only native data, not the RTMB reference object/tape.
  saveRDS(d, file.path(out, paste0(case, '-input.rds')))
}
write.csv(bind_rows(timing), file.path(out, 'timings.csv'), row.names = FALSE)
med <- bind_rows(timing) |>
  group_by(case, engine, phase, observations, vertices, random_effects) |>
  summarise(
    min_seconds = min(seconds),
    max_seconds = max(seconds),
    seconds = median(seconds),
    .groups = 'drop'
  )
write.csv(med, file.path(out, 'median.csv'), row.names = FALSE)
write.csv(bind_rows(checks), file.path(out, 'checks.csv'), row.names = FALSE)
write.csv(
  bind_rows(parameters),
  file.path(out, 'parameters.csv'),
  row.names = FALSE
)
write.csv(bind_rows(setup), file.path(out, 'setup.csv'), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, 'session.txt'))
writeLines(
  'All Tweedie example objective, derivative, fit, Hessian, mode and prediction checks passed.',
  file.path(out, 'status.txt')
)
print(med)
