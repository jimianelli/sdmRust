# Three engines with identical formula, data, projector, and starting values.
# Run from sdmRust after the optimized Cargo build, with the pinned R reference.
library(sdmTMB)
if (Sys.getenv('SDMRUST_INSTALLED') == 'true') {
  library(sdmRust)
  sdmrust_prepare_tweedie <- getFromNamespace(
    'sdmrust_prepare_tweedie',
    'sdmRust'
  )
  sdmrust_optimize <- getFromNamespace('sdmrust_optimize', 'sdmRust')
} else {
  source("R/tweedie.R")
  source("R/bridge.R")
  source("R/native.R")
  source("R/optimize.R")
  sdmrust_load()
}

stopifnot(as.character(packageVersion("sdmTMB")) == "1.2.0.9026")
set.seed(20261123)
out <- "results/sparse"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, "status.txt"))
engines <- c("Rust dense", "Rust sparse", "sdmTMB")
time <- function(expr) {
  unname(system.time(force(expr), gcFirst = FALSE)[["elapsed"]])
}
one <- function(case, data, formula, cutoff) {
  mesh_time <- time(mesh <- make_mesh(data, c("X", "Y"), cutoff = cutoff))
  n <- nrow(data)
  m <- mesh$mesh$n
  cat("\n", case, ": ", n, " observations, ", m, " vertices\n", sep = "")
  setup <- c(
    time(d <- sdmrust_prepare(formula, data, mesh = mesh, backend = "dense")),
    time(s <- sdmrust_prepare(formula, data, mesh = mesh, backend = "sparse")),
    time(
      tmb <- sdmTMB(
        formula,
        data = data,
        mesh = mesh,
        family = gaussian(),
        do_fit = FALSE
      )
    )
  )
  set <- data.frame(
    case,
    engine = engines,
    observations = n,
    vertices = m,
    input_lower_nnz = s$input_nz,
    factor_lower_nnz = s$nz,
    mesh_seconds = mesh_time,
    setup_seconds = setup
  )
  p <- s$p
  start <- c(qr.solve(s$X, s$y), log(sd(s$y) / 2), log(sqrt(8) / 30), 0)
  so <- tmb$tmb_obj
  ord <- unlist(lapply(c("b_j", "ln_phi", "ln_kappa", "ln_tau_O"), function(x) {
    which(names(so$par) == x)
  }))
  stopifnot(length(ord) == p + 3L)
  to_tmb <- function(t) {
    x <- so$par
    x[ord] <- t
    x
  }
  tfn <- function(t) as.numeric(so$fn(to_tmb(t)))
  tgr <- function(t) as.numeric(so$gr(to_tmb(t)))[ord]
  objs <- setNames(
    list(
      sdmrust_objective(d),
      sdmrust_objective(s),
      list(fn = tfn, gr = tgr, evaluate = function(t) c(tfn(t), tgr(t)))
    ),
    engines
  )
  set$first_eval_seconds <- vapply(
    objs,
    function(o) time(z <- o$evaluate(start)),
    0.
  )
  set$setup_plus_first_eval_seconds <- set$setup_seconds +
    set$first_eval_seconds
  optimize <- function(o) {
    # Penalty on out-of-domain exploratory steps only. Results below are
    # checked with the original unpenalized likelihood and derivatives.
    fn <- function(t) {
      tryCatch(
        {
          v <- o$fn(t)
          if (is.finite(v)) v else 1e50
        },
        error = function(e) 1e50
      )
    }
    gr <- function(t) {
      tryCatch(
        {
          v <- o$gr(t)
          if (all(is.finite(v))) v else rep(0, length(t))
        },
        error = function(e) rep(0, length(t))
      )
    }
    fit <- nlminb(
      start,
      fn,
      gr,
      control = list(eval.max = 500L, iter.max = 500L, rel.tol = 1e-12)
    )
    for (i in seq_len(4)) {
      g <- gr(fit$par)
      if (max(abs(g)) < 1e-5) {
        break
      }
      H <- optimHess(fit$par, fn, gr)
      step <- solve(H, g)
      nextpar <- fit$par - step
      if (fn(nextpar) > fn(fit$par) + 1e-8) {
        break
      }
      fit$par <- nextpar
    }
    nlminb(
      fit$par,
      fn,
      gr,
      control = list(eval.max = 500L, iter.max = 500L, rel.tol = 1e-10)
    )
  }
  tm <- list()
  add <- function(engine, phase, trial, seconds) {
    tm[[length(tm) + 1L]] <<- data.frame(
      case,
      engine,
      phase,
      trial,
      observations = n,
      vertices = m,
      seconds
    )
  }
  fits <- list()
  for (trial in seq_len(if (m > 300) 3 else 5)) {
    order <- engines[(seq_along(engines) + trial - 2L) %% length(engines) + 1L]
    for (e in order) {
      gc()
      repeats <- if (m > 300) 1L else 5L
      sec <- time(
        for (i in seq_len(repeats)) {
          z <- optimize(objs[[e]])
        }
      ) /
        repeats
      fits[[e]] <- z
      add(e, "optimization", trial, sec)
    }
    cat("Optimization trial", trial, "complete\n")
  }
  ref <- fits[["sdmTMB"]]$par
  perturb <- c(
    list(start, ref),
    replicate(5L, ref + rnorm(length(ref), 0, 0.02), simplify = FALSE)
  )
  tz <- lapply(perturb, objs[["sdmTMB"]]$evaluate)
  tmb_prediction <- sdmTMB(
    formula,
    data = data,
    mesh = mesh,
    family = gaussian()
  )
  pred <- predict(tmb_prediction, type = "response")$est
  check <- lapply(engines, function(e) {
    o <- objs[[e]]
    z <- fits[[e]]
    ev <- lapply(perturb, o$evaluate)
    diff <- do.call(rbind, Map(`-`, ev, tz))
    h <- optimHess(z$par, o$fn, o$gr)
    max_grad <- max(abs(o$gr(z$par)))
    min_hessian <- min(eigen(h, symmetric = TRUE, only.values = TRUE)$values)
    pred_diff <- if (e == "sdmTMB") {
      NA_real_
    } else {
      f <- structure(
        list(objective = o, model = z, coefficients = z$par[seq_len(p)]),
        class = "sdmRust"
      )
      max(abs(predict(f) - pred))
    }
    fd_at <- perturb[[3]]
    fd <- vapply(
      seq_along(fd_at),
      function(j) {
        eps <- numeric(length(fd_at))
        eps[j] <- 1e-6
        (o$fn(fd_at + eps) - o$fn(fd_at - eps)) / (2e-6)
      },
      0.
    )
    data.frame(
      case,
      engine = e,
      objective_max_abs = max(abs(diff[, 1L])),
      gradient_max_abs = max(abs(diff[, -1L])),
      fd_gradient_max_abs = max(abs(fd - ev[[3]][-1])),
      fitted_parameter_max_abs = max(abs(z$par - ref)),
      prediction_max_abs = pred_diff,
      optimizer_exit = z$convergence,
      max_grad,
      min_hessian
    )
  })
  check <- do.call(rbind, check)
  print(check, row.names = FALSE)
  stopifnot(
    all(check$objective_max_abs < 1e-6),
    all(check$gradient_max_abs < 1e-5),
    all(check$fd_gradient_max_abs < 2e-3),
    all(check$fitted_parameter_max_abs < 1e-4),
    all(check$prediction_max_abs < 1e-4, na.rm = TRUE),
    all(check$optimizer_exit == 0),
    all(check$max_grad < 1e-4),
    all(check$min_hessian > 0)
  )
  # Do not time the initial (cold) point or R one-vector reuse.
  pts <- perturb[-1]
  for (trial in seq_len(7L)) {
    order <- engines[(seq_along(engines) + trial - 2L) %% length(engines) + 1L]
    for (e in order) {
      o <- objs[[e]]
      loops <- if (m > 300) {
        if (e == "Rust dense") 8L else 120L
      } else if (m > 100) {
        250L
      } else {
        400L
      }
      gc()
      el <- time(
        for (i in seq_len(loops)) {
          o$evaluate(pts[[1L + ((i - 1L) %% length(pts))]])
        }
      )
      add(e, "objective + gradient", trial, el / loops)
    }
  }
  timings <- do.call(rbind, tm)
  means <- aggregate(
    seconds ~ case + phase + engine + observations + vertices,
    timings,
    median
  )
  print(means, row.names = FALSE)
  list(setup = set, checks = check, timings = timings, median = means)
}
small <- transform(pcod_2011, depth_scaled = depth / 100)
f <- log1p(density) ~ depth_scaled
res <- list(
  one("76 vertex control", small, f, 20),
  one("188 vertex target", small, f, 10)
)
med <- res[[2]]$median
stopifnot(unique(med$vertices) == 188)
ratio <- with(
  med,
  setNames(seconds[engine == "Rust sparse"], phase[engine == "Rust sparse"]) /
    setNames(seconds[engine == "sdmTMB"], phase[engine == "sdmTMB"])[phase[
      engine == "Rust sparse"
    ]]
)
gate <- all(ratio <= 1.25)
cat(
  "188 vertex gate (sparse/TMB, each phase <= 1.25):",
  ratio,
  "passed:",
  gate,
  "\n"
)
publish <- function() {
  for (x in names(res[[1]])) {
    write.csv(
      do.call(rbind, lapply(res, `[[`, x)),
      file.path(out, paste0(x, ".csv")),
      row.names = FALSE
    )
  }
}
publish()
if (gate) {
  # All available observations in the package example, a tighter mesh,
  # nonlinear depth and a depth-by-year effect; shared Gaussian spatial field.
  big <- transform(pcod, depth_scaled = depth / 100, yr = (year - 2011) / 10)
  res[[3]] <- one(
    "579 vertex expanded fit",
    big,
    log1p(density) ~ depth_scaled * yr + I(depth_scaled^2),
    5
  )
  publish()
}
writeLines(
  c(
    sprintf(
      "188-vertex comparison (sparse/TMB): %s.",
      paste(sprintf("%s %.3fx", names(ratio), ratio), collapse = "; ")
    ),
    if (gate) {
      "Gate passed. Expanded fit completed and verified."
    } else {
      "Gate did not pass. Expanded fit not run."
    },
    "All executed numerical checks passed."
  ),
  file.path(out, "status.txt")
)
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
