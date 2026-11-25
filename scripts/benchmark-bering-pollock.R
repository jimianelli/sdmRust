# From the repository root: Rscript --vanilla scripts/benchmark-bering-pollock.R [tinyVAST-data.rda]
# Each worker times two complete, independently initialized fits in a fresh R process.
suppressPackageStartupMessages(source("scripts/map-bering-pollock.R"))
engines <- c("sdmRust", "tinyVAST", "sdmTMB")
baseline <- "sdmRust-0.2.0"
baseline_library <- Sys.getenv("SDMRUST_BASELINE_LIB")
threads <- c("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")

fit_model <- function(engine, d, mesh) {
  switch(engine,
    sdmRust = sdmRust::sdmRust(y ~ 1, data = d, mesh = mesh, family = sdmRust::tweedie()),
    sdmTMB = sdmTMB::sdmTMB(y ~ 1, data = d, mesh = mesh, family = sdmTMB::tweedie(),
                              spatial = "on", spatiotemporal = "off"),
    tinyVAST = tinyVAST::tinyVAST(y ~ 1, data = d, spatial_domain = mesh$mesh,
      space_columns = c("X", "Y"), space_term = "", family = sdmTMB::tweedie(),
      control = tinyVAST::tinyVASTcontrol(newton_loops = 1L))
  )
}

measure_fit <- function(engine, fit, d) {
  if (engine == "tinyVAST") {
    opt <- fit$opt
    obj <- fit$obj
    par <- opt$par
    b <- par[["alpha_j"]]
    log_kappa <- par[["log_kappa"]]
    field_sd <- abs(par[["theta_z"]])
    observation <- unname(par[names(par) == "log_sigma"])
    pd <- fit$sdrep$pdHess
    obj$fn(par) # Update the conditional mode at the returned optimum.
    fitted <- as.numeric(obj$report(obj$env$last.par)$mu_i)
  } else {
    opt <- fit$model
    par <- opt$par
    if (engine == "sdmRust") {
      obj <- fit$objective
      names(par) <- c("b_j", "ln_phi", "ln_kappa", "ln_tau_O", "thetaf")
      pd <- fit$pos_def_hessian
      fitted <- predict(fit)
    } else {
      obj <- fit$tmb_obj
      pd <- fit$sd_report$pdHess
      fitted <- predict(fit, type = "response")$est
    }
    b <- par[["b_j"]]
    log_kappa <- par[["ln_kappa"]]
    field_sd <- exp(-log_kappa - par[["ln_tau_O"]]) / sqrt(4 * pi)
    observation <- unname(par[c("ln_phi", "thetaf")])
  }
  score <- max(abs(obj$gr(opt$par)))
  hessian <- optimHess(opt$par, obj$fn, obj$gr)
  min_eigen <- min(eigen(hessian, symmetric = TRUE, only.values = TRUE)$values)
  nll <- as.numeric(obj$fn(opt$par))
  stopifnot(length(par) == 5L, length(observation) == 2L, length(fitted) == nrow(d),
            all(is.finite(fitted) & fitted > 0), opt$convergence == 0L,
            isTRUE(pd), min_eigen > 0, score < 1e-4, abs(nll - opt$objective) < 1e-5)
  result <- data.frame(nll, intercept = b, field_sd,
    range_km = sqrt(8) / exp(log_kappa), dispersion = exp(observation[1]),
    power = 1 + plogis(observation[2]), max_gradient = score,
    min_hessian_eigenvalue = min_eigen, optimizer_code = opt$convergence)
  list(result = result, fitted = fitted)
}

# Untimed by the public-call benchmark. Compare both starts within each installed
# Rust build; include optimizer polishing but exclude the final reported Hessian.
profile_rust <- function(d, mesh, fitted_par, age, engine, trial) {
  prepared <- sdmRust::sdmrust_prepare(y ~ 1, d, sdmRust::tweedie(), mesh)
  fitted_par <- round(fitted_par, 3)
  raw <- sdmRust::sdmrust_objective(prepared)
  start_time <- proc.time()[["elapsed"]]
  for (i in seq_len(30)) raw$evaluate(fitted_par)
  eval_ms <- (proc.time()[["elapsed"]] - start_time) * 1000 / 30
  starts <- c("Upstream", "Survey")
  if (trial %% 2L == 0L) starts <- rev(starts)
  bind_rows(lapply(starts, function(initial) {
    par <- prepared$start
    if (initial == "Survey") {
      kappa <- sqrt(8) / mean(apply(mesh$loc_xy, 2L, sd))
      par[3:4] <- c(log(kappa), -log(kappa * sqrt(4 * pi)))
    }
    raw <- sdmRust::sdmrust_objective(prepared)
    calls <- 0L
    last <- NULL
    count_call <- function(x) {
      x <- as.double(x)
      if (!identical(x, last)) {
        calls <<- calls + 1L
        last <<- x
      }
    }
    obj <- list(fn = function(x) { count_call(x); raw$fn(x) },
                gr = function(x) { count_call(x); raw$gr(x) })
    gc()
    start_time <- proc.time()[["elapsed"]]
    opt <- sdmRust:::sdmrust_optimize(obj, par, prepared$lower, prepared$upper)
    elapsed <- proc.time()[["elapsed"]] - start_time
    score <- max(abs(raw$gr(opt$par)))
    stopifnot(opt$convergence == 0L, score < 1e-4)
    data.frame(age, engine, trial, initial, calls, optimizer_s = elapsed, eval_ms,
               evaluation_point = paste(fitted_par, collapse = " "), nll = opt$objective, score)
  }))
}

run_worker <- function(engine, age, trial, scratch) {
  if (engine == baseline) .libPaths(c(baseline_library, .libPaths()))
  package <- if (engine == baseline) "sdmRust" else engine
  for (pkg in engines) loadNamespace(pkg)
  if (engine == baseline) stopifnot(packageVersion("sdmRust") == "0.2.0")
  stopifnot(all(Sys.getenv(threads) == "1"))
  input <- readRDS(file.path(scratch, "input.rds"))
  d <- transform(input$sites, y = input$sites[[age]])
  phases <- c("First", "Repeat")
  fits <- results <- vector("list", 2L)
  seconds <- numeric(2)
  for (i in seq_along(phases)) {
    set.seed(20261124)
    gc()
    start <- proc.time()[["elapsed"]]
    fits[[i]] <- fit_model(package, d, input$mesh)
    seconds[i] <- proc.time()[["elapsed"]] - start
  }
  for (i in seq_along(phases)) {
    measured <- measure_fit(package, fits[[i]], d)
    measured$result <- cbind(data.frame(engine, version = as.character(packageVersion(package)), age, trial, phase = phases[i], seconds = seconds[i]),
                             measured$result)
    results[[i]] <- measured
  }
  if (package == "sdmRust") {
    attr(results, "profile") <- profile_rust(d, input$mesh, fits[[1]]$model$par, age, engine, trial)
  }
  saveRDS(results, file.path(scratch, sprintf("%s-%s-%d.rds", engine, age, trial)))
}

run_benchmark <- function(path) {
  sites <- pollock_sites(path)
  mesh <- pollock_mesh(sites)
  stopifnot(nrow(sites) == 492L, ncol(mesh$A_st) == 147L)
  scratch <- tempfile("pollock-speed-")
  dir.create(scratch)
  saveRDS(list(sites = sites, mesh = mesh), file.path(scratch, "input.rds"))
  # Every engine starts, finishes and occupies the middle position equally often.
  orders <- rbind(c(1,2,3), c(2,3,1), c(3,1,2), c(3,2,1), c(1,3,2), c(2,1,3))
  labels <- engines
  if (nzchar(baseline_library)) {
    stopifnot(dir.exists(file.path(baseline_library, "sdmRust")),
              packageVersion("sdmRust") > "0.2.0")
    labels <- c(engines, baseline)
    # Twice through a four-engine crossover: equal position counts and balanced predecessors.
    block <- rbind(c(1,2,4,3), c(2,3,1,4), c(3,4,2,1), c(4,1,3,2))
    orders <- rbind(block, block[4:1, , drop = FALSE])
  }
  rows <- profiles <- list()
  for (trial in seq_len(nrow(orders))) {
    ages <- if (trial %% 2L) names(groups) else rev(names(groups))
    for (age in ages) {
      batch <- list()
      for (engine in labels[orders[trial, ]]) {
        status <- system2(file.path(R.home("bin"), "Rscript"),
          c("--vanilla", "scripts/benchmark-bering-pollock.R", "--worker",
            engine, age, trial, shQuote(scratch)), env = paste0(threads, "=1"))
        if (status != 0L) stop("Failed worker: ", engine, ", ", age, ", trial ", trial)
        batch[[engine]] <- readRDS(file.path(scratch, sprintf("%s-%s-%d.rds", engine, age, trial)))
      }
      for (engine in intersect(c("sdmRust", baseline), labels)) {
        profiles[[length(profiles) + 1L]] <- attr(batch[[engine]], "profile")
      }
      for (engine in labels) for (i in 1:2) {
        m <- batch[[engine]][[i]]
        reference <- batch$sdmRust[[i]]
        row <- m$result
        row$abs_nll_difference <- abs(row$nll - reference$result$nll)
        row$max_abs_difference_kg_ha <- max(abs(m$fitted - reference$fitted))
        row$max_relative_difference <- max(abs(m$fitted / reference$fitted - 1))
        stopifnot(row$abs_nll_difference < 1e-5, row$max_relative_difference < 1e-4)
        rows[[length(rows) + 1L]] <- row
      }
    }
    message("Finished all engines and both age groups for trial ", trial)
  }
  timings <- bind_rows(rows)
  stopifnot(nrow(timings) == length(labels) * 4L * nrow(orders), all(timings$seconds > 0),
            all(count(timings, age, engine, phase)$n == nrow(orders)))
  profile <- bind_rows(profiles)
  stopifnot(all(summarise(profile, n = n_distinct(evaluation_point), .by = age)$n == 1L))
  out <- file.path("results", if (nzchar(baseline_library)) "bering-pollock-tuned" else "bering-pollock-current")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(timings, file.path(out, "fits.csv"), row.names = FALSE)
  write.csv(profile, file.path(out, "optimizer.csv"), row.names = FALSE)
  packages <- c(engines, "TMB", "RTMB", "Matrix", "fmesher", "AKsf")
  metadata <- c(R.version.string, R.version$platform, sessionInfo()$running,
    paste("BLAS", basename(sessionInfo()$BLAS)),
    vapply(packages, function(p) paste(p, packageVersion(p)), character(1)),
    paste(threads, "= 1 in all fit processes"))
  writeLines(metadata, file.path(out, "environment.txt"))
  print(summarise(timings, median_s = median(seconds), min_s = min(seconds),
                  max_s = max(seconds), .by = c(age, engine, phase)))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 5L && args[1] == "--worker") {
  run_worker(match.arg(args[2], c(engines, baseline)), match.arg(args[3], names(groups)),
             as.integer(args[4]), args[5])
} else {
  if (length(args) > 1L) stop("Supply at most one path to the tinyVAST RDA")
  run_benchmark(if (length(args)) args[[1]])
}
