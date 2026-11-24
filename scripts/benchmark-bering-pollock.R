# From the repository root: Rscript --vanilla scripts/benchmark-bering-pollock.R [tinyVAST-data.rda]
# Each worker times two complete, independently initialized fits in a fresh R process.
suppressPackageStartupMessages(source("scripts/map-bering-pollock.R"))
engines <- c("sdmRust", "tinyVAST", "sdmTMB")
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

run_worker <- function(engine, age, trial, scratch) {
  for (pkg in engines) loadNamespace(pkg)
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
    fits[[i]] <- fit_model(engine, d, input$mesh)
    seconds[i] <- proc.time()[["elapsed"]] - start
  }
  for (i in seq_along(phases)) {
    measured <- measure_fit(engine, fits[[i]], d)
    measured$result <- cbind(data.frame(engine, age, trial, phase = phases[i], seconds = seconds[i]),
                             measured$result)
    results[[i]] <- measured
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
  rows <- list()
  for (trial in seq_len(nrow(orders))) {
    ages <- if (trial %% 2L) names(groups) else rev(names(groups))
    for (age in ages) {
      batch <- list()
      for (engine in engines[orders[trial, ]]) {
        status <- system2(file.path(R.home("bin"), "Rscript"),
          c("--vanilla", "scripts/benchmark-bering-pollock.R", "--worker",
            engine, age, trial, shQuote(scratch)), env = paste0(threads, "=1"))
        if (status != 0L) stop("Failed worker: ", engine, ", ", age, ", trial ", trial)
        batch[[engine]] <- readRDS(file.path(scratch, sprintf("%s-%s-%d.rds", engine, age, trial)))
      }
      for (engine in engines) for (i in 1:2) {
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
    message("Finished all three engines and both age groups for trial ", trial)
  }
  timings <- bind_rows(rows)
  stopifnot(nrow(timings) == 72L, all(timings$seconds > 0),
            all(count(timings, age, engine, phase)$n == 6L))
  out <- file.path("results", "bering-pollock-speed")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(timings, file.path(out, "fits.csv"), row.names = FALSE)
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
  run_worker(match.arg(args[2], engines), match.arg(args[3], names(groups)),
             as.integer(args[4]), args[5])
} else {
  if (length(args) > 1L) stop("Supply at most one path to the tinyVAST RDA")
  run_benchmark(if (length(args)) args[[1]])
}
