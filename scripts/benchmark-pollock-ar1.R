# Run from the repository root. Supply local copies of both pinned files for offline use.
suppressPackageStartupMessages(source("scripts/map-bering-pollock.R"))

survey_input <- function(age_file = NULL, weight_file = NULL) {
  ages <- pollock_age_rows(age_file)
  if (is.null(weight_file)) {
    weight_file <- tempfile(fileext = ".csv")
    download.file(paste0("https://raw.githubusercontent.com/noaa-afsc/EBS_pollock/",
      "27ed5f740310c9fff8ac963e08d9ed4c069af6a0/safe-report/tables/021-tbl-bts-historical-weights.csv"),
      weight_file, mode = "wb")
  }
  stopifnot(digest::digest(file = weight_file, algo = "sha256") ==
              "f8e690bb955600a69c14b6a631f9e2f67d07c7ba9f1af44ae3732cf22f3e30b2")
  weights <- read.csv(weight_file, skip = 1, check.names = FALSE, colClasses = "character") |>
    filter(Year %in% ages$Year) |>
    tidyr::pivot_longer(-Year, names_to = "Age", values_to = "kg") |>
    # Retain the published values in the three footnoted historical cells.
    transmute(Year = as.integer(Year), Age = as.integer(sub("[+]$", "", Age)),
              kg = as.numeric(sub("^.*?([0-9]+[.][0-9]+)$", "\\1", kg)))
  stopifnot(all(is.finite(as.matrix(ages))), all(ages$Abundance_per_hectare >= 0),
    all(ages$Age %in% 1:15), !anyDuplicated(ages[c("Year","Lat","Lon","Age")]),
    all(count(ages, Year, Lat, Lon)$n == 15L), all(is.finite(weights$kg) & weights$kg > 0))
  sites <- left_join(ages, weights, by = c("Year","Age"), relationship = "many-to-one") |>
    mutate(kg_ha = Abundance_per_hectare * kg) |>
    summarise(younger = sum(kg_ha[Age <= 3]), older = sum(kg_ha[Age >= 4]), .by = c(Year, Lat, Lon)) |>
    arrange(Year, Lat, Lon) |> pollock_xy()
  stopifnot(nrow(sites) == 16503L, all(is.finite(as.matrix(sites))),
            identical(as.integer(sort(unique(sites$Year))), setdiff(1982:2023, 2020L)))
  set.seed(20261125)
  mesh <- pollock_mesh(sites)
  stopifnot(nrow(mesh$A_st) == nrow(sites), max(abs(Matrix::rowSums(mesh$A_st) - 1)) < 1e-8)
  list(sites = sites, mesh = mesh, years = 1982:2023)
}

threads <- c("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
engines <- c("sdmRust", "tinyVAST", "sdmTMB")
tiny_spec <- function(d, input) {
  list(formula = y ~ 1, data = d, family = sdmTMB::tweedie(),
       spacetime_term = "response -> response, 1, rho\nresponse <-> response, 0, innovation",
       time_column = "Year", times = input$years, space_columns = c("X", "Y"),
       spatial_domain = input$mesh$mesh)
}
# The single-lag RAM uses the innovation SD in every year. Give its first
# diagonal entry a separate slot, then constrain that slot by the AR(1) identity.
tiny_stationary <- function(d, input) {
  spec <- do.call(tinyVAST::tinyVAST, c(tiny_spec(d, input),
    list(control = tinyVAST::tinyVASTcontrol(run_model = FALSE))))
  ram <- spec$tmb_data$ram_spacetime_term
  first <- which(ram[,1] == 2 & ram[,2] == 1 & ram[,3] == 1)
  stopifnot(length(first) == 1L, all(ram[ram[,1] == 1,4] == 1),
            all(ram[ram[,1] == 2,4] == 2), length(spec$tmb_par$beta_z) == 2L)
  spec$tmb_data$ram_spacetime_term[first,4] <- 3L
  spec$tmb_par$beta_z <- c(spec$tmb_par$beta_z, 1)
  raw <- TMB::MakeADFun(data = spec$tmb_data, parameters = spec$tmb_par,
    map = spec$tmb_map, random = spec$tmb_random, DLL = "tinyVAST", silent = TRUE,
    inner.control = list(sparse = TRUE, lowrank = FALSE, trace = FALSE))
  b <- which(names(raw$par) == "beta_z")
  stopifnot(length(b) == 3, length(raw$par) == 7L)
  # Free parameters include atanh(rho) and log(stationary SD). The Jacobian
  # maps tinyVAST's seven-component score back to the six free parameters.
  expand <- function(t) {
    r <- tanh(t[b[1]])
    s <- exp(t[b[2]])
    p <- raw$par
    p[-b[3]] <- t
    p[b] <- c(r, s * sqrt(1 - r*r), s)
    p
  }
  fn <- function(t) raw$fn(expand(t))
  gr <- function(t) {
    p <- expand(t)
    g <- as.numeric(raw$gr(p))
    free <- g[-b[3]]
    r <- p[b[1]]
    free[b[1]] <- (1-r*r)*g[b[1]] - r*p[b[2]]*g[b[2]]
    free[b[2]] <- p[b[2]]*g[b[2]] + p[b[3]]*g[b[3]]
    free
  }
  t <- raw$par[-b[3]]
  t[b[1]] <- atanh(raw$par[b[1]])
  t[b[2]] <- log(raw$par[b[2]] / sqrt(1 - raw$par[b[1]]^2))
  opt <- nlminb(t, fn, gr, control = list(rel.tol = 1e-11, iter.max = 1000L, eval.max = 1000L))
  H <- optimHess(opt$par, fn, gr)
  if (max(abs(gr(opt$par))) >= 1e-5) {
    opt$par <- opt$par - solve(H, gr(opt$par))
    H <- optimHess(opt$par, fn, gr)
  }
  if (opt$convergence != 0L) {
    opt <- nlminb(opt$par, fn, gr, control = list(rel.tol = 1e-9, iter.max = 1000L, eval.max = 1000L))
    H <- optimHess(opt$par, fn, gr)
  }
  opt$objective <- fn(opt$par)
  list(opt = opt, H = H, obj = list(fn = fn, gr = gr), raw = raw, expand = expand, b = b, spec = spec)
}

fit_one <- function(engine, age, trial, scratch) {
  if (engine == "sdmRust-0.2.1") .libPaths(c(Sys.getenv("SDMRUST_BASELINE_LIB"), .libPaths()))
  for (pkg in engines) loadNamespace(pkg)
  rust <- engine %in% c("sdmRust", "sdmRust-0.2.1")
  stationary_tiny <- engine == "tinyVAST-stationary"
  tiny <- stationary_tiny || engine == "tinyVAST"
  package <- if (rust) "sdmRust" else if (tiny) "tinyVAST" else engine
  if (rust) stopifnot(packageVersion(package) == if (engine == "sdmRust") "0.2.2" else "0.2.1")
  stopifnot(all(Sys.getenv(threads) == "1"))
  input <- readRDS(file.path(scratch, "input.rds"))
  d <- mutate(input$sites, y = .data[[age]])
  set.seed(20261125)
  gc()
  start <- proc.time()[["elapsed"]]
  if (stationary_tiny) {
    fit <- tiny_stationary(d, input)
  } else if (tiny) {
    fit <- do.call(tinyVAST::tinyVAST, c(tiny_spec(d, input),
      list(control = tinyVAST::tinyVASTcontrol(newton_loops = 1L))))
  } else if (rust) {
    fit <- sdmRust::sdmRust(y ~ 1, data = d, mesh = input$mesh, family = sdmTMB::tweedie(),
      spatial = "off", spatiotemporal = "ar1", time = "Year", extra_time = input$years)
  } else {
    control <- if (age == "older") sdmTMB::sdmTMBcontrol(rel.tol = 1e-12, newton_loops = 2L) else sdmTMB::sdmTMBcontrol()
    fit <- sdmTMB::sdmTMB(y ~ 1, data = d, mesh = input$mesh, family = sdmTMB::tweedie(),
      spatial = "off", spatiotemporal = "ar1", time = "Year", extra_time = input$years, control = control)
  }
  elapsed <- proc.time()[["elapsed"]] - start
  if (stationary_tiny) {
    opt <- fit$opt
    obj <- fit$obj
    par <- fit$expand(opt$par)
    rho <- unname(par[fit$b[1]])
    innovation <- unname(par[fit$b[2]])
    field_sd <- unname(par[fit$b[3]])
    H <- fit$H
    pd <- all(eigen(H, symmetric = TRUE, only.values = TRUE)$values > 0)
    rho_se <- sqrt(solve(H)[fit$b[1],fit$b[1]]) * (1-rho^2)
    intercept <- par[["alpha_j"]]
    range_km <- sqrt(8) / exp(par[["log_kappa"]])
    obs <- unname(par[names(par) == "log_sigma"])
    obj$fn(opt$par)
    prediction <- as.numeric(fit$raw$report(fit$raw$env$last.par)$mu_i)
  } else if (tiny) {
    opt <- fit$opt
    par <- opt$par
    obj <- fit$obj
    beta <- which(names(par) == "beta_z")
    stopifnot(length(beta) == 2L, identical(as.integer(fit$internal$times), input$years))
    rho <- unname(par[beta[1]])
    innovation <- abs(unname(par[beta[2]]))
    field_sd <- innovation / sqrt(1 - rho^2)
    rho_se <- sqrt(fit$sdrep$cov.fixed[beta[1],beta[1]])
    intercept <- par[["alpha_j"]]
    range_km <- sqrt(8) / exp(par[["log_kappa"]])
    obs <- unname(par[names(par) == "log_sigma"])
    pd <- fit$sdrep$pdHess
    H <- solve(fit$sdrep$cov.fixed)
    obj$fn(par)
    prediction <- as.numeric(obj$report(obj$env$last.par)$mu_i)
  } else {
    opt <- fit$model
    par <- opt$par
    if (rust) {
      stopifnot(fit$objective$prepared$n_time == length(input$years))
      names(par) <- c("b_j", "ln_phi", "ln_kappa", "ln_tau_E", "thetaf", "ar1_phi")
      obj <- fit$objective
      H <- fit$hessian
      pd <- fit$pos_def_hessian
      covariance <- solve(H)
      prediction <- as.numeric(predict(fit))
    } else {
      obj <- fit$tmb_obj
      pd <- fit$sd_report$pdHess
      covariance <- fit$sd_report$cov.fixed
      H <- solve(covariance)
      prediction <- predict(fit, type = "response")$est
    }
    j <- match("ar1_phi", names(par))
    rho <- 2 * plogis(par[[j]]) - 1
    rho_se <- sqrt(covariance[j,j]) * (1 - rho^2) / 2
    range_km <- sqrt(8) / exp(par[["ln_kappa"]])
    field_sd <- exp(-par[["ln_kappa"]] - par[["ln_tau_E"]]) / sqrt(4 * pi)
    innovation <- field_sd * sqrt(1 - rho^2)
    intercept <- par[["b_j"]]
    obs <- unname(par[c("ln_phi","thetaf")])
  }
  version <- as.character(packageVersion(package))
  row <- data.frame(engine, version, age, trial, seconds = elapsed, nll = as.numeric(obj$fn(opt$par)),
    intercept, range_km, field_sd, innovation, rho, rho_se, dispersion = exp(obs[1]), power = 1 + plogis(obs[2]),
    convergence = opt$convergence, max_gradient = max(abs(obj$gr(opt$par))),
    min_eigen = min(eigen(H, symmetric = TRUE, only.values = TRUE)$values))
  print(row, digits = 9)
  stopifnot(isTRUE(pd), row$min_eigen > 0, row$convergence == 0, row$max_gradient < 1e-4,
            abs(row$nll - opt$objective) < 1e-5, abs(rho) < 1, rho_se > 0,
            all(is.finite(as.matrix(row[,-(1:3)]))), length(prediction) == nrow(d),
            all(is.finite(prediction) & prediction > 0))
  saveRDS(list(row = row, prediction = prediction), file.path(scratch, sprintf("%s-%s-%d.rds",engine,age,trial)))
}

# Each worker starts in a fresh R process. Rotate the three stationary engines;
# use the usual tinyVAST first-year model and the old Rust build as separate comparisons.
schedule <- function(baseline) {
  stationary <- c("sdmRust", "sdmTMB", "tinyVAST-stationary")
  bind_rows(lapply(1:3, function(trial) {
    order <- stationary[(0:2 + trial - 1L) %% 3L + 1L]
    extras <- if (baseline) c("tinyVAST","sdmRust-0.2.1") else "tinyVAST"
    ages <- if (trial %% 2L) names(groups) else rev(names(groups))
    bind_rows(lapply(ages, function(age) data.frame(age, engine = c(order, if (trial == 1L) extras), trial)))
  }))
}
summarize_runs <- function(scratch, plan, out) {
  input <- readRDS(file.path(scratch, "input.rds"))
  results <- lapply(seq_len(nrow(plan)), function(i) with(plan[i,],
    readRDS(file.path(scratch, sprintf("%s-%s-%d.rds", engine, age, trial)))))
  fits <- bind_rows(lapply(results, "[[", "row"))
  stopifnot(identical(plan, as.data.frame(fits[c("age","engine","trial")])),
    all(fits$convergence == 0L & fits$max_gradient < 1e-4 & fits$min_eigen > 0))
  annual <- list()
  for (i in seq_along(results)) {
    row <- fits[i,]
    ref <- which(fits$engine == "sdmTMB" & fits$trial == row$trial & fits$age == row$age)
    x <- results[[i]]$prediction
    y <- results[[ref]]$prediction
    fits$abs_nll_difference[i] <- abs(row$nll - fits$nll[ref])
    fits$max_abs_link_difference[i] <- max(abs(log(x) - log(y)))
    fits$max_abs_kg_ha_difference[i] <- max(abs(x - y))
    if (row$engine != "tinyVAST") {
      stopifnot(fits$abs_nll_difference[i] < 1e-5, fits$max_abs_link_difference[i] < 1e-4,
                abs(row$rho - fits$rho[ref]) < 1e-5, abs(row$rho_se - fits$rho_se[ref]) < 1e-5)
    }
    if (row$trial == 1L) {
      annual[[i]] <- data.frame(Year = input$sites$Year, observed = input$sites[[row$age]], fitted = x) |>
        summarise(stations = n(), observed_kg_ha = mean(observed), fitted_kg_ha = mean(fitted), .by = Year) |>
        mutate(age = row$age, engine = row$engine, .before = 1)
    }
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(fits, file.path(out, "fits.csv"), row.names = FALSE)
  write.csv(bind_rows(annual), file.path(out, "annual.csv"), row.names = FALSE)
  metadata <- c(R.version.string, R.version$platform, sessionInfo()$running,
    paste("BLAS", basename(sessionInfo()$BLAS)), paste("Numerical thread limits:", paste(threads, collapse = ", "), "= 1"),
    paste("Mesh SHA256 (vertices and triangles):",
          digest::digest(list(input$mesh$mesh$loc,input$mesh$mesh$graph$tv),algo = "sha256")),
    paste("Number of vertices:", nrow(input$mesh$mesh$loc)), paste("Annual fields:", length(input$years)),
    vapply(c(engines,"TMB","RTMB","Matrix","fmesher","AKsf"), function(p) paste(p, packageVersion(p)), character(1)))
  writeLines(metadata, file.path(out,"environment.txt"))
  print(summarise(fits, seconds = median(seconds), nll = first(nll), rho = first(rho), .by = c(age, engine)))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 5L && args[1] == "--worker") {
    fit_one(args[2], args[3], as.integer(args[4]), args[5])
  } else {
    if (!length(args) %in% c(0L,2L)) stop("Supply the pinned survey RDA and weight CSV together, or neither.")
    baseline <- nzchar(Sys.getenv("SDMRUST_BASELINE_LIB"))
    scratch <- tempfile("pollock-ar1-")
    dir.create(scratch)
    input <- do.call(survey_input, as.list(args))
    saveRDS(input, file.path(scratch,"input.rds"))
    plan <- schedule(baseline)
    for (i in seq_len(nrow(plan))) {
      row <- plan[i,]
      message(row$engine, ", ", row$age, ", trial ", row$trial)
      status <- system2(file.path(R.home("bin"),"Rscript"),
        c("--vanilla","scripts/benchmark-pollock-ar1.R","--worker",row$engine,row$age,row$trial,shQuote(scratch)),
        env = paste0(threads,"=1"))
      stopifnot(status == 0L)
    }
    summarize_runs(scratch, plan, file.path("results", if (baseline) "bering-pollock-ar1" else "bering-pollock-ar1-current"))
  }
}
