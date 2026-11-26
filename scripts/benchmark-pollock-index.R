# Fresh processes, common clipped quadrature, independent full AR(1) fits.
source("scripts/benchmark-pollock-ar1.R")

index_grid <- function(input, spacing_m = 25000) {
  e <- new.env()
  utils::data("bering_sea", package = "tinyVAST", envir = e)
  domain <- sf::st_make_valid(sf::st_transform(e$bering_sea, 3338))
  cell <- sf::st_make_grid(domain, cellsize = spacing_m,
    offset = floor(sf::st_bbox(domain)[c("xmin","ymin")] / spacing_m) * spacing_m)
  pieces <- suppressWarnings(sf::st_intersection(cell, domain))
  pieces <- pieces[as.numeric(sf::st_area(pieces)) > 0]
  xy <- sf::st_coordinates(sf::st_point_on_surface(pieces)) / 1000
  area <- as.numeric(sf::st_area(pieces)) / 1e6
  A <- fmesher::fm_basis(input$mesh$mesh, loc = xy)
  stopifnot(all(abs(Matrix::rowSums(A) - 1) < 1e-8),
    abs(sum(area) / (as.numeric(sf::st_area(domain)) / 1e6) - 1) < 1e-9)
  data.frame(cell = seq_along(area), X = xy[,1], Y = xy[,2], area_km2 = area)
}
index_fit <- function(engine, age, input) {
  d <- mutate(input$sites, y = .data[[age]])
  if (engine == "tinyVAST") {
    fit <- tiny_stationary(d, input)
    fit$mesh <- input$mesh$mesh
    fit$years <- input$years
    return(fit)
  }
  args <- list(formula = y ~ 1, data = d, mesh = input$mesh, family = sdmTMB::tweedie(),
    spatial = "off", spatiotemporal = "ar1", time = "Year", extra_time = input$years)
  if (engine == "sdmRust") return(do.call(sdmRust::sdmRust, args))
  if (age == "older") args$control <- sdmTMB::sdmTMBcontrol(rel.tol = 1e-12, newton_loops = 2L)
  do.call(sdmTMB::sdmTMB, args)
}
index_sdmTMB <- function(fit, grid, correct) {
  ans <- sdmTMB::get_index(fit, newdata = grid, area = grid$area_km2 * 1e-7, bias_correct = correct)
  data.frame(Year = ans$Year, estimate = ans$est, se = ans$se_natural)
}

index_rust <- function(fit, grid, correct) {
  sdmRust::sdmrust_index(fit, grid, area = grid$area_km2 * 1e-7,
    bias_correct = correct)[c("Year", "estimate", "se")]
}

index_worker <- function(engine, age, input, cells, directory) {
  for (pkg in engines) loadNamespace(pkg)
  stopifnot(all(Sys.getenv(threads) == "1"))
  grid <- tidyr::crossing(Year = input$years, cells)
  clock <- function() unname(proc.time()[["elapsed"]])
  set.seed(20261125)
  gc()
  t <- clock()
  fit <- index_fit(engine, age, input)
  fit_seconds <- clock() - t
  opt <- if (engine == "tinyVAST") fit$opt else fit$model
  obj <- switch(engine, tinyVAST = fit$obj, sdmRust = fit$objective, sdmTMB = fit$tmb_obj)
  H <- switch(engine, tinyVAST = fit$H, sdmRust = fit$hessian, sdmTMB = solve(fit$sd_report$cov.fixed))
  grad <- max(abs(obj$gr(opt$par)))
  min_eigen <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
  stopifnot(opt$convergence == 0L, grad < 1e-4, min_eigen > 0)
  fn <- switch(engine, sdmTMB = index_sdmTMB, tinyVAST = index_tiny, sdmRust = index_rust)
  output <- list()
  for (trial in 1:3) {
    for (correct in if (trial %% 2L) c(FALSE,TRUE) else c(TRUE,FALSE)) {
      gc()
      t <- clock()
      ans <- fn(fit, grid, correct)
      elapsed <- clock() - t
      stopifnot(identical(as.integer(ans$Year), input$years),
        all(is.finite(ans$estimate) & ans$estimate > 0), all(is.finite(ans$se) & ans$se > 0))
      output[[length(output) + 1L]] <- cbind(data.frame(engine, age, trial, correct,
        fit_seconds, index_seconds = elapsed, max_gradient = grad, min_eigen), ans)
      message(engine, " ", age, " trial ", trial, " correct=", correct, " fit=", fit_seconds, " index=", elapsed)
    }
  }
  write.csv(bind_rows(output), file.path(directory,paste0(engine,"-",age,".csv")), row.names = FALSE)
}

# The first-year SD constraint is expressed in R. Retain that constraint in
# the covariance while using tinyVAST's compiled Metric and epsilon likelihood.
index_tiny <- function(fit, grid, correct) {
  td <- fit$spec$tmb_data
  n <- nrow(grid)
  yr <- match(grid$Year, fit$years)
  A <- Matrix::drop0(fmesher::fm_basis(fit$mesh, loc = as.matrix(grid[c("X", "Y")])))
  stopifnot(max(abs(Matrix::rowSums(A) - 1)) < 1e-8)
  trip <- Matrix::mat2triplet(A)
  td$AepsilonG_zz <- cbind(trip$i - 1L, trip$j - 1L, yr[trip$i] - 1L, 0L)
  td$AepsilonG_z <- trip$x
  td$A_gs <- A
  td$X_gj <- matrix(1, n, 1)
  for (nm in c("Z_gk", "X2_gj", "Z2_gk", "W_gl", "W2_gl")) {
    # Reproduce each fitted design row. The model has only an intercept.
    ref <- td[[sub("_g", "_i", nm)]]
    stopifnot(ncol(ref) == 0L || all(ref == 1))
    td[[nm]] <- matrix(1, n, ncol(ref))
  }
  td$t_g <- yr - 1L
  td$c_g <- td$e_g <- integer(n)
  td$offset_g <- numeric(n)
  td$model_options[c(3, 5)] <- 0L
  td$V_gz <- cbind(1L, 0L, yr)
  td$W_gz <- cbind(grid$area_km2 * 1e-7, 0)
  raw <- fit$raw
  par7 <- fit$expand(fit$opt$par)
  raw$fn(par7)
  full <- raw$env$last.par
  r <- raw$env$random
  fixed <- seq_along(full)[-r]
  obj <- TMB::MakeADFun(td, raw$env$parameters, type = "ADFun", ADreport = TRUE,
    DLL = "tinyVAST", silent = TRUE)
  stopifnot(identical(names(obj$par), names(full)))
  value <- obj$fn(full)
  stopifnot(all(names(value) == "Metric"), length(value) == length(fit$years))
  J <- obj$gr(full)
  Jr <- J[, r, drop = FALSE]
  S <- as.matrix(Matrix::solve(raw$env$spHess(full, random = TRUE), t(Jr)))
  # TMB tapes the random-effect score. Seed its reverse sweep with the
  # solved annual gradient, as in sdreport(), to obtain the mixed term.
  raw$env$f(full, order = 0, type = "ADGrad")
  mixed <- t(vapply(seq_along(value), function(i) {
    w <- numeric(length(full))
    w[r] <- S[, i]
    raw$env$f(full, order = 1, type = "ADGrad", rangeweight = w, doforward = 0)[fixed]
  }, numeric(length(fixed))))
  # Jacobian from the six stationary parameters to the seven raw parameters.
  b <- fit$b
  M <- matrix(0, 7L, 6L)
  M[-b[3], ] <- diag(6L)
  M[b[1], b[1]] <- 1 - par7[b[1]]^2
  M[b[2], b[1]] <- -par7[b[1]] * par7[b[2]]
  M[b[2], b[2]] <- par7[b[2]]
  M[b[3], b[2]] <- par7[b[3]]
  G <- (J[, fixed, drop = FALSE] - mixed) %*% M
  se <- sqrt(rowSums(Jr * t(S)) + rowSums(G * t(solve(fit$H, t(G)))))
  if (correct) {
    pars <- raw$env$parList(par = full)
    pars$eps <- numeric(length(value))
    obj_eps <- TMB::MakeADFun(td, pars, map = fit$spec$tmb_map, random = fit$spec$tmb_random,
      DLL = "tinyVAST", silent = TRUE, inner.control = list(sparse = TRUE, lowrank = TRUE, trace = FALSE))
    at <- obj_eps$par
    eps <- names(at) == "eps"
    stopifnot(sum(eps) == length(value), identical(names(at)[!eps], names(par7)))
    at[!eps] <- par7
    value <- obj_eps$gr(at)[eps]
  }
  data.frame(Year = fit$years, estimate = as.numeric(value), se = as.numeric(se))
}

summarize_indices <- function(directory, input, cells, destination) {
  plan <- tidyr::crossing(engine = engines, age = c("younger", "older"))
  all <- bind_rows(lapply(paste0(plan$engine, "-", plan$age, ".csv"), function(file)
    read.csv(file.path(directory, file))))
  key <- c("engine", "age", "Year", "trial", "correct")
  stopifnot(nrow(all) == 3L * 2L * length(input$years) * 3L * 2L,
    !anyDuplicated(all[key]), all(all$max_gradient < 1e-4 & all$min_eigen > 0))
  trials <- all |> distinct(engine, age, trial, correct, fit_seconds, index_seconds, max_gradient, min_eigen)
  repeat_checks <- all |> summarise(
    estimate_spread = (max(estimate) - min(estimate)) / mean(estimate),
    se_spread = (max(se) - min(se)) / mean(se), .by = c(engine, age, Year, correct))
  stopifnot(all(repeat_checks$estimate_spread < 1e-7, repeat_checks$se_spread < 1e-7))
  annual <- all |> filter(trial == 1) |>
    select(engine, age, Year, correct, estimate, se) |>
    tidyr::pivot_wider(names_from = correct, values_from = c(estimate, se)) |>
    rename(plugin_Mt = estimate_FALSE, epsilon_Mt = estimate_TRUE, se_Mt = se_FALSE)
  stopifnot(max(abs(annual$se_Mt / annual$se_TRUE - 1)) < 1e-6)
  annual <- annual |> select(-se_TRUE) |>
    mutate(sampled = Year %in% input$sites$Year, change_pct = 100 * (epsilon_Mt/plugin_Mt - 1))
  ref <- annual |> filter(engine == "sdmTMB") |> select(age, Year, plugin_Mt, epsilon_Mt, se_Mt)
  cmp <- left_join(annual, ref, by = c("age", "Year"), suffix = c("", "_ref"))
  for (v in c("plugin_Mt", "epsilon_Mt", "se_Mt")) {
    stopifnot(max(abs(cmp[[v]] / cmp[[paste0(v, "_ref")]] - 1)) < 1e-4)
  }
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  write.csv(annual, file.path(destination, "annual.csv"), row.names = FALSE)
  write.csv(trials, file.path(destination, "timings.csv"), row.names = FALSE)
  write.csv(cells, file.path(destination, "grid.csv"), row.names = FALSE)
  writeLines(c(R.version.string, R.version$platform, sessionInfo()$running,
    paste("Numerical thread limits", paste(threads, collapse = ", "), "= 1"),
    vapply(c(engines, "TMB", "RTMB", "Matrix", "fmesher", "sf"), function(p)
      paste(p, packageVersion(p)), character(1)),
    paste("Mesh SHA256", digest::digest(list(input$mesh$mesh$loc,input$mesh$mesh$graph$tv),algo="sha256")),
    paste("Grid", nrow(cells), "clipped 25 km cells, EPSG:3338"),
    paste("Area (km2)", format(sum(cells$area_km2), digits = 14))),
    file.path(destination, "environment.txt"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 4L && args[1] == "--worker") {
    directory <- args[4]
    index_worker(args[2], args[3], readRDS(file.path(directory, "input.rds")),
      readRDS(file.path(directory, "grid.rds")), directory)
  } else {
    if (!length(args) %in% c(0L, 2L)) stop("Supply the survey RDA and weights CSV together, or neither")
    stopifnot(packageVersion("sdmRust") >= "0.2.3")
    input <- do.call(survey_input, as.list(args))
    cells <- index_grid(input)
    directory <- tempfile("pollock-index-")
    dir.create(directory)
    saveRDS(input, file.path(directory, "input.rds"))
    saveRDS(cells, file.path(directory, "grid.rds"))
    for (engine in c("sdmTMB", "sdmRust", "tinyVAST")) {
      for (age in c("younger", "older")) {
        status <- system2(file.path(R.home("bin"), "Rscript"),
          c("--vanilla", "scripts/benchmark-pollock-index.R", "--worker", engine, age, shQuote(directory)),
          env = paste0(threads, "=1"))
        stopifnot(status == 0L)
      }
    }
    summarize_indices(directory, input, cells, "results/bering-pollock-index")
  }
}
