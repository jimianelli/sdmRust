# Run from the repository root. Install the two source versions in separate R libraries.
source("scripts/benchmark-pollock-index.R")

speed_worker <- function(input, cells, age, trial, directory) {
  for (pkg in engines) {
    loadNamespace(pkg)
  }
  version <- as.character(packageVersion("sdmRust"))
  stopifnot(all(Sys.getenv(threads) == "1"))
  grid <- tidyr::crossing(Year = input$years, cells)
  clock <- function() unname(proc.time()[["elapsed"]])
  gc()
  set.seed(20261125)
  start <- clock()
  fit <- index_fit("sdmRust", age, input)
  fit_time <- clock() - start
  idx <- sdmRust::sdmrust_index(
    fit,
    grid,
    grid$area_km2 * 1e-7,
    bias_correct = TRUE
  )
  total <- clock() - start
  g <- max(abs(fit$objective$gr(fit$model$par)))
  eig <- min(eigen(fit$hessian, symmetric = TRUE, only.values = TRUE)$values)
  stopifnot(
    fit$model$convergence == 0L,
    g < 1e-4,
    eig > 0,
    all(idx$se > 0),
    identical(as.integer(idx$Year), input$years)
  )
  row <- data.frame(
    version,
    age,
    trial,
    fit_seconds = fit_time,
    index_seconds = total - fit_time,
    total_seconds = total,
    nll = fit$model$objective,
    rho = fit$rho,
    convergence = fit$model$convergence,
    max_gradient = g,
    min_eigen = eig
  )
  # Profile a nearby point after the timed fit and index. Seed each build at
  # the same published parameter vector in a fresh objective.
  ref <- read.csv("results/bering-pollock-ar1/fits.csv") |>
    filter(engine == "sdmRust", .data$age == .env$age, .data$trial == 1L)
  lk <- log(sqrt(8) / ref$range_km)
  theta <- c(
    ref$intercept,
    log(ref$dispersion),
    lk,
    -log(ref$field_sd * sqrt(4 * pi)) - lk,
    qlogis(ref$power - 1),
    2 * atanh(ref$rho)
  )
  objective <- sdmRust::sdmrust_objective(fit$objective$prepared)
  objective$diagnostics(theta)
  probe <- theta + 0.005
  tick <- clock()
  diag <- objective$diagnostics(probe)
  probe_time <- clock() - tick
  profile <- data.frame(
    version,
    age,
    trial,
    probe_seconds = probe_time,
    inner_steps = unname(diag[length(theta) + 3L]),
    t(objective$profile())
  )
  stopifnot(abs(diag[length(theta) + 2L]) < 1e-9)
  saveRDS(
    list(
      row = row,
      theta = fit$model$par,
      index = idx,
      fitted = predict(fit),
      profile = profile,
      probe = unname(diag[seq_len(length(theta) + 1L)])
    ),
    file.path(directory, sprintf("%s-%s-%d.rds", version, age, trial))
  )
  print(row)
}

speed_schedule <- function() {
  # Balance which build runs first across the six age-by-trial pairs.
  plan <- expand.grid(
    age = c("younger", "older"),
    trial = 1:3,
    stringsAsFactors = FALSE
  )
  bind_rows(lapply(seq_len(nrow(plan)), function(i) {
    version <- c("0.2.3", "0.2.4")
    if (i %% 2L == 0L) {
      version <- rev(version)
    }
    data.frame(plan[i, ], version, row.names = NULL)
  }))
}

summarize_speed <- function(directory, out, plan) {
  runs <- lapply(seq_len(nrow(plan)), function(i) {
    with(
      plan[i, ],
      readRDS(file.path(
        directory,
        sprintf("%s-%s-%d.rds", version, age, trial)
      ))
    )
  })
  reference <- read.csv("results/bering-pollock-index/annual.csv") |>
    filter(engine == "sdmTMB")
  fits <- bind_rows(lapply(runs, "[[", "row"))
  stopifnot(
    nrow(fits) == 12L,
    all(
      fits$version == plan$version,
      fits$age == plan$age,
      fits$trial == plan$trial,
      fits$convergence == 0,
      fits$max_gradient < 1e-4,
      fits$min_eigen > 0
    )
  )
  for (i in seq_along(runs)) {
    x <- runs[[i]]
    old <- runs[[which(
      fits$version == "0.2.3" &
        fits$age == fits$age[i] &
        fits$trial == fits$trial[i]
    )]]
    y <- reference[reference$age == fits$age[i], ]
    stopifnot(identical(as.integer(x$index$Year), as.integer(y$Year)))
    fits$nll_diff[i] <- abs(x$row$nll - old$row$nll)
    fits$max_parameter_diff[i] <- max(abs(x$theta - old$theta))
    fits$max_log_density_diff[i] <- max(abs(log(x$fitted / old$fitted)))
    fits$max_probe_nll_diff[i] <- abs(x$probe[1L] - old$probe[1L])
    fits$max_probe_score_diff[i] <- max(abs(x$probe[-1L] - old$probe[-1L]))
    fits$max_plugin_relative_diff[i] <- max(abs(
      x$index$plugin / y$plugin_Mt - 1
    ))
    fits$max_corrected_relative_diff[i] <- max(abs(
      x$index$estimate / y$epsilon_Mt - 1
    ))
    fits$max_se_relative_diff[i] <- max(abs(x$index$se / y$se_Mt - 1))
  }
  stopifnot(all(
    fits$nll_diff < 1e-5,
    fits$max_parameter_diff < 1e-5,
    fits$max_log_density_diff < 1e-4,
    fits$max_probe_nll_diff < 1e-5,
    fits$max_probe_score_diff < 1e-5,
    fits$max_plugin_relative_diff < 1e-5,
    fits$max_corrected_relative_diff < 1e-5,
    fits$max_se_relative_diff < 1e-5
  ))
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  write.csv(fits, file.path(out, "fits.csv"), row.names = FALSE)
  write.csv(
    bind_rows(lapply(runs, "[[", "profile")),
    file.path(out, "profile.csv"),
    row.names = FALSE
  )
  writeLines(
    c(
      R.version.string,
      R.version$platform,
      sessionInfo()$running,
      paste("Thread limits", paste(threads, collapse = ", "), "= 1"),
      vapply(
        c("sdmTMB", "Matrix", "TMB", "fmesher"),
        function(p) paste(p, packageVersion(p)),
        character(1)
      )
    ),
    file.path(out, "environment.txt")
  )
  print(summarise(
    fits,
    fit = median(fit_seconds),
    total = median(total_seconds),
    .by = c(age, version)
  ))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) == 5L && args[1] == "--worker") {
    directory <- args[5]
    stopifnot(as.character(packageVersion("sdmRust")) == args[2])
    speed_worker(
      readRDS(file.path(directory, "input.rds")),
      readRDS(file.path(directory, "grid.rds")),
      args[3],
      as.integer(args[4]),
      directory
    )
  } else {
    if (!length(args) %in% c(0L, 2L)) {
      stop("Supply the survey RDA and weights CSV together, or neither")
    }
    baseline <- Sys.getenv("SDMRUST_BASELINE_LIB")
    if (!dir.exists(baseline)) {
      stop("Set SDMRUST_BASELINE_LIB to a library containing sdmRust 0.2.3")
    }
    current <- dirname(find.package("sdmRust"))
    stopifnot(as.character(packageVersion("sdmRust")) == "0.2.4")
    input <- do.call(survey_input, as.list(args))
    directory <- tempfile("pollock-fit-speed-")
    dir.create(directory)
    saveRDS(input, file.path(directory, "input.rds"))
    saveRDS(index_grid(input), file.path(directory, "grid.rds"))
    plan <- speed_schedule()
    for (i in seq_len(nrow(plan))) {
      row <- plan[i, ]
      lib <- if (row$version == "0.2.3") baseline else current
      library_path <- paste(c(lib, .libPaths()), collapse = .Platform$path.sep)
      status <- system2(
        file.path(R.home("bin"), "Rscript"),
        c(
          "--vanilla",
          "scripts/benchmark-pollock-fit-speed.R",
          "--worker",
          row$version,
          row$age,
          row$trial,
          shQuote(directory)
        ),
        env = c(paste0(threads, "=1"), paste0("R_LIBS=", shQuote(library_path)))
      )
      stopifnot(status == 0L)
    }
    summarize_speed(directory, "results/bering-pollock-fit-speed", plan)
  }
}
