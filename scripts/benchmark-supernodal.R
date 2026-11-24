# Run from the package root with the installed candidate and pinned sdmTMB.
# No arguments runs the three rotated trials in separate, serial R sessions.
args <- commandArgs(trailingOnly = TRUE)
out <- "results/ar1-supernodal"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
engines <- c("Rust", "sdmTMB", "Supernodal")
if (!length(args)) {
  unlink(file.path(out, "status.txt"))
  for (trial in 1:3) {
    order <- engines[(0:2 + trial - 1L) %% 3L + 1L]
    order <- append(order, "Rust-direct", after = c(3L, 0L, 2L)[trial])
    for (engine in order) {
      code <- system2(
        file.path(R.home("bin"), "Rscript"),
        c("--vanilla", "scripts/benchmark-supernodal.R", engine, trial)
      )
      stopifnot(code == 0L)
    }
  }
  args <- "summarize"
}
if (identical(args, "summarize")) {
  paths <- unlist(lapply(c(engines, "Rust-direct"), function(engine) {
    file.path(out, sprintf("%s-%d.rds", engine, 1:3))
  }))
  records <- lapply(paths, readRDS)
  timings <- do.call(rbind, lapply(records, "[[", "timing"))
  params <- do.call(rbind, lapply(records, "[[", "estimates"))
  ref <- records[[4L]] # first independent sdmTMB fit
  checks <- do.call(
    rbind,
    lapply(records, function(z) {
      stopifnot(
        identical(z$mesh_hash, ref$mesh_hash),
        identical(z$start, ref$start)
      )
      data.frame(
        engine = z$timing$engine,
        trial = z$timing$trial,
        nll_abs = abs(z$timing$nll - ref$timing$nll),
        parameter_abs = max(abs(z$estimates$value - ref$estimates$value)),
        rho_se_abs = abs(z$timing$rho_se - ref$timing$rho_se),
        field_abs = max(abs(z$effects - ref$effects)),
        fitted_link_abs = max(abs(z$link - ref$link))
      )
    })
  )
  stopifnot(
    all(checks$nll_abs < 1e-6),
    all(checks$parameter_abs < 1e-4),
    all(checks$rho_se_abs < 1e-4),
    all(checks$field_abs < 1e-4),
    all(checks$fitted_link_abs < 1e-4)
  )
  writeLines(ref$mesh_hash, file.path(out, "mesh.sha256"))
  for (name in c("timings", "params", "checks")) {
    write.csv(
      get(name),
      file.path(out, paste0(name, ".csv")),
      row.names = FALSE
    )
  }
  writeLines(
    sprintf(
      "%d fresh fits passed convergence, Hessian, estimate and fitted-field comparisons.",
      nrow(timings)
    ),
    file.path(out, "status.txt")
  )
  print(aggregate(
    cbind(full, optimization, rho, rho_se) ~ engine,
    timings,
    median
  ))
  quit()
}
stopifnot(
  length(args) == 2L,
  args[1] %in% c(engines, "Rust-direct"),
  as.integer(args[2]) %in% 1:3
)
engine <- args[1]
trial <- as.integer(args[2])
library(sdmRust)
stopifnot(as.character(packageVersion("sdmTMB")) == "1.2.0.9026")
clock <- function() unname(proc.time()[["elapsed"]])
fit <- function() {
  n_fn <- n_gr <- 0L
  set.seed(20261123)
  t0 <- clock()
  d <- sdmTMB::pcod
  f <- density ~ s(depth, k = 5)
  m <- sdmTMB::make_mesh(d, c("X", "Y"), cutoff = 7)
  r <- sdmTMB::sdmTMB(
    f,
    data = d,
    mesh = m,
    time = "year",
    extra_time = 2003:2017,
    family = sdmTMB::tweedie(),
    spatial = "off",
    spatiotemporal = "ar1",
    do_fit = FALSE
  )
  s <- r$tmb_obj
  keys <- c(
    "b_j",
    "bs",
    "ln_phi",
    "ln_kappa",
    "ln_tau_E",
    "thetaf",
    "ar1_phi",
    "ln_smooth_sigma"
  )
  ord <- match(keys, names(s$par))
  stopifnot(
    length(ord) == length(s$par),
    !anyNA(ord),
    ncol(m$A_st) == 357L,
    nrow(d) == 2143L,
    identical(as.integer(r$time_lu$time_from_data), 2003:2017)
  )
  start <- setNames(unname(s$par[ord]), keys)
  start[c("b_j", "ln_kappa", "ln_tau_E", "ln_phi", "ar1_phi")] <-
    c(log(mean(d$density)), log(sqrt(8) / 30), 1, log(2), qlogis(.7))
  lower <- r$lower[ord]
  upper <- r$upper[ord]
  if (engine == "sdmTMB") {
    upstream <- function(theta) {
      v <- s$par
      v[ord] <- theta
      v
    }
    o <- list(fn = function(t) as.numeric(s$fn(upstream(t))), gr = function(t) {
      as.numeric(s$gr(upstream(t)))[ord]
    })
  } else {
    p <- sdmRust:::sdmrust_prepare_laplace(
      f,
      d,
      sdmTMB::tweedie(),
      m,
      "off",
      r,
      "year",
      2003:2017,
      "ar1"
    )
    stopifnot(identical(as.integer(p$upstream_order), ord))
    o <- switch(
      engine,
      Rust = sdmrust_objective(p),
      Supernodal = sdmrust_objective(p, newton_solver = "supernodal"),
      `Rust-direct` = sdmRust:::sdmrust_laplace_objective(p, direct = TRUE)
    )
  }
  counted <- list(
    fn = function(t) {
      n_fn <<- n_fn + 1L
      o$fn(t)
    },
    gr = function(t) {
      n_gr <<- n_gr + 1L
      o$gr(t)
    }
  )
  t1 <- clock()
  opt <- sdmRust:::sdmrust_optimize(counted, unname(start), lower, upper)
  t2 <- clock()
  theta <- opt$par
  H <- optimHess(theta, o$fn, o$gr)
  min_eig <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
  score <- max(abs(o$gr(theta)))
  nll <- o$fn(theta)
  rho <- 2 * plogis(theta[7]) - 1
  se <- (1 - rho^2) / 2 * sqrt(solve(H)[7, 7])
  if (engine == "sdmTMB") {
    re <- s$env$parList()
    field <- as.numeric(re$epsilon_st)
    smooth <- as.numeric(unlist(re$b_smooth))
    effects <- c(field, smooth)
    # Project each observation onto its year's field at its original location.
    annual <- matrix(field, ncol = 15)
    projected <- as.matrix(m$A_st %*% annual)
    link <- as.numeric(
      r$tmb_data$X_ij[[1]] %*%
        theta[1] +
        r$tmb_data$Xs %*% theta[2] +
        r$tmb_data$Zs[[1]] %*% smooth
    ) +
      projected[cbind(seq_len(nrow(d)), r$tmb_data$year_i + 1L)]
    inner <- NA_real_
  } else {
    z <- o$diagnostics(theta)
    inner <- unname(z["inner_score"])
    effects <- numeric(p$m)
    effects[p$perm] <- z[-seq_len(length(theta) + 3L)]
    link <- as.numeric(p$X %*% theta[1:2] + p$B %*% effects)
    stopifnot(inner < 1e-9)
  }
  stopifnot(
    opt$convergence == 0L,
    score < 1e-4,
    min_eig > 0,
    is.finite(se),
    length(effects) == 5358L,
    length(link) == 2143L,
    all(is.finite(link))
  )
  t3 <- clock()
  list(
    timing = data.frame(
      engine,
      trial,
      vertices = ncol(m$A_st),
      years = 15,
      observations = nrow(d),
      latent = length(effects),
      setup = t1 - t0,
      optimization = t2 - t1,
      postfit = t3 - t2,
      full = t3 - t0,
      exit = opt$convergence,
      objective_calls = n_fn,
      gradient_calls = n_gr,
      max_gradient = score,
      min_hessian_eigenvalue = min_eig,
      inner_score = inner,
      nll,
      rho,
      rho_se = se
    ),
    estimates = data.frame(engine, trial, parameter = keys, value = theta),
    effects = effects,
    link = link,
    start = start,
    mesh_hash = digest::digest(list(m$mesh$loc, m$A_st), algo = "sha256")
  )
}
record <- fit()
print(record$timing, digits = 9)
saveRDS(record, file.path(out, sprintf("%s-%d.rds", engine, trial)))
if (engine == "sdmTMB" && trial == 1) {
  capture.output(sessionInfo(), file = file.path(out, "session.txt"))
}
