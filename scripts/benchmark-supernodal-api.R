# One additional default public-API fit per engine. Run after benchmark-supernodal.R.
out <- "results/ar1-supernodal"
engines <- c("Rust", "Supernodal", "sdmTMB")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  for (engine in engines) {
    code <- system2(
      file.path(R.home("bin"), "Rscript"),
      c("--vanilla", "scripts/benchmark-supernodal-api.R", engine)
    )
    stopifnot(code == 0L)
  }
  rows <- lapply(engines, function(engine) {
    readRDS(file.path(out, paste0("api-", engine, ".rds")))
  })
  tab <- do.call(rbind, rows)
  write.csv(tab, file.path(out, "public-api.csv"), row.names = FALSE)
  print(tab)
  quit()
}
stopifnot(
  length(args) == 1L,
  args %in% engines,
  file.exists(file.path(out, "status.txt"))
)
library(sdmRust)
engine <- args[[1]]
set.seed(20261123)
t0 <- proc.time()[["elapsed"]]
d <- sdmTMB::pcod
m <- sdmTMB::make_mesh(d, c("X", "Y"), cutoff = 7)
spec <- list(
  formula = density ~ s(depth, k = 5),
  data = d,
  mesh = m,
  family = sdmTMB::tweedie(),
  spatial = "off",
  time = "year",
  extra_time = 2003:2017,
  spatiotemporal = "ar1"
)
if (engine == "sdmTMB") {
  fit <- do.call(sdmTMB::sdmTMB, spec)
} else {
  spec$newton_solver <- if (engine == "Supernodal") "supernodal" else "rust"
  fit <- do.call(sdmRust::sdmRust, spec)
}
elapsed <- proc.time()[["elapsed"]] - t0
opt <- fit$model
if (engine == "sdmTMB") {
  j <- match("ar1_phi", names(opt$par))
  score <- max(abs(fit$tmb_obj$gr(opt$par)))
  variance <- fit$sd_report$cov.fixed[j, j]
} else {
  j <- fit$objective$prepared$p + 5L
  score <- fit$max_gradient
  variance <- solve(fit$hessian)[j, j]
}
rho <- 2 * plogis(opt$par[j]) - 1
se <- (1 - rho^2) / 2 * sqrt(variance)
ref <- read.csv(file.path(out, "timings.csv"))[1L, ]
row <- data.frame(
  engine,
  seconds = elapsed,
  exit = opt$convergence,
  max_gradient = score,
  pd_hessian = isTRUE(fit$pos_def_hessian),
  nll = opt$objective,
  rho,
  rho_se = se
)
print(row, digits = 10)
stopifnot(
  row$exit == 0L,
  row$max_gradient < 1e-4,
  row$pd_hessian,
  abs(row$nll - ref$nll) < 1e-5,
  abs(rho - ref$rho) < 1e-5,
  abs(se - ref$rho_se) < 1e-5
)
saveRDS(row, file.path(out, paste0("api-", engine, ".rds")))
