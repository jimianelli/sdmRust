library(sdmTMB)
library(sdmRust)
set.seed(20261123)
out <- 'results/binomial'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, 'status.txt'))
d <- sdmRust::sdmrust_prepare(
  present ~ poly(log(depth)),
  sdmTMB::pcod_2011,
  binomial(),
  spatial = 'off'
)
o <- sdmRust::sdmrust_objective(d)
r <- sdmTMB::sdmTMB(
  present ~ poly(log(depth)),
  data = sdmTMB::pcod_2011,
  family = binomial(),
  spatial = 'off'
)
ref <- list(fn = r$tmb_obj$fn, gr = function(t) as.numeric(r$tmb_obj$gr(t)))
ref$evaluate <- function(t) c(ref$fn(t), ref$gr(t))
objs <- list('Rust sparse' = o, sdmTMB = ref)
fitfun <- getFromNamespace('sdmrust_optimize', 'sdmRust')
time <- function(expr) {
  unname(system.time(force(expr), gcFirst = FALSE)['elapsed'])
}
times <- list()
checks <- list()
for (trial in 1:5) {
  for (engine in if (trial %% 2) names(objs) else rev(names(objs))) {
    gc()
    sec <- time(
      for (i in 1:100) {
        f <- fitfun(objs[[engine]], c(0, 0))
      }
    ) /
      100
    times[[length(times) + 1]] <- data.frame(
      case = 'documented-binomial',
      phase = 'optimization',
      engine,
      trial,
      observations = d$n,
      vertices = 0L,
      seconds = sec
    )
    checks[[engine]] <- data.frame(
      engine,
      optimizer_exit = f$convergence,
      gradient = max(abs(objs[[engine]]$gr(f$par)))
    )
    stopifnot(f$convergence == 0, max(abs(objs[[engine]]$gr(f$par))) < 1e-4)
  }
}
pts <- c(
  list(r$model$par),
  replicate(4, r$model$par + rnorm(2, sd = .02), simplify = FALSE)
)
stopifnot(max(abs(o$evaluate(pts[[2]]) - ref$evaluate(pts[[2]]))) < 1e-8)
for (trial in 1:7) {
  for (engine in if (trial %% 2) names(objs) else rev(names(objs))) {
    gc()
    sec <- time(
      for (i in 1:10000) {
        objs[[engine]]$evaluate(pts[[1 + i %% 5]])
      }
    ) /
      10000
    times[[length(times) + 1]] <- data.frame(
      case = 'documented-binomial',
      phase = 'objective + gradient',
      engine,
      trial,
      observations = d$n,
      vertices = 0L,
      seconds = sec
    )
  }
}
times <- do.call(rbind, times)
med <- aggregate(
  seconds ~ case + phase + engine + observations + vertices,
  times,
  median
)
write.csv(times, file.path(out, 'timings.csv'), row.names = FALSE)
write.csv(med, file.path(out, 'median.csv'), row.names = FALSE)
write.csv(
  do.call(rbind, checks),
  file.path(out, 'checks.csv'),
  row.names = FALSE
)
writeLines(
  'Documented binomial example checks passed.',
  file.path(out, 'status.txt')
)
