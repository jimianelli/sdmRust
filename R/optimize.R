sdmrust_optimize <- function(obj, start, lower = -Inf, upper = Inf) {
  fn <- function(t) tryCatch(obj$fn(t), error = function(e) 1e50)
  gr <- function(t) tryCatch(obj$gr(t), error = function(e) rep(0, length(t)))
  opt <- nlminb(
    start,
    fn,
    gr,
    lower = lower,
    upper = upper,
    control = list(eval.max = 1000L, iter.max = 1000L, rel.tol = 1e-12)
  )
  initial <- opt$convergence
  for (i in seq_len(4L)) {
    g <- obj$gr(opt$par)
    if (max(abs(g)) < 1e-6) {
      break
    }
    H <- optimHess(opt$par, obj$fn, obj$gr)
    step <- solve(H, g)
    candidate <- opt$par - step
    if (
      any(candidate < lower | candidate > upper) ||
        fn(candidate) > fn(opt$par) + 1e-8
    ) {
      break
    }
    opt$par <- candidate
  }
  opt <- nlminb(
    opt$par,
    fn,
    gr,
    lower = lower,
    upper = upper,
    control = list(eval.max = 1000L, iter.max = 1000L, rel.tol = 1e-10)
  )
  opt$initial_convergence <- initial
  opt$objective <- obj$fn(opt$par)
  opt
}
