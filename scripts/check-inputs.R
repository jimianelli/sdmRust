library(sdmTMB)
source('R/tweedie.R')
source('R/bridge.R')
source('R/native.R')
source('R/optimize.R')
sdmrust_load()
rejects <- function(expr) {
  stopifnot(inherits(try(force(expr), silent = TRUE), 'try-error'))
}
rejects(sdmrust_prepare(density ~ depth, pcod_2011, tweedie()))
rejects(sdmrust_prepare(
  density ~ depth,
  pcod_2011,
  binomial(),
  spatial = 'off'
))
bad <- pcod_2011
bad$depth[1] <- NA_real_
rejects(sdmrust_prepare(present ~ depth, bad, binomial(), spatial = 'off'))
mesh <- make_mesh(pcod_2011, c('X', 'Y'), cutoff = 20)
rejects(sdmrust_prepare(
  log1p(density) ~ depth,
  pcod_2011[nrow(pcod_2011):1, ],
  gaussian(),
  mesh
))
rejects(sdmrust_prepare(
  present ~ depth + offset(depth),
  pcod_2011,
  binomial(),
  spatial = 'off'
))
d <- sdmrust_prepare(present ~ depth, pcod_2011, binomial(), spatial = 'off')
o <- sdmrust_objective(d)
rejects(o$fn(c(0, NA_real_)))
# Extreme logits must remain finite, unlike naive exp(eta)/(1+exp(eta)).
stopifnot(
  all(is.finite(o$evaluate(c(1000, 0)))),
  all(is.finite(o$evaluate(c(-1000, 0))))
)
cat(
  'PASS: unsupported families, invalid response, missingness, row order, offsets, invalid parameters, extreme logits\n'
)

# Exercise the public sparse fitting wrapper and malformed ABI pattern.
spdata <- transform(pcod_2011, depth_scaled = depth / 100)
spform <- log1p(density) ~ depth_scaled
rejects(sdmrust_prepare(
  spform,
  spdata[nrow(spdata):1, ],
  mesh = mesh,
  backend = 'sparse'
))
sfit <- sdmRust(spform, spdata, mesh = mesh, backend = 'sparse')
dfit <- sdmRust(spform, spdata, mesh = mesh, backend = 'dense')
stopifnot(
  max(abs(sfit$model$par - dfit$model$par)) < 1e-4,
  max(abs(predict(sfit) - predict(dfit))) < 1e-4
)
malformed <- sfit$objective$prepared
malformed$pattern[1] <- -1L
rejects(sdmrust_objective(malformed)$evaluate(sfit$model$par))
cat(
  'PASS: sparse public fitting wrapper, prediction, row-order guard, and malformed pattern rejection\n'
)
