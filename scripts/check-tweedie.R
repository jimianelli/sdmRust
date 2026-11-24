library(sdmTMB)
library(RTMB)
library(sdmRust)
.sdmrust_C <- getFromNamespace('.sdmrust_C', 'sdmRust')

dir.create('results/tweedie', recursive = TRUE, showWarnings = FALSE)
# Cross-check the normalized distribution independently of the spatial model.
dens <- list()
for (y in c(0, 1e-5, 0.3, 2, 5000)) {
  for (power in c(1.1, 1.5, 1.9)) {
    for (phi in c(0.7, 14)) {
      t <- c(log(2.3), log(phi), qlogis(power - 1))
      obj <- RTMB::MakeADFun(
        function(t) {
          -RTMB::dtweedie(y, exp(t[1]), exp(t[2]), 1 + plogis(t[3]), log = TRUE)
        },
        t,
        silent = TRUE
      )
      z <- .sdmrust_C(
        'sdm_tweedie_density',
        y = as.double(y),
        eta = t[1],
        lp = t[2],
        tp = t[3],
        out = double(4),
        status = integer(1)
      )
      stopifnot(z$status == 0)
      er <- abs(z$out - c(obj$fn(t), obj$gr(t)))
      # Extreme cells have large scores, so use both absolute and scaled error.
      scaled <- max(er / (1 + abs(c(obj$fn(t), obj$gr(t)))))
      stopifnot(scaled < 1e-8)
      dens[[length(dens) + 1]] <- data.frame(
        y,
        power,
        phi,
        objective_abs = er[1],
        gradient_abs = max(er[-1]),
        scaled_error = scaled
      )
    }
  }
}
write.csv(
  do.call(rbind, dens),
  'results/tweedie/density-checks.csv',
  row.names = FALSE
)
cat('PASS: 30 zero/positive density cases and derivatives, powers 1.1--1.9\n')
# Guard invalid sparse metadata before entering numeric factorization.
# The factor CSC pointer validation must never slice malformed lengths.
source('scripts/check-inputs.R')
