# Run from the repository root after installing the package. Each benchmark
# uses the installed package, registered native routines and pinned reference.
Sys.setenv(SDMRUST_INSTALLED = 'true')
for (script in c(
  'benchmark-sparse.R',
  'benchmark-tweedie.R',
  'benchmark-binomial.R'
)) {
  sys.source(
    file.path('scripts', script),
    envir = new.env(parent = globalenv())
  )
}
source('scripts/collect-results.R')
