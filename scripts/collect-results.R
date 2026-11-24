library(dplyr)
sparse <- read.csv('results/sparse/median.csv')
tw <- read.csv('results/tweedie/median.csv')
bin <- read.csv('results/binomial/median.csv')
all <- bind_rows(sparse, tw, bin)
dir.create('inst/benchmarks', recursive = TRUE, showWarnings = FALSE)
write.csv(all, 'inst/benchmarks/median.csv', row.names = FALSE)
for (folder in c('sparse', 'tweedie', 'binomial')) {
  stopifnot(file.exists(file.path('results', folder, 'status.txt')))
  for (file in c('checks.csv', 'setup.csv', 'session.txt', 'status.txt')) {
    src <- file.path('results', folder, file)
    if (file.exists(src)) {
      file.copy(
        src,
        file.path('inst/benchmarks', paste0(folder, '-', file)),
        overwrite = TRUE
      )
    }
  }
}
writeLines(
  c(
    'Measured on 2026-11-23. Installed sdmRust 0.2.0, pinned sdmTMB 1.2.0.9026.',
    'Optimization excludes formula/mesh preparation and uncertainty; numeric evaluation includes native bridge costs.',
    'Rust sparse is the default backend. Dense Gaussian remains a validation oracle.',
    'Raw trials and machine details are in the repository results directory.'
  ),
  'inst/benchmarks/README.txt'
)
