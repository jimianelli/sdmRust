# Optional: installs the pinned reference into a project-local library.
# Run from sdmRust after cloning the source commit into ../sdmtmb-upstream.
lib <- normalizePath('.Rlib', mustWork = FALSE)
dir.create(lib, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
source_path <- '../sdmtmb-upstream'
expected <- '13c6cd3e58479bb8e42079cd782c6f73a22adb63'
actual <- system2(
  'git',
  c('-C', shQuote(source_path), 'rev-parse', 'HEAD'),
  stdout = TRUE
)
stopifnot(identical(actual, expected))
desc <- read.dcf(file.path(source_path, 'DESCRIPTION'))
deps <- trimws(gsub(
  '\\s*\\(.*?\\)',
  '',
  unlist(strsplit(desc[1, 'Imports'], ','))
))
missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing, lib = lib, repos = 'https://cloud.r-project.org')
}
install.packages(source_path, repos = NULL, type = 'source', lib = lib)
stopifnot(
  requireNamespace('sdmTMB', quietly = TRUE),
  as.character(packageVersion('sdmTMB')) == '1.2.0.9026'
)
