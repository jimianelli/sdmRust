# Development and compatibility

The package depends on the pinned sdmTMB API for formula, mesh and smoother
preparation. Benchmarks use commit 13c6cd3e58479bb8e42079cd782c6f73a22adb63.
`bootstrap.R` verifies this commit before installing the reference. The package
allows later sdmTMB versions, but their internal preparation layout must be
revalidated before using the Tweedie importer.

The Rust numerical objective does not call RTMB/TMB. Symbolic sparse ordering
is supplied by R/Matrix. The static Rust library and C registration shim are
built by `src/Makevars`. Registered native symbols are cached on first use,
and only the package wrapper should call the internal native interface.

All 51 original upstream help files are installed as reference snapshots.
`upstream_help()` prints these files. Installed API help describes implemented
functions. All 26 companion vignettes have functionality and measured comparison
tables. Reference chunks are literal code for upstream use; only the two core
companions execute the validated Rust Tweedie spatial-smoother example.

Run `scripts/generate-vignettes.py` after updating the pinned reference snapshots.
Run Air over R source/tests/scripts and rustfmt over the Cargo project after
changes. Regenerate API help with roxygen2. The root Quarto report is independent
of package vignette builds and reads measured CSV files while fitting a fresh
installed-package example in its own R session.

The current package is local research software. Production release still needs
broader scientific validation, more boundary-case tests, platform CI, predictive
uncertainty, and explicit policies for unsupported sdmTMB model structures.
