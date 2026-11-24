# sdmRust

An R package with a Rust numerical backend for Bernoulli regression, Gaussian
spatial models, and Tweedie spatial models with an optional univariate smoother.
The default spatial backend uses sparse Cholesky. A dense Gaussian backend is
retained as a correctness oracle. This remains a subset of sdmTMB.

## Install

Requires R, a C compiler, and stable Rust/Cargo on PATH. Install the pinned
sdmTMB reference and its dependencies first (see `scripts/bootstrap.R`).

```sh
R CMD INSTALL .
```

The package builds the Rust static library offline; it has no external Rust
crate dependencies. Linux and macOS build rules are supplied. Windows build
support has not been verified. No network access occurs during package installation.

```r
library(sdmRust)
data(pcod_2011, package='sdmRust')
mesh <- make_mesh(pcod_2011, c('X', 'Y'), cutoff=20)
fit <- sdmRust(density ~ s(depth), data=pcod_2011,
               mesh=mesh, family=tweedie(link='log'))
coef(fit)
head(predict(fit))
benchmark_comparison()
```

Formula processing, mesh construction, and Tweedie smoother preparation reuse
sdmTMB. The Rust objective itself computes the density, conditional random-effect
mode, sparse numeric factors, marginal objective, and gradients without calling
TMB. Standard errors for predictions, new-location spatial prediction, and the
broader spatiotemporal, delta, prior, and derived-index methods remain pending.

## Documentation

* `report.qmd` and `report.html`: methods, validation, current timings and limits.
* `browseVignettes('sdmRust')`: 26 sdmTMB companion vignettes, each with a
  functionality comparison and measured sdmTMB/sdmRust table. Core vignettes run
  the Tweedie model. Pending topics retain clearly labelled upstream reference text.
* `?sdmRust`, `?predict.sdmRust`, `?make_mesh`, `?tweedie`: installed API help.
* `upstream_help("sdmTMB")` and `system.file('upstream', package='sdmRust')`: unchanged upstream help and vignette
  source snapshots, GPL-3, with attribution. Shared example data and their help
  are included unchanged. Reference snapshots do not imply Rust feature parity.

## Reproduce

From the repository root, with an installed package and pinned sdmTMB:

```sh
cargo test --offline
Rscript --vanilla scripts/benchmark.R
Rscript --vanilla -e 'testthat::test_local()'
R CMD build .
R CMD check --no-manual sdmRust_0.2.0.tar.gz
quarto render report.qmd
```

Set `R_LIBS` for a custom library. Raw trials, convergence/gradient checks,
Hessian eigenvalues and toolchain records are in `results/`. Timing comparisons
measure specific implementations, rather than an isolated language effect.

The repository is local; no remote was created. The maintainer identity follows
the local Git author configuration.
License: GPL-3. Upstream material is credited in `inst/upstream/COPYRIGHTS`.

For a new checkout, prepare the pinned upstream dependency with:

```sh
git clone https://github.com/sdmTMB/sdmTMB.git ../sdmtmb-upstream
git -C ../sdmtmb-upstream checkout 13c6cd3e58479bb8e42079cd782c6f73a22adb63
Rscript scripts/bootstrap.R
R_LIBS="$PWD/.Rlib" R CMD INSTALL .
```

Reuse an existing sibling checkout after verifying its commit. `bootstrap.R`
installs into `.Rlib` without changing the system R library. Supply `R_LIBS`
when clean R sessions need that library. Stable Rust/Cargo must be on PATH.

The checked archive is also installed in this checkout's `.Rlib`, alongside the
pinned reference and its additional dependency. From the repository in R:

```r
.libPaths(c(normalizePath('.Rlib'), .libPaths()))
library(sdmRust)
browseVignettes('sdmRust')
```
