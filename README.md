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
broader spatiotemporal, delta, prior, and multivariate index methods remain pending.

## Shared spatial Laplace prototype

Gaussian and Tweedie can use the same Rust observation-derivative, sparse
factor, latent-mode and marginal-gradient machinery. Select `backend =
"laplace"` to compare it to Gaussian's default specialized sparse path.
Tweedie uses the shared engine by default and still supports one univariate
penalized smoother. This is a structured spatial model engine, not a general
TMB replacement. The follow-up timings and maintenance trade-offs are in
`report.html` and `results/laplace/`.

## Experimental stationary Tweedie AR(1)

```r
m <- make_mesh(sdmTMB::pcod, c("X", "Y"), cutoff = 10)
f <- sdmRust(density ~ s(depth, k = 5), sdmTMB::pcod, tweedie(), m,
             spatial = "off", time = "year", extra_time = 2003:2017,
             spatiotemporal = "ar1")
f$rho
```

The prototype requires consecutive numeric years (put unsampled years in
`extra_time`) and exactly one time-varying spatial field. It reuses the
Tweedie likelihood, sparse Laplace engine and derivative code. Prediction
is conditional at the training locations only. On the 2,143-observation
Pacific cod example, median optimization took 18.8 s with sdmRust and 45.5 s
with sdmTMB. Both estimated an annual correlation of 0.740 (SE 0.055).
The report documents the prior determinant, warm starts, and sparse
derivatives. Raw measurements are in `results/ar1-speed/`.

Set `newton_solver = "supernodal"` in the same call to use Matrix's CHOLMOD
factorization for the annual-field Newton steps. Rust still evaluates the
Tweedie likelihood and Laplace derivatives. The report includes full-fit times
and estimates for both Newton solvers and sdmTMB. [Read the larger-mesh comparison](https://jimianelli.github.io/sdmRust/#sec-supernodal)

For an intercept-only stationary Tweedie AR(1) fit, `sdmrust_index(fit, grid, area, bias_correct = TRUE)` returns annual area-weighted totals and generalized delta standard errors on the response scale. The epsilon correction changes the point estimates. For pollock density in kg/ha, `area = grid$area_km2 * 1e-7` gives million metric tonnes. [Annual estimates and timing comparison](https://jimianelli.github.io/sdmRust/#sec-pollock-index)

Release 0.2.4 accelerates the stationary AR(1) fit itself. It groups consecutive rows in sparse factor updates and uses one sparse solve to differentiate the marginal likelihood across all fitted parameters. [Complete pollock fit and index timings](https://jimianelli.github.io/sdmRust/#sec-pollock-fit-speed)

## Documentation

The 2023 Bering Sea pollock example uses AKsf and GMT to contour survey-derived
biomass and sdmRust spatial Tweedie fits. Both figures compare ages 1–3 and 4–15
using tinyVAST observations from 492 locations, survey weights at age and a common
blue–white–red factor scale centered on 10 kg/ha for ages 1–3 and 100 kg/ha for ages 4–15. [View the maps and reproduction script](https://jimianelli.github.io/sdmRust/#sec-bering-pollock-maps)

The same two models were timed in sdmRust 0.2.0 and 0.2.1, tinyVAST and sdmTMB.
Eight trials per package and age group measure full fits, with a separate profile
of the spatial starting values and Tweedie density calculation. [Compare pollock fit times and estimates](https://jimianelli.github.io/sdmRust/#sec-bering-pollock-speed)

The full tinyVAST pollock survey series covers 16,503 station-years from 1982 through 2023. The AR(1) comparison fits both age groups and retains 2020 as a latent year. [Compare full-series timings, estimates and first-year assumptions](https://jimianelli.github.io/sdmRust/#sec-pollock-ar1)

* `report.qmd` and `report.html`: methods, validation, current timings and limits.
* [Simulated SPDE with spatial random effects](https://jimianelli.github.io/sdmRust/simulated-spde.html)
  collects archived Gaussian and Poisson simulation benchmarks from an
  independent Rust prototype compared with TMB.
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
cargo build --release --offline
Rscript --vanilla scripts/benchmark-laplace.R
Rscript --vanilla scripts/benchmark-ar1.R
Rscript --vanilla scripts/profile-ar1.R
Rscript --vanilla scripts/benchmark-supernodal.R
Rscript --vanilla scripts/benchmark-supernodal-api.R
Rscript --vanilla -e 'testthat::test_local()'
R CMD build .
R CMD check --no-manual sdmRust_0.2.4.tar.gz
quarto render report.qmd
```

Set `R_LIBS` for a custom library. Raw trials, convergence/gradient checks,
Hessian eigenvalues and toolchain records are in `results/`. Timing comparisons
measure specific implementations, rather than an isolated language effect.

sdmRust is licensed under GPL-3. [Upstream attribution](inst/upstream/COPYRIGHTS)

To install from GitHub with the companion vignettes, clone the repository and
build the source package against the pinned sdmTMB revision.

```sh
gh repo clone jimianelli/sdmRust
cd sdmRust
git clone https://github.com/sdmTMB/sdmTMB.git ../sdmtmb-upstream
git -C ../sdmtmb-upstream checkout 13c6cd3e58479bb8e42079cd782c6f73a22adb63
Rscript scripts/bootstrap.R
R_LIBS="$PWD/.Rlib" R CMD build .
R_LIBS="$PWD/.Rlib" R CMD INSTALL --library=.Rlib sdmRust_0.2.4.tar.gz
```

Reuse an existing sibling checkout after verifying its commit. `bootstrap.R`
installs into `.Rlib` without changing the system R library. Supply `R_LIBS`
when clean R sessions need that library. Stable Rust/Cargo must be on PATH.

To open the installed vignettes from the repository root, run the following in R.

```r
.libPaths(c(normalizePath('.Rlib'), .libPaths()))
library(sdmRust)
browseVignettes('sdmRust')
```
