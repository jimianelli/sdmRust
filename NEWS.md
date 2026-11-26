# sdmRust 0.2.4

* Stationary Tweedie AR(1) fits now use one adjoint solve for the marginal gradient. Sparse factorization and its log-determinant gradient use contiguous row runs when the factor pattern supports them.

# sdmRust 0.2.3

* `sdmrust_index()` computes annual area-weighted totals, generalized delta standard errors and optional epsilon bias correction for intercept-only stationary Tweedie AR(1) fits.

# sdmRust 0.2.2

* Stationary Tweedie AR(1) fits now start the spatial range at the survey scale and use the registered native interface to pass the sparse arrays without copying them on each evaluation.

# sdmRust 0.2.1

* Spatial Tweedie fits now initialize range from the survey coordinates and field SD at one when using automatic starts.
* Tweedie likelihood evaluations reuse log-gamma terms and their derivatives across observations at fixed parameters. On the 2023 Bering Sea pollock example, repeat fits fell from 274.5 to 84.0 ms for ages 1–3 and from 363.5 to 86.5 ms for ages 4–15.

# sdmRust 0.2.0

* Stationary Tweedie AR(1) fits reuse the last converged field and exploit the spatial and temporal structure of the prior. The forecasting companion reports matched Pacific cod timings.
* Added an installable R package with registered native routines, local Git repository, help pages, and companion vignettes with comparison tables.
* `sdmRust()` defaults to sparse spatial factorization and supports Tweedie/log models with one spatial field and an optional univariate smoother.
* `predict()` returns fitted Tweedie means including the conditional spatial and smoother effects.
