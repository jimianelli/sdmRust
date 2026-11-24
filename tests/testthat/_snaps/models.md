# unsupported and misaligned data are rejected

    Code
      sdmRust(density ~ depth, d, poisson(), mesh)
    Condition
      Error in `sdmrust_prepare()`:
      ! Supported: Bernoulli/logit without fields; Gaussian/identity or Tweedie/log with an isotropic spatial field

---

    Code
      sdmRust(log1p(density) ~ depth, d[nrow(d):1, ], mesh = mesh)
    Condition
      Error in `sdmrust_prepare()`:
      ! Mesh observation coordinates must match data rows exactly; rebuild mesh after subsetting or reordering

