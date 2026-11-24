"""Build clearly labelled companion vignettes from the pinned GPL-3 snapshots."""
from pathlib import Path
import re, shutil
root = Path(__file__).resolve().parent.parent
up = root / 'inst/upstream/vignettes'
source_files = sorted(up.rglob('*.Rmd'))
rows = []
partial = {'basic-intro': 'Implemented: Bernoulli, Gaussian spatial, Tweedie spatial with one smoother',
           'model-description': 'Implemented subset: isotropic spatial field; exact Gaussian and Tweedie Laplace',
           'forecasting': 'Experimental stationary Tweedie AR(1) fitting; forecasting and prediction intervals are pending',
           'pretty-plots': 'Partial: fitted means; new-location spatial predictions pending',
           'visreg': 'Pending: visreg method integration', 'ggeffects': 'Pending: ggeffects method integration'}
for src in source_files:
    name = src.stem
    original = src.read_text()
    parts = original.split('---', 2)
    title = re.search(r'^title:\s*["\']?(.*?)["\']?\s*$', parts[1], re.M).group(1)
    body = parts[2]
    status = partial.get(name, 'Pending: this topic has no validated Rust implementation')
    # Reference code is literal, never an unevaluated claim of an executed port.
    body = re.sub(r'^```\{r[^\n]*\}', '```r', body, flags=re.M)
    body = re.sub(r'`r ([^`]+)`', r'`\1`', body)
    body = body.replace('../refs.bib', 'refs.bib').replace('../mee.csl', 'mee.csl')
    yaml = f'''---
title: "sdmRust companion: {title.replace('"', '')}"
output:
  rmarkdown::html_vignette:
    toc: true
bibliography: refs.bib
csl: mee.csl
vignette: >
  %\\VignetteIndexEntry{{sdmRust companion: {title}}}
  %\\VignetteEngine{{knitr::rmarkdown}}
  %\\VignetteEncoding{{UTF-8}}
---

'''
    intro = f'''## sdmTMB and sdmRust comparison

| Aspect | sdmTMB | sdmRust 0.2.0 |
|:--|:--|:--|
| This topic | Upstream implementation and examples below | {status} |
| Numerical backend | RTMB/TMB sparse automatic differentiation | Rust sparse numeric Cholesky, likelihood and Laplace derivatives |
| Formula and mesh preparation | Native upstream preparation | Reused upstream conventions; Tweedie smoother preparation currently depends on sdmTMB |
| Validated distributions | Broad family support | Bernoulli/logit without fields; Gaussian/identity and Tweedie/log spatial models |
| Uncertainty and derived indices | Upstream methods | Fixed-effect Hessian checks; predictive uncertainty and index methods pending |

'''
    comparison = f'''The measured table compares the **validated Tweedie spatial-smoother examples**.
For a pending topic it is a common benchmark, not a performance claim for that topic.
Times are local measurements; optimization excludes preparation and uncertainty.

```{{r comparison, echo=FALSE, message=FALSE}}
bench <- sdmRust::benchmark_comparison()
bench <- bench[bench$phase == 'objective + gradient' &
                 bench$case %in% c('help-tweedie', 'readme-tweedie'), ]
a <- bench[bench$engine == 'sdmTMB', c('case', 'seconds')]
b <- bench[bench$engine == 'Rust sparse', c('case', 'seconds')]
names(a)[2] <- 'sdmTMB_ms'; names(b)[2] <- 'sdmRust_ms'
tab <- merge(a, b, by='case')
tab$sdmTMB_ms <- 1000*tab$sdmTMB_ms; tab$sdmRust_ms <- 1000*tab$sdmRust_ms
gt::fmt_number(gt::gt(tab), columns=c('sdmTMB_ms','sdmRust_ms'), decimals=3)
```

'''
    if name == 'forecasting':
        comparison = '''The table compares fits to 2,143 Pacific cod observations on a 205-vertex mesh
with a stationary Tweedie AR(1) field and a smooth effect of depth. The model
spans 15 annual steps, including six unsampled years. Times are local medians
for three optimizations and five timed batches of likelihood and gradient
evaluations. Setup, uncertainty calculations, and forecasting are outside the
timed fits. Both engines estimated an annual correlation of 0.740 (SE 0.055).

```{r comparison, echo=FALSE, message=FALSE}
path <- system.file("benchmarks", "ar1-median.csv", package = "sdmRust", mustWork = TRUE)
read.csv(path) |>
  tidyr::pivot_wider(names_from = engine, values_from = seconds) |>
  gt::gt() |>
  gt::cols_label(phase = "Operation", sdmTMB = "sdmTMB (s)", Rust = "sdmRust (s)") |>
  gt::fmt_number(columns = c(sdmTMB, Rust), decimals = 3)
```

'''
    intro += comparison
    executable = ''
    if name in ('basic-intro', 'model-description'):
        executable = '''## Executed sdmRust example

This chunk runs the same spatial Tweedie depth-smoother specification as the
upstream help example, including the smoother's Gaussian random effects.

```{r rust-fit, message=FALSE}
library(sdmRust)
d <- sdmTMB::pcod_2011
mesh <- sdmRust::make_mesh(d, c('X', 'Y'), cutoff=20)
fit <- sdmRust::sdmRust(density ~ s(depth), data=d, mesh=mesh,
                        family=sdmRust::tweedie(link='log'))
fit
head(predict(fit))
stopifnot(fit$model$convergence == 0L, fit$max_gradient < 1e-4,
          fit$pos_def_hessian)
```

'''
    label = '''## Upstream sdmTMB reference material

The following text and literal code document **sdmTMB**, not additional
sdmRust capabilities. It is retained for comparison and migration planning.
Reference chunks are displayed without execution. Upstream authors retain
copyright; the snapshot is GPL-3, commit
`13c6cd3e58479bb8e42079cd782c6f73a22adb63`.
The original file is also installed under `upstream/vignettes`.

'''
    (root/'vignettes'/f'{name}.Rmd').write_text(yaml+intro+executable+label+body)
    rows.append((name,title,status))
for name in ('refs.bib','mee.csl'):
    shutil.copy2(up/name,root/'vignettes'/name)
(root/'docs/vignette-coverage.md').write_text('# Vignette coverage\n\nEvery upstream vignette has a companion, a comparison table, and clearly labelled\nreference material. Two companions execute the implemented spatial Tweedie example.\n\n| Vignette | Upstream title | Rust status |\n|---|---|---|\n'+''.join(f'| {a} | {b} | {c} |\n' for a,b,c in rows))
print(f'Generated {len(rows)} companion vignettes with comparison tables.')
