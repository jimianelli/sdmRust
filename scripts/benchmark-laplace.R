# Run from the package root after cargo build --release --offline.
# Optional SDMRUST_BASELINE_DLL is a standalone build of commit 66599a3.
library(sdmTMB)
for (f in c("tweedie", "native", "bridge", "optimize")) source(file.path("R", paste0(f, ".R")))
sdmrust_load()
stopifnot(as.character(packageVersion("sdmTMB")) == "1.2.0.9026")
baseline <- Sys.getenv("SDMRUST_BASELINE_DLL")
if (nzchar(baseline)) baseline <- getNativeSymbolInfo("sdm_tweedie", PACKAGE = dyn.load(baseline))
out <- "results/laplace"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, "status.txt"))
set.seed(20261124)
secs <- function(code) unname(system.time(force(code), gcFirst = FALSE)[["elapsed"]])
reps <- if (Sys.getenv("SDMRUST_QUICK") == "1") 2L else 5L
run <- function(label, f, dat, fam, cutoff) {
  tw <- fam$family == "tweedie"
  shared_mesh <- secs(mesh <- make_mesh(dat, c("X", "Y"), cutoff = cutoff))
  # Get the reference once to reuse exactly its design and random effect parameter map.
  setup_tmb <- secs(ref <- sdmTMB(f, data = dat, mesh = mesh, family = fam, do_fit = FALSE))
  setup_pack <- secs(d <- sdmrust_prepare_laplace(f, dat, fam, mesh, "on", reference = ref))
  setup <- c("Shared Rust" = setup_tmb + setup_pack, sdmTMB = setup_tmb)
  s <- ref$tmb_obj
  ord <- d$upstream_order
  tmb <- function(t) { z <- s$par; z[ord] <- t; z }
  rf <- function(t) as.numeric(s$fn(tmb(t)))
  rg <- function(t) as.numeric(s$gr(tmb(t)))[ord]
  obj <- list("Shared Rust" = sdmrust_laplace_objective(d),
              sdmTMB = list(fn = rf, gr = rg, evaluate = function(t) c(rf(t), rg(t))))
  k <- length(d$start)
  if (tw && nzchar(Sys.getenv("SDMRUST_BASELINE_DLL"))) {
    old_eval <- function(t) {
      z <- .C(baseline, d$dims, d$idx, d$packed, as.double(t), out = double(k+3L+d$m), status = integer(1))
      if (z$status != 0L) stop("0.2.0 Tweedie engine rejected parameters")
      z$out[seq_len(k+1L)]
    }
    last <- val <- NULL
    old_cached <- function(t) {
      if (!identical(t, last)) {val <<- old_eval(t); last <<- t}
      val
    }
    obj[["Original Rust"]] <- list(fn = function(t) old_cached(t)[1L],
                                   gr = function(t) old_cached(t)[-1L], evaluate = old_eval)
    setup["Original Rust"] <- setup_tmb + setup_pack
  } else if (!tw) {
    setup["Specialized Rust"] <- secs({
      d0 <- sdmrust_prepare(f, dat, fam, mesh, backend = "sparse")
      obj[["Specialized Rust"]] <- sdmrust_objective(d0)
    })
  }
  start <- if (tw) d$start else c(qr.solve(d$X, d$y), log(sd(d$y)/2), log(sqrt(8)/30), 0)
  first_eval <- vapply(obj, function(o) secs(o$evaluate(start)), 0.)
  setup_rows <- data.frame(case = label, engine = names(obj), observations = d$n,
                           vertices = d$field_vertices, random_effects = d$m,
                           shared_mesh, setup = unname(setup[names(obj)]), first_eval)
  fits <- list(); timings <- list()
  add <- function(e, kind, tr, v) {
    timings[[length(timings)+1L]] <<- data.frame(case = label, engine = e, phase = kind, trial = tr,
                                                 observations = d$n, vertices = d$field_vertices,
                                                 random_effects = d$m, seconds = v)
  }
  rotate <- function(i) names(obj)[(seq_along(obj)+i-2L) %% length(obj)+1L]
  for (tr in seq_len(reps)) for (e in rotate(tr)) {
    gc()
    nfit <- if (tw) 1L else 4L
    el <- secs(for (j in seq_len(nfit)) fit <- sdmrust_optimize(obj[[e]], start, d$lower, d$upper))
    fits[[e]] <- fit
    add(e, "optimization", tr, el/nfit)
  }
  truth <- fits$sdmTMB$par
  points <- c(list(start, truth), replicate(5, truth + rnorm(k, sd = 0.02), simplify = FALSE))
  reference <- lapply(points, obj$sdmTMB$evaluate)
  tmb_pred <- predict(sdmTMB(f, data = dat, mesh = mesh, family = fam), type = "link")$est
  validation <- lapply(names(obj), function(e) {
    o <- obj[[e]]; z <- fits[[e]]
    err <- do.call(rbind, Map(`-`, lapply(points, o$evaluate), reference))
    eps <- 1e-5; pt <- points[[3]]
    fd <- vapply(seq_len(k), function(j) {
      h <- numeric(k); h[j] <- eps
      (o$fn(pt+h)-o$fn(pt-h))/(2*eps)
    }, 0.)
    H <- optimHess(z$par, o$fn, o$gr)
    diag <- if (e == "Shared Rust") o$diagnostics(z$par) else NULL
    prediction <- if (e == "Shared Rust") {
      fit <- structure(list(objective = o, model = z, coefficients = z$par[seq_len(d$p)]), class = "sdmRust")
      v <- predict(fit)
      max(abs(if (tw) log(v)-tmb_pred else v-tmb_pred))
    } else NA_real_
    row <- data.frame(case = label, engine = e, objective = max(abs(err[,1L])),
                      gradient = max(abs(err[,-1L])), finite_diff = max(abs(fd-o$gr(pt))),
                      parameters = max(abs(z$par-truth)), prediction_link = prediction,
                      exit = z$convergence, outer_score = max(abs(o$gr(z$par))),
                      min_hessian = min(eigen(H, symmetric = TRUE, only.values = TRUE)$values),
                      inner_score = if (is.null(diag)) NA_real_ else diag[k+2L],
                      inner_steps = if (is.null(diag)) NA_real_ else diag[k+3L])
    print(row, row.names = FALSE)
    stopifnot(row$objective < 1e-6, row$gradient < 1e-5, row$finite_diff < 1e-3,
              row$parameters < 1e-4, row$exit == 0, row$outer_score < 1e-4,
              row$min_hessian > 0, is.na(row$inner_score) || row$inner_score < 1e-8,
              is.na(row$prediction_link) || row$prediction_link < 1e-4)
    row
  })
  for (tr in seq_len(if (reps == 2L) 2L else 7L)) for (e in rotate(tr)) {
    o <- obj[[e]]; pts <- points[-1L]
    n <- if (reps == 2L) 10L else 70L
    gc()
    el <- secs(for (i in seq_len(n)) o$evaluate(pts[[1L+((i-1L) %% length(pts))]]))
    add(e, "objective + gradient", tr, el/n)
  }
  list(setup = setup_rows, timings = do.call(rbind,timings), validation = do.call(rbind,validation))
}
dat <- transform(pcod_2011, depth_scaled = depth/100)
cases <- list(run("Gaussian, 188 mesh vertices", log1p(density)~depth_scaled, dat, gaussian(), 10),
              run("Tweedie, 76 mesh vertices", density~s(depth), pcod_2011, tweedie(), 20),
              run("Tweedie, 205 mesh vertices", density~s(depth), pcod, tweedie(), 10))
for (what in names(cases[[1L]])) {
  write.csv(do.call(rbind,lapply(cases,`[[`,what)),file.path(out,paste0(what,".csv")),row.names=FALSE)
}
a <- read.csv(file.path(out,"timings.csv"))
s <- aggregate(seconds ~ case + engine + phase + observations + vertices + random_effects, a, median)
write.csv(s, file.path(out,"median.csv"), row.names = FALSE)
print(s,row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,"session.txt"))
writeLines("All shared Laplace Gaussian and Tweedie parity and convergence checks passed.", file.path(out,"status.txt"))
