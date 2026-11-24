# Matched real Pacific cod repeated-year AR(1) models, from the sdmTMB README.
# Run from the package root after cargo build --release --offline.
library(sdmTMB)
for (f in c("tweedie", "native", "bridge", "optimize")) source(file.path("R", paste0(f, ".R")))
sdmrust_load()
stopifnot(as.character(packageVersion("sdmTMB")) == "1.2.0.9026")
options(digits = 11)
out <- "results/ar1-speed"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, "status.txt"))
secs <- function(code) unname(system.time(force(code), gcFirst = FALSE)[["elapsed"]])
d <- pcod
f <- density ~ s(depth, k = 5)
yrs <- 2003:2017
mesh_seconds <- secs(mesh <- make_mesh(d, c("X","Y"), cutoff = 10))
ref_seconds <- secs(r <- sdmTMB(f, data = d, mesh = mesh, time = "year", extra_time = yrs,
  family = tweedie(), spatial = "off", spatiotemporal = "ar1", do_fit = FALSE))
pack_seconds <- secs(p <- sdmrust_prepare_laplace(f, d, tweedie(), mesh, "off", r,
                                                   "year", yrs, "ar1"))
stopifnot(identical(as.integer(r$time_lu$time_from_data), yrs),
          identical(yrs[r$time_lu$extra_time], setdiff(yrs, unique(d$year))))
write.csv(r$time_lu, file.path(out,"time-map.csv"), row.names=FALSE)
cat("Observations", p$n, "mesh vertices", p$field_vertices, "years", p$n_time, "latent effects", p$m,
    "factor slots", p$nz, "missing years:", yrs[r$time_lu$extra_time], "\n")
cat("Shared mesh", mesh_seconds, "s; reference setup", ref_seconds, "s; additional Rust packing", pack_seconds, "s\n")
o <- sdmrust_laplace_objective(p)
s <- r$tmb_obj
ord <- p$upstream_order
to_ref <- function(t) {v <- s$par; v[ord] <- t; v}
rf <- function(t) as.numeric(s$fn(to_ref(t)))
rg <- function(t) as.numeric(s$gr(to_ref(t)))[ord]
objs <- list("Rust" = o, sdmTMB = list(fn = rf, gr = rg, evaluate = function(t) c(rf(t), rg(t))))
params <- names(s$par)[ord]
names0 <- p$start; names(names0) <- params
# Common, finite starting point. The sdmTMB default near zero is also checked.
start <- names0
start["b_j"] <- log(mean(d$density))
start["ln_kappa"] <- log(sqrt(8)/30)
start["ln_tau_E"] <- 1
start["ln_phi"] <- log(2)
start["ar1_phi"] <- qlogis((1+0.4)/2)
stopifnot(all(start >= p$lower & start <= p$upper))
k <- length(start); rho_i <- which(params == "ar1_phi")
rho <- function(x) 2*plogis(x)-1

engine <- names(objs)
first <- vapply(objs, function(o) secs(o$evaluate(start)), 0.)
setup <- data.frame(engine, observations=p$n, vertices=p$field_vertices, years=p$n_time,
  latent_effects=p$m, factor_slots=p$nz, mesh_seconds=mesh_seconds,
  setup_seconds=ref_seconds+c(pack_seconds,0), first_seconds=unname(first))
write.csv(setup, file.path(out,"setup.csv"), row.names=FALSE)
reps <- as.integer(Sys.getenv("SDMRUST_AR1_FIT_REPS", "3"))
fits <- list(); tm <- list(); conv <- list()
add <- function(eng, what, tr, elapsed) {
  tm[[length(tm)+1L]] <<- data.frame(engine=eng, phase=what, trial=tr, seconds=elapsed)
}
order <- function(tr) if (tr %% 2L) engine else rev(engine)
for (tr in seq_len(reps)) for (e in order(tr)) {
  gc()
  z <- objs[[e]]
  sec <- secs(fit <- sdmrust_optimize(z, unname(start), p$lower, p$upper))
  fits[[e]] <- fit
  add(e,"optimization",tr,sec)
  cat("fit",e,tr,"seconds",sec,"exit",fit$convergence,"rho",rho(fit$par[rho_i]),"\n")
  score <- max(abs(z$gr(fit$par)))
  conv[[length(conv)+1L]] <- data.frame(engine=e, trial=tr, exit=fit$convergence, max_score=score)
  stopifnot(fit$convergence==0L, score<1e-4)
  saveRDS(fits,file.path(out,"fits.rds"))
  write.csv(do.call(rbind,tm),file.path(out,"in-progress-timings.csv"),row.names=FALSE)
}
write.csv(do.call(rbind,conv), file.path(out,"convergence.csv"), row.names=FALSE)
t0 <- fits$sdmTMB$par
at_rho <- function(x) {t <- t0; t[rho_i] <- qlogis((1+x)/2); t}
set.seed(20261124)
points <- list(default_start = unname(names0), shared_start = unname(start), fit = t0,
               negative_rho = at_rho(-0.35), zero_rho = at_rho(0), high_rho = at_rho(0.85),
               perturbed = t0 + rnorm(k,0,0.01))
rows <- lapply(names(points),function(nm) {
  z <- objs$Rust$evaluate(points[[nm]]) - objs$sdmTMB$evaluate(points[[nm]])
  data.frame(point=nm,rho=rho(points[[nm]][rho_i]), objective_abs=abs(z[1]),gradient_max_abs=max(abs(z[-1])))
})
checks <- do.call(rbind,rows)
print(checks)
stopifnot(all(checks$objective_abs<1e-6),all(checks$gradient_max_abs<1e-5))
write.csv(checks,file.path(out,"checks.csv"),row.names=FALSE)
# Centered differences validate the new rho score independently in Rust.
pt <- points$perturbed
h <- numeric(k); h[rho_i] <- 1e-4
fd <- (o$fn(pt+h)-o$fn(pt-h))/(2*h[rho_i])
fd_error <- abs(fd-o$gr(pt)[rho_i])
t_r <- fits$Rust$par
stopifnot(fd_error<2e-4, max(abs(t_r-t0))<5e-4)
# Calculate the same observed-information approximation in both engines.
# This is only a local delta-method SE for rho, not prediction uncertainty.
estimate <- lapply(engine, function(e) {
  z <- objs[[e]]; par <- fits[[e]]$par
  H <- optimHess(par,z$fn,z$gr)
  mineig <- min(eigen(H,symmetric=TRUE,only.values=TRUE)$values)
  stopifnot(mineig>0)
  rh <- rho(par[rho_i])
  data.frame(engine=e, objective=z$fn(par), rho=rh,
             rho_se=0.5*(1-rh^2)*sqrt(solve(H)[rho_i,rho_i]),
             min_outer_hessian=mineig)
})
estimates <- do.call(rbind,estimate)
stopifnot(diff(range(estimates$rho))<1e-4,diff(range(estimates$rho_se))<1e-4)
write.csv(estimates,file.path(out,"fit-summary.csv"),row.names=FALSE)
write.csv(data.frame(parameter=params,rust=t_r,sdmTMB=t0),file.path(out,"parameters.csv"),row.names=FALSE)
# Independent conditional effects from TMB at the exact same parameter vector.
rf(t0)
par_r <- s$env$parList()
u_ref <- c(as.numeric(par_r$epsilon_st),as.numeric(unlist(par_r$b_smooth)))
z <- o$diagnostics(t0)
u <- numeric(p$m);u[p$perm] <- z[-seq_len(k+3L)]
mode_error <- max(abs(u - u_ref))
link_error <- max(abs(as.numeric(p$B %*% (u-u_ref))))
stopifnot(length(u_ref)==p$m,mode_error<1e-5,link_error<1e-5,z["inner_score"]<1e-8)
write.csv(data.frame(rho_fd_error=fd_error, mode_error=mode_error, link_error=link_error,
                     inner_score=unname(z["inner_score"]),inner_steps=unname(z["inner_iterations"])),
          file.path(out,"extra-checks.csv"),row.names=FALSE)
pts <- points[c("fit","perturbed","zero_rho")]
for (tr in 1:5) for (e in order(tr)) {
  gc()
  z <- objs[[e]]
  sec <- secs(for (pt in pts) z$evaluate(pt))/length(pts)
  add(e,"objective + gradient",tr,sec)
}
trials <- do.call(rbind,tm)
med <- aggregate(seconds~engine+phase,trials,median)
print(med);print(estimates)
write.csv(trials,file.path(out,"timings.csv"),row.names=FALSE)
write.csv(med,file.path(out,"median.csv"),row.names=FALSE)
write.csv(med,"inst/benchmarks/ar1-median.csv",row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,"session.txt"))
writeLines("AR(1) matched real-data likelihood, gradient, modes, convergence, estimates and local rho SE checks passed.",
           file.path(out,"status.txt"))
