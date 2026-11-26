//! Shared sparse Laplace engine for independent observations with a linear
//! latent predictor and Gaussian precision blocks. Not an arbitrary AD tape.
use super::{sparse::Pattern, tweedie, Dual, Real};
use std::time::Instant;
type D = Dual<f64, 16>;

// Optional numeric Newton step supplied by the R package's Matrix adapter.
// The callback overwrites the score with H^-1 times the score. The rest of
// the Laplace objective, including the final posterior factor, stays shared.
type StepFn =
    unsafe extern "C" fn(*mut std::ffi::c_void, *const f64, *mut f64, usize, usize) -> i32;
#[derive(Clone, Copy)]
struct NewtonStep {
    context: *mut std::ffi::c_void,
    solve: StepFn,
}

// An observation plug-in supplies a scalar negative log likelihood, split
// into the eta-dependent term and a normalizer that is constant in the inner
// solve. Only the scalar value is supplied; the engine differentiates it.
trait Observation {
    const EXTRA: usize;
    fn valid(y: f64) -> bool;
    fn distribution<T: Real>(t: &[T], p: usize) -> (T, T);
    fn kernel<T: Real>(eta: T, y: f64, phi: T, shape: T) -> T;
    fn constant(y: &[f64], phi: D, shape: D) -> Option<D>;
}
struct Gaussian;
impl Observation for Gaussian {
    const EXTRA: usize = 3;
    fn valid(_: f64) -> bool {
        true
    }
    fn distribution<T: Real>(t: &[T], p: usize) -> (T, T) {
        ((T::c(2.) * t[p]).exp(), T::c(0.))
    }
    fn kernel<T: Real>(eta: T, y: f64, phi: T, _: T) -> T {
        let r = eta - T::c(y);
        T::c(0.5) * r * r / phi
    }
    fn constant(y: &[f64], phi: D, _: D) -> Option<D> {
        Some(D::c(0.5 * y.len() as f64) * (D::c((2. * std::f64::consts::PI).ln()) + phi.ln()))
    }
}
struct Tweedie;
impl Observation for Tweedie {
    const EXTRA: usize = 4;
    fn valid(y: f64) -> bool {
        y >= 0.
    }
    fn distribution<T: Real>(t: &[T], p: usize) -> (T, T) {
        let one = T::c(1.);
        (t[p].exp(), one + one / (one + (-t[p + 3]).exp()))
    }
    fn kernel<T: Real>(eta: T, y: f64, phi: T, shape: T) -> T {
        tweedie::kernel(eta, y, phi, shape)
    }
    fn constant(y: &[f64], phi: D, shape: D) -> Option<D> {
        tweedie::constant(y, phi, shape)
    }
}

// Two eta directions give first and second derivatives without explicit
// family-specific scores. T itself may carry parameter and mode sensitivity.
fn eta_ad<F: Observation, T: Real>(eta: T, y: f64, phi: T, shape: T) -> (T, T, T) {
    type E<T> = Dual<T, 1>;
    let eta = E::<E<T>>::variable(E::<T>::variable(eta, 0), 0);
    let cast = |x| E::<E<T>>::constant(E::<T>::constant(x));
    let f = F::kernel(eta, y, cast(phi), cast(shape));
    (f.v.v, f.v.d[0], f.d[0].d[0])
}

// Match the pinned sdmTMB upstream correlation transform and stationary
// temporal precision, in units of the marginal spatial precision.
fn correlation<T: Real>(raw: T) -> T {
    T::c(2.) / (T::c(1.) + (-raw).exp()) - T::c(1.)
}
fn ar1_weights<T: Real>(rho: T) -> [T; 3] {
    let den = T::c(1.) - rho * rho;
    [T::c(1.) / den, (T::c(1.) + rho * rho) / den, -rho / den]
}

// Integer metadata: factor pattern, design CSR pointers/columns, Hessian
// contributions (observation, factor-slot), and smooth-group for each Q slot.
struct Data<'a> {
    n: usize,
    m: usize,
    p: usize,
    ns: usize,
    ar1: bool,
    nz: usize,
    pat: Pattern<'a>,
    bp: &'a [i32],
    bi: &'a [i32],
    oi: &'a [i32],
    hi: &'a [i32],
    group: &'a [i32],
    q: &'a [f64],
    bv: &'a [f64],
    hv: &'a [f64],
    x: &'a [f64],
    y: &'a [f64],
}
/// Independent spatial and temporal determinant factors for a stationary AR(1).
struct SpatialPrior<'a> {
    pattern: Pattern<'a>,
    fem: &'a [f64],
    vertices: usize,
    years: usize,
}
impl SpatialPrior<'_> {
    fn logdet(&self, t: &[D], p: usize, smooth_count: usize) -> D {
        let nz = self.fem.len() / 3;
        let k2 = (t[p + 1] * D::c(2.)).exp();
        let tau2 = (t[p + 2] * D::c(2.)).exp();
        let mut q: Vec<_> = (0..nz)
            .map(|i| {
                tau2 * (k2 * k2 * D::c(self.fem[i])
                    + D::c(2.) * k2 * D::c(self.fem[nz + i])
                    + D::c(self.fem[2 * nz + i]))
            })
            .collect();
        let spatial = self
            .pattern
            .factor(&mut q, &mut vec![D::c(0.); self.vertices]);
        let rho = correlation(t[p + 4]);
        let temporal = -(D::c(1.) - rho * rho).ln() * D::c((self.years - 1) as f64);
        let mut result = spatial * D::c(self.years as f64) + temporal * D::c(self.vertices as f64);
        if smooth_count > 0 {
            result = result - t[p + 5] * D::c(2. * smooth_count as f64);
        }
        result
    }
}
impl Data<'_> {
    fn precision<F: Observation, T: Real>(&self, t: &[T]) -> Vec<T> {
        let k2 = (t[self.p + 1] * T::c(2.)).exp();
        let tau2 = (t[self.p + 2] * T::c(2.)).exp();
        let rho = if self.ar1 {
            correlation(t[self.p + F::EXTRA])
        } else {
            T::c(0.)
        };
        let time_weights = if self.ar1 {
            ar1_weights(rho)
        } else {
            [T::c(1.); 3]
        };
        (0..self.nz)
            .map(|i| {
                let g = self.group[i];
                if g >= 0 {
                    (t[self.p + F::EXTRA + usize::from(self.ar1) + g as usize] * T::c(-2.)).exp()
                } else {
                    time_weights[(-g - 1) as usize]
                        * tau2
                        * (k2 * k2 * T::c(self.q[i])
                            + T::c(2.) * k2 * T::c(self.q[self.nz + i])
                            + T::c(self.q[2 * self.nz + i]))
                }
            })
            .collect()
    }
    fn eta<T: Real>(&self, t: &[T], u: &[T]) -> Vec<T> {
        (0..self.n)
            .map(|i| {
                let mut v =
                    (0..self.p).fold(T::c(0.), |s, j| s + T::c(self.x[i * self.p + j]) * t[j]);
                for k in self.bp[i] as usize..self.bp[i + 1] as usize {
                    v = v + T::c(self.bv[k]) * u[self.bi[k] as usize];
                }
                v
            })
            .collect()
    }
    fn multiply<T: Real>(&self, q: &[T], u: &[T]) -> Vec<T> {
        // Factor-pattern coordinates reconstructed from the same column arrays.
        let mut out = vec![T::c(0.); self.m];
        for j in 0..self.m {
            for z in self.pat.col(j) {
                let i = self.pat.rows[z] as usize;
                out[i] = out[i] + q[z] * u[j];
                if i != j {
                    out[j] = out[j] + q[z] * u[i];
                }
            }
        }
        out
    }
    fn derivatives<F: Observation, T: Real>(
        &self,
        t: &[T],
        u: &[T],
        q: &[T],
    ) -> (T, Vec<T>, Vec<T>) {
        let eta = self.eta(t, u);
        let (phi, shape) = F::distribution(t, self.p);
        let mut score = Vec::with_capacity(self.n);
        let mut weight = Vec::with_capacity(self.n);
        let mut f = T::c(0.);
        for i in 0..self.n {
            let (a, b, c) = eta_ad::<F, T>(eta[i], self.y[i], phi, shape);
            f = f + a;
            score.push(b);
            weight.push(c);
        }
        let mut g = self.multiply(q, u);
        f = f + T::c(0.5) * (0..self.m).fold(T::c(0.), |s, i| s + u[i] * g[i]);
        for i in 0..self.n {
            for k in self.bp[i] as usize..self.bp[i + 1] as usize {
                let j = self.bi[k] as usize;
                g[j] = g[j] + T::c(self.bv[k]) * score[i];
            }
        }
        let mut h = q.to_vec();
        for k in 0..self.hv.len() {
            let z = self.hi[k] as usize;
            h[z] = h[z] + T::c(self.hv[k]) * weight[self.oi[k] as usize];
        }
        (f, g, h)
    }
    // Line search only needs the joint value, not a new Hessian.
    fn joint_value<F: Observation>(&self, t: &[f64], u: &[f64], q: &[f64]) -> f64 {
        let (phi, shape) = F::distribution(t, self.p);
        let v: f64 = self
            .eta(t, u)
            .iter()
            .zip(self.y)
            .map(|(&eta, &y)| F::kernel(eta, y, phi, shape))
            .sum();
        v + 0.5
            * u.iter()
                .zip(self.multiply(q, u))
                .map(|(&a, b)| a * b)
                .sum::<f64>()
    }

    fn mode<F: Observation>(
        &self,
        t: &[f64],
        initial: Option<&[f64]>,
        solver: Option<NewtonStep>,
        profile: &mut [f64; 9],
    ) -> Option<(Vec<f64>, usize, f64)> {
        let q = self.precision::<F, _>(t);
        let mut u = initial.map_or_else(|| vec![0.; self.m], |v| v.to_vec());
        let mut work = vec![0.; self.m];
        for iter in 0..80 {
            let tick = Instant::now();
            let (f, g, mut h) = self.derivatives::<F, _>(t, &u, &q);
            profile[0] += tick.elapsed().as_secs_f64();
            if !f.is_finite() || g.iter().any(|v| !v.is_finite()) {
                return None;
            }
            let score = g.iter().fold(0_f64, |s, v| s.max(v.abs()));
            if score < 1e-9 {
                return Some((u, iter, score));
            }
            let tick = Instant::now();
            let mut step = g;
            if let Some(solver) = solver {
                if unsafe {
                    (solver.solve)(
                        solver.context,
                        h.as_ptr(),
                        step.as_mut_ptr(),
                        self.nz,
                        self.m,
                    )
                } == 0
                {
                    return None;
                }
            } else {
                let ld = self.pat.factor(&mut h, &mut work);
                if !ld.is_finite() {
                    return None;
                }
            }
            profile[1] += tick.elapsed().as_secs_f64();
            let tick = Instant::now();
            if solver.is_none() {
                self.pat.solve(&h, &mut step);
            }
            let mut scale = 1.;
            let mut ok = false;
            for _ in 0..35 {
                let candidate: Vec<f64> = u.iter().zip(&step).map(|(u, s)| u - scale * s).collect();
                let ff = self.joint_value::<F>(t, &candidate, &q);
                if ff.is_finite() && ff <= f + 1e-10 {
                    u = candidate;
                    ok = true;
                    break;
                }
                scale *= 0.5;
            }
            profile[2] += tick.elapsed().as_secs_f64();
            if !ok {
                return None;
            }
        }
        None
    }
    fn evaluate<F: Observation>(
        &self,
        t: &[f64],
        initial: Option<&[f64]>,
        prior: Option<&SpatialPrior>,
        reverse: bool,
        solver: Option<NewtonStep>,
        profile: &mut [f64; 9],
    ) -> Option<Vec<f64>> {
        let k = self.p + F::EXTRA + usize::from(self.ar1) + self.ns;
        let (mode, it, score) = self
            .mode::<F>(t, initial, solver, profile)
            .or_else(|| initial.and_then(|_| self.mode::<F>(t, None, solver, profile)))?;
        let th: Vec<D> = t
            .iter()
            .enumerate()
            .map(|(j, &v)| D::variable(v, j))
            .collect();
        let f = match (prior, reverse) {
            (Some(sp), true) => self.ar1_adjoint::<F>(t, &th, &mode, sp, profile)?,
            _ => self.forward_laplace::<F>(&th, &mode, prior, reverse, profile)?,
        };
        let mut out = vec![f.v];
        out.extend_from_slice(&f.d[..k]);
        out.push(score);
        out.push(it as f64);
        // Return conditional mode in the reordered numerical basis for predictions.
        out.extend(mode);
        if out.iter().all(|x| x.is_finite()) {
            Some(out)
        } else {
            None
        }
    }
    fn forward_laplace<F: Observation>(
        &self,
        th: &[D],
        mode: &[f64],
        prior: Option<&SpatialPrior>,
        reverse: bool,
        profile: &mut [f64; 9],
    ) -> Option<D> {
        let k = th.len();
        let tick = Instant::now();
        let q = self.precision::<F, _>(th);
        let uc: Vec<D> = mode.iter().map(|&v| D::c(v)).collect();
        let (_, g, h) = self.derivatives::<F, _>(th, &uc, &q);
        let mut lf: Vec<f64> = h.iter().map(|x| x.v).collect();
        let mut work = vec![0.; self.m];
        profile[3] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        let log_h = self.pat.factor(&mut lf, &mut work);
        if !log_h.is_finite() {
            return None;
        }
        let mut ud = uc;
        for j in 0..k {
            let mut v: Vec<f64> = g.iter().map(|g| -g.d[j]).collect();
            self.pat.solve(&lf, &mut v);
            for i in 0..self.m {
                ud[i].d[j] = v[i];
            }
        }
        profile[4] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        let (mut f, _, mut h) = self.derivatives::<F, _>(th, &ud, &q);
        let (phi, shape) = F::distribution(th, self.p);
        profile[5] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        f = f + F::constant(self.y, phi, shape)?;
        profile[6] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        let mut q = q;
        let mut work = vec![D::c(0.); self.m];
        let ldq = match prior {
            Some(sp) => sp.logdet(th, self.p, self.m - sp.vertices * sp.years),
            None => self.pat.factor(&mut q, &mut work),
        };
        profile[7] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        let ldh = if reverse {
            let adj = self.pat.logdet_gradient(&lf);
            let mut logdet = D::c(log_h);
            for (entry, weight) in h.iter().zip(adj) {
                for j in 0..k {
                    logdet.d[j] += weight * entry.d[j];
                }
            }
            logdet
        } else {
            self.pat.factor(&mut h, &mut work)
        };
        profile[8] += tick.elapsed().as_secs_f64();
        f = f + D::c(0.5) * (ldh - ldq);
        Some(f)
    }
}
/// Internal ABI: validated wrapper owns all buffers and their exact lengths.
#[no_mangle]
pub unsafe extern "C" fn sdm_tweedie(
    dims: *const i32,
    idx: *const i32,
    nums: *const f64,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
) {
    run::<Tweedie>(
        false, dims, idx, nums, theta, out, status, None, None, false, None, None,
    );
}

#[no_mangle]
pub unsafe extern "C" fn sdm_gaussian_laplace(
    dims: *const i32,
    idx: *const i32,
    nums: *const f64,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
) {
    run::<Gaussian>(
        false, dims, idx, nums, theta, out, status, None, None, false, None, None,
    );
}

#[no_mangle]
pub unsafe extern "C" fn sdm_tweedie_ar1(
    dims: *const i32,
    idx: *const i32,
    nums: *const f64,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
) {
    run::<Tweedie>(
        true, dims, idx, nums, theta, out, status, None, None, false, None, None,
    );
}

/// Extended AR(1) entry point. The six-integer control header gives the
/// vertex/time counts, spatial factor slots, and warm/prior/reverse switches.
#[no_mangle]
pub unsafe extern "C" fn sdm_ar1_fast(
    dims: *const i32,
    idx: *const i32,
    nums: *const f64,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
    control: *const i32,
    sp_idx: *const i32,
    sp_fem: *const f64,
    initial: *const f64,
    profile: *mut f64,
) {
    sdm_ar1_step(
        dims,
        idx,
        nums,
        theta,
        out,
        status,
        control,
        sp_idx,
        sp_fem,
        initial,
        profile,
        std::ptr::null_mut(),
        None,
    );
}

#[no_mangle]
pub unsafe extern "C" fn sdm_ar1_step(
    dims: *const i32,
    idx: *const i32,
    nums: *const f64,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
    control: *const i32,
    sp_idx: *const i32,
    sp_fem: *const f64,
    initial: *const f64,
    profile: *mut f64,
    context: *mut std::ffi::c_void,
    step: Option<StepFn>,
) {
    *status = 1;
    let ctl = std::slice::from_raw_parts(control, 6);
    let dm = std::slice::from_raw_parts(dims, 9);
    if ctl[0] <= 0 || ctl[1] < 2 || ctl[2] < ctl[0] || dm[1] <= 0 {
        return;
    }
    let (vertices, years, nz, m) = (
        ctl[0] as usize,
        ctl[1] as usize,
        ctl[2] as usize,
        dm[1] as usize,
    );
    if vertices * years > m || (dm[3] == 0) != (vertices * years == m) || dm[3] > 1 {
        return;
    }
    let prior = if ctl[4] != 0 {
        let Some(pattern) =
            Pattern::parse(std::slice::from_raw_parts(sp_idx, 3 * nz + 2), vertices, nz)
        else {
            return;
        };
        Some(SpatialPrior {
            pattern,
            fem: std::slice::from_raw_parts(sp_fem, 3 * nz),
            vertices,
            years,
        })
    } else {
        None
    };
    let seed = if ctl[3] != 0 {
        Some(std::slice::from_raw_parts(initial, m))
    } else {
        None
    };
    run::<Tweedie>(
        true,
        dims,
        idx,
        nums,
        theta,
        out,
        status,
        seed,
        prior.as_ref(),
        ctl[5] != 0,
        Some(profile),
        step.map(|solve| NewtonStep { context, solve }),
    );
}
fn unpack<'a, F: Observation>(
    ar1: bool,
    dm: &[i32],
    ix: &'a [i32],
    z: &'a [f64],
) -> Option<Data<'a>> {
    if dm.len() != 9 || dm.iter().any(|&v| v < 0) {
        return None;
    }
    let (n, m, p, ns, nz, nb, nh, ni, nd) = (
        dm[0] as usize,
        dm[1] as usize,
        dm[2] as usize,
        dm[3] as usize,
        dm[4] as usize,
        dm[5] as usize,
        dm[6] as usize,
        dm[7] as usize,
        dm[8] as usize,
    );
    let plen = 3 * nz + 2;
    let k = p + F::EXTRA + usize::from(ar1) + ns;
    if n == 0
        || m == 0
        || p == 0
        || k > 16
        || ix.len() != ni
        || z.len() != nd
        || ni != plen + n + 1 + nb + 2 * nh + nz
        || nd != 3 * nz + nb + nh + n * p + n
    {
        return None;
    }
    let Some(pat) = Pattern::parse(&ix[..plen], m, nz) else {
        return None;
    };
    let bp = &ix[plen..plen + n + 1];
    let bi = &ix[plen + n + 1..plen + n + 1 + nb];
    let a = plen + n + 1 + nb;
    let oi = &ix[a..a + nh];
    let hi = &ix[a + nh..a + 2 * nh];
    let group = &ix[a + 2 * nh..];
    if bp[0] != 0
        || bp[n] != nb as i32
        || bp
            .windows(2)
            .any(|w| w[0] > w[1] || w[0] < 0 || w[1] > nb as i32)
        || bi.iter().any(|&j| j < 0 || j >= m as i32)
        || oi.iter().any(|&i| i < 0 || i >= n as i32)
        || hi.iter().any(|&i| i < 0 || i >= nz as i32)
        || group
            .iter()
            .any(|&i| i < if ar1 { -3 } else { -1 } || i >= ns as i32)
    {
        return None;
    }
    if !z.iter().all(|v| v.is_finite()) || z[nd - n..].iter().any(|&y| !F::valid(y)) {
        return None;
    }
    let mut a = 3 * nz;
    let bv = &z[a..a + nb];
    a += nb;
    let hv = &z[a..a + nh];
    a += nh;
    let x = &z[a..a + n * p];
    a += n * p;
    Some(Data {
        n,
        m,
        p,
        ns,
        ar1,
        nz,
        pat,
        bp,
        bi,
        oi,
        hi,
        group,
        q: &z[..3 * nz],
        bv,
        hv,
        x,
        y: &z[a..],
    })
}

unsafe fn run<F: Observation>(
    ar1: bool,
    dims: *const i32,
    idx: *const i32,
    nums: *const f64,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
    initial: Option<&[f64]>,
    prior: Option<&SpatialPrior>,
    reverse: bool,
    timing: Option<*mut f64>,
    solver: Option<NewtonStep>,
) {
    *status = 1;
    let dm = std::slice::from_raw_parts(dims, 9);
    if dm.iter().any(|&v| v < 0) {
        return;
    }
    let ix = std::slice::from_raw_parts(idx, dm[7] as usize);
    let z = std::slice::from_raw_parts(nums, dm[8] as usize);
    let Some(d) = unpack::<F>(ar1, dm, ix, z) else {
        return;
    };
    let t = std::slice::from_raw_parts(theta, d.p + F::EXTRA + usize::from(ar1) + d.ns);
    if !t.iter().all(|v| v.is_finite()) {
        return;
    }
    let mut profile = [0.; 9];
    if let Some(v) = d.evaluate::<F>(t, initial, prior, reverse, solver, &mut profile) {
        if let Some(ptr) = timing {
            std::slice::from_raw_parts_mut(ptr, 9).copy_from_slice(&profile);
        }
        std::slice::from_raw_parts_mut(out, v.len()).copy_from_slice(&v);
        *status = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stationary_ar1_matches_innovation_energy() {
        for rho in [-0.7, 0., 0.8] {
            let [end, inside, off] = ar1_weights(rho);
            let x = [1.2, -0.4, 0.8, 1.3];
            let diag = end * (x[0] * x[0] + x[3] * x[3]) + inside * (x[1] * x[1] + x[2] * x[2]);
            let cross = 2. * off * (x[0] * x[1] + x[1] * x[2] + x[2] * x[3]);
            let innov = x[0] * x[0]
                + x.windows(2)
                    .map(|v| {
                        let e = v[1] - rho * v[0];
                        e * e / (1. - rho * rho)
                    })
                    .sum::<f64>();
            assert!((diag + cross - innov).abs() < 1e-13);
        }
    }

    #[test]
    fn observation_jet_gaussian_is_quadratic() {
        let eta = D::variable(-1.5, 0);
        let (f, g, h) = eta_ad::<Gaussian, _>(eta, 2., D::c(2.), D::c(0.));
        assert_eq!((f.v, g.v, h.v), (3.0625, -1.75, 0.5));
        assert_eq!((f.d[0], g.d[0], h.d[0]), (-1.75, 0.5, 0.));
    }

    #[test]
    fn observation_jet_tweedie_carries_third_derivative() {
        let eta = D::variable(0.75, 0);
        let y = 2.0;
        let phi = 1.3;
        let p = 1.65;
        let (_, g, h) = eta_ad::<Tweedie, _>(eta, y, D::c(phi), D::c(p));
        let a = ((2. - p) * eta.v).exp() / phi;
        let b = y * ((1. - p) * eta.v).exp() / phi;
        let third = (2. - p).powi(2) * a - (1. - p).powi(2) * b;
        assert!((g.v - (a - b)).abs() < 1e-12);
        assert!((g.d[0] - h.v).abs() < 1e-12);
        assert!((h.d[0] - third).abs() < 1e-12);
    }
}

#[path = "index.rs"]
mod index;

#[path = "ar1_gradient.rs"]
mod ar1_gradient;
