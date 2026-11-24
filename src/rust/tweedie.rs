//! Compound Poisson-gamma Tweedie likelihood and sparse Laplace integration.
//! The density series is independent of eta; inner Newton steps never sum it.
use super::{sparse::Pattern, Dual, Real};
type D = Dual<f64, 16>;
#[link(name = "m")]
extern "C" {
    fn lgamma(x: f64) -> f64;
}
fn digamma(mut x: f64) -> f64 {
    let mut v = 0.;
    while x < 12. {
        v -= 1. / x;
        x += 1.;
    }
    let z = 1. / (x * x);
    v + x.ln()
        - 0.5 / x
        - z * (1. / 12. - z * (1. / 120. - z * (1. / 252. - z * (1. / 240. - z * 5. / 660.))))
}
fn loggamma(x: D) -> D {
    D {
        v: unsafe { lgamma(x.v) },
        d: x.d.map(|d| d * digamma(x.v)),
    }
}
fn logw(y: f64, phi: D, p: D) -> Option<D> {
    let alpha = (D::c(2.) - p) / (p - D::c(1.));
    let z =
        alpha * D::c(y.ln()) - alpha * (phi * (p - D::c(1.))).ln() - (phi * (D::c(2.) - p)).ln();
    let peak = y.powf(2. - p.v) / (phi.v * (2. - p.v));
    if !peak.is_finite() || peak > 100000. {
        return None;
    }
    // Locate the largest term approximately, then sum both tails in log space.
    let center = peak.round().max(1.) as usize;
    let term = |j: usize| {
        let j = D::c(j as f64);
        j * z - loggamma(j + D::c(1.)) - loggamma(j * alpha)
    };
    let mut max = term(center).v;
    let mut sum = D::c(0.);
    for j in (1..=center).rev() {
        let t = term(j);
        if t.v > max {
            sum = sum * D::c((max - t.v).exp());
            max = t.v;
        }
        sum = sum + (t - D::c(max)).exp();
        if t.v < max - 40. && j < center {
            break;
        }
    }
    for j in center + 1..=100000 {
        let t = term(j);
        if t.v > max {
            sum = sum * D::c((max - t.v).exp());
            max = t.v;
        }
        sum = sum + (t - D::c(max)).exp();
        if t.v < max - 40. {
            return Some(sum.ln() + D::c(max));
        }
    }
    None
}
fn canonical<T: Real>(eta: T, y: f64, phi: T, p: T) -> (T, T, T) {
    let one = T::c(1.);
    let two = T::c(2.);
    let a = ((two - p) * eta).exp() / phi;
    let b = T::c(y) * ((one - p) * eta).exp() / phi;
    (
        a / (two - p) - b / (one - p),
        a - b,
        (two - p) * a - (one - p) * b,
    )
}
// Integer metadata: factor pattern, design CSR pointers/columns, Hessian
// contributions (observation, factor-slot), and smooth-group for each Q slot.
struct Data<'a> {
    n: usize,
    m: usize,
    p: usize,
    ns: usize,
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
impl Data<'_> {
    fn precision<T: Real>(&self, t: &[T]) -> Vec<T> {
        let k2 = (t[self.p + 1] * T::c(2.)).exp();
        let tau2 = (t[self.p + 2] * T::c(2.)).exp();
        (0..self.nz)
            .map(|i| {
                let g = self.group[i];
                if g >= 0 {
                    (t[self.p + 4 + g as usize] * T::c(-2.)).exp()
                } else {
                    tau2 * (k2 * k2 * T::c(self.q[i])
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
    fn derivatives<T: Real>(&self, t: &[T], u: &[T], q: &[T]) -> (T, Vec<T>, Vec<T>) {
        let eta = self.eta(t, u);
        let phi = t[self.p].exp();
        let power = T::c(1.) + T::c(1.) / (T::c(1.) + (-t[self.p + 3]).exp());
        let mut score = Vec::with_capacity(self.n);
        let mut weight = Vec::with_capacity(self.n);
        let mut f = T::c(0.);
        for i in 0..self.n {
            let (a, b, c) = canonical(eta[i], self.y[i], phi, power);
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
    fn mode(&self, t: &[f64]) -> Option<(Vec<f64>, usize, f64)> {
        let q = self.precision(t);
        let mut u = vec![0.; self.m];
        let mut work = vec![0.; self.m];
        for iter in 0..80 {
            let (f, g, mut h) = self.derivatives(t, &u, &q);
            let score = g.iter().fold(0_f64, |s, v| s.max(v.abs()));
            if score < 1e-9 {
                return Some((u, iter, score));
            }
            let ld = self.pat.factor(&mut h, &mut work);
            if !ld.is_finite() {
                return None;
            }
            let mut step = g;
            self.pat.solve(&h, &mut step);
            let mut scale = 1.;
            let mut ok = false;
            for _ in 0..35 {
                let candidate: Vec<f64> = u.iter().zip(&step).map(|(u, s)| u - scale * s).collect();
                let ff = self.derivatives(t, &candidate, &q).0;
                if ff.is_finite() && ff <= f + 1e-10 {
                    u = candidate;
                    ok = true;
                    break;
                }
                scale *= 0.5;
            }
            if !ok {
                return None;
            }
        }
        None
    }
    fn evaluate(&self, t: &[f64]) -> Option<Vec<f64>> {
        let k = self.p + 4 + self.ns;
        let (mode, it, score) = self.mode(t)?;
        let th: Vec<D> = t
            .iter()
            .enumerate()
            .map(|(j, &v)| D::variable(v, j))
            .collect();
        let q = self.precision(&th);
        let uc: Vec<D> = mode.iter().map(|&v| D::c(v)).collect();
        let (_, g, h) = self.derivatives(&th, &uc, &q);
        let mut lf: Vec<f64> = h.iter().map(|x| x.v).collect();
        let mut work = vec![0.; self.m];
        if !self.pat.factor(&mut lf, &mut work).is_finite() {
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
        let (mut f, _, mut h) = self.derivatives(&th, &ud, &q);
        let phi = th[self.p].exp();
        let p = D::c(1.) + D::c(1.) / (D::c(1.) + (-th[self.p + 3]).exp());
        for &y in self.y {
            if y > 0. {
                f = f - logw(y, phi, p)? + D::c(y.ln());
            }
        }
        let mut q = q;
        let mut work = vec![D::c(0.); self.m];
        let ldq = self.pat.factor(&mut q, &mut work);
        let ldh = self.pat.factor(&mut h, &mut work);
        f = f + D::c(0.5) * (ldh - ldq);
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
    *status = 1;
    let dm = std::slice::from_raw_parts(dims, 9);
    if dm.iter().any(|&v| v < 0) {
        return;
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
    if n == 0
        || m == 0
        || p == 0
        || p + 4 + ns > 16
        || ni != plen + n + 1 + nb + 2 * nh + nz
        || nd != 3 * nz + nb + nh + n * p + n
    {
        return;
    }
    let ix = std::slice::from_raw_parts(idx, ni);
    let Some(pat) = Pattern::parse(&ix[..plen], m, nz) else {
        return;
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
        || group.iter().any(|&i| i < -1 || i >= ns as i32)
    {
        return;
    }
    let z = std::slice::from_raw_parts(nums, nd);
    let k = p + 4 + ns;
    let t = std::slice::from_raw_parts(theta, k);
    if !z.iter().chain(t).all(|v| v.is_finite()) || z[nd - n..].iter().any(|&y| y < 0.) {
        return;
    }
    let mut a = 3 * nz;
    let bv = &z[a..a + nb];
    a += nb;
    let hv = &z[a..a + nh];
    a += nh;
    let x = &z[a..a + n * p];
    a += n * p;
    let d = Data {
        n,
        m,
        p,
        ns,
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
    };
    if let Some(v) = d.evaluate(t) {
        std::slice::from_raw_parts_mut(out, v.len()).copy_from_slice(&v);
        *status = 0;
    }
}
#[no_mangle]
pub unsafe extern "C" fn sdm_tweedie_density(
    y: *const f64,
    eta: *const f64,
    lp: *const f64,
    tp: *const f64,
    out: *mut f64,
    status: *mut i32,
) {
    *status = 1;
    if ![*y, *eta, *lp, *tp].iter().all(|v| v.is_finite()) || *y < 0. {
        return;
    }
    let e = D::variable(*eta, 0);
    let phi = D::variable(*lp, 1).exp();
    let p = D::c(1.) + D::c(1.) / (D::c(1.) + (-D::variable(*tp, 2)).exp());
    let mut f = canonical(e, *y, phi, p).0;
    if *y > 0. {
        let Some(w) = logw(*y, phi, p) else {
            return;
        };
        f = f - w + D::c((*y).ln());
    }
    let o = std::slice::from_raw_parts_mut(out, 4);
    o.copy_from_slice(&[f.v, f.d[0], f.d[1], f.d[2]]);
    if o.iter().all(|v| v.is_finite()) {
        *status = 0;
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn digamma_matches_loggamma_difference() {
        for x in [0.03, 0.5, 1., 4., 30., 1000.] {
            let h = x * 1e-5;
            let fd = unsafe { (lgamma(x + h) - lgamma(x - h)) / (2. * h) };
            assert!((fd - digamma(x)).abs() < 1e-8);
        }
    }
    #[test]
    fn compound_poisson_at_zero() {
        let p = D::c(1.5);
        let f = canonical(D::c(2_f64.ln()), 0., D::c(3.), p).0;
        assert!((f.v - 2_f64.sqrt() / 1.5).abs() < 1e-14);
    }
}
