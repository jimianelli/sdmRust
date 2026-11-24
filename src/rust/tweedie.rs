//! Compound Poisson-gamma Tweedie likelihood plug-in.
//! The density series is independent of eta; inner Newton steps never sum it.
use super::{Dual, Real};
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
pub(super) fn kernel<T: Real>(eta: T, y: f64, phi: T, p: T) -> T {
    let one = T::c(1.);
    let two = T::c(2.);
    ((two - p) * eta).exp() / (phi * (two - p))
        - T::c(y) * ((one - p) * eta).exp() / (phi * (one - p))
}

pub(super) fn constant(y: f64, phi: D, p: D) -> Option<D> {
    if y > 0. {
        Some(D::c(y.ln()) - logw(y, phi, p)?)
    } else {
        Some(D::c(0.))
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
    let mut f = kernel(e, *y, phi, p);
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
        let f = kernel(D::c(2_f64.ln()), 0., D::c(3.), p);
        assert!((f.v - 2_f64.sqrt() / 1.5).abs() < 1e-14);
    }
}
