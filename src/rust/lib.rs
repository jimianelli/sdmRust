// Forward derivatives through exact Gaussian integration.
mod laplace;
mod sparse;
mod tweedie;

use std::ops::{Add, Div, Mul, Neg, Sub};

pub trait Real:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn c(x: f64) -> Self;
    fn exp(self) -> Self;
    fn ln(self) -> Self;
    fn sqrt(self) -> Self;
}
impl Real for f64 {
    fn c(x: f64) -> Self {
        x
    }
    fn exp(self) -> Self {
        f64::exp(self)
    }
    fn ln(self) -> Self {
        f64::ln(self)
    }
    fn sqrt(self) -> Self {
        f64::sqrt(self)
    }
}
#[derive(Clone, Copy)]
pub struct Dual<T: Real, const N: usize> {
    pub v: T,
    pub d: [T; N],
}
impl<T: Real, const N: usize> Dual<T, N> {
    fn constant(v: T) -> Self {
        Self {
            v,
            d: [T::c(0.0); N],
        }
    }
    pub fn variable(v: T, i: usize) -> Self {
        let mut x = Self::constant(v);
        x.d[i] = T::c(1.0);
        x
    }
}
impl<T: Real, const N: usize> Add for Dual<T, N> {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            v: self.v + b.v,
            d: std::array::from_fn(|i| self.d[i] + b.d[i]),
        }
    }
}
impl<T: Real, const N: usize> Neg for Dual<T, N> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            v: -self.v,
            d: self.d.map(|x| -x),
        }
    }
}
impl<T: Real, const N: usize> Sub for Dual<T, N> {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl<T: Real, const N: usize> Mul for Dual<T, N> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            v: self.v * b.v,
            d: std::array::from_fn(|i| self.d[i] * b.v + self.v * b.d[i]),
        }
    }
}
impl<T: Real, const N: usize> Div for Dual<T, N> {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        Self {
            v: self.v / b.v,
            d: std::array::from_fn(|i| (self.d[i] * b.v - self.v * b.d[i]) / (b.v * b.v)),
        }
    }
}
impl<T: Real, const N: usize> Real for Dual<T, N> {
    fn c(x: f64) -> Self {
        Self::constant(T::c(x))
    }
    fn exp(self) -> Self {
        let v = self.v.exp();
        Self {
            v,
            d: self.d.map(|x| x * v),
        }
    }
    fn ln(self) -> Self {
        Self {
            v: self.v.ln(),
            d: self.d.map(|x| x / self.v),
        }
    }
    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        Self {
            v,
            d: self.d.map(|x| x / (T::c(2.0) * v)),
        }
    }
}

fn chol<T: Real>(a: &[T], m: usize) -> Vec<T> {
    let mut l = vec![T::c(0.0); m * m];
    for i in 0..m {
        for j in 0..=i {
            let mut z = a[i * m + j];
            for k in 0..j {
                z = z - l[i * m + k] * l[j * m + k];
            }
            l[i * m + j] = if i == j { z.sqrt() } else { z / l[j * m + j] };
        }
    }
    l
}
fn solve<T: Real>(l: &[T], b: &[T], m: usize) -> Vec<T> {
    let mut x = b.to_vec();
    for i in 0..m {
        for j in 0..i {
            x[i] = x[i] - l[i * m + j] * x[j];
        }
        x[i] = x[i] / l[i * m + i];
    }
    for i in (0..m).rev() {
        for j in i + 1..m {
            x[i] = x[i] - l[j * m + i] * x[j];
        }
        x[i] = x[i] / l[i * m + i];
    }
    x
}
fn logdet<T: Real>(l: &[T], m: usize) -> T {
    (0..m).fold(T::c(0.0), |s, i| s + T::c(2.0) * l[i * m + i].ln())
}
// Packed sufficient statistics: M0, M1, M2, A'A, A'y, A'X,
// X'X, X'y, y'y. All matrices row-major. No observation-level
// information is discarded for this Gaussian identity-link model.
fn spatial<const N: usize>(d: &[f64], n: usize, m: usize, p: usize, t: &[f64]) -> Vec<f64> {
    type D<const K: usize> = Dual<f64, K>;
    let th: Vec<D<N>> = t
        .iter()
        .enumerate()
        .map(|(i, &v)| D::variable(v, i))
        .collect();
    let ss = (th[p] * D::c(2.0)).exp();
    let k2 = (th[p + 1] * D::c(2.0)).exp();
    let tau2 = (th[p + 2] * D::c(2.0)).exp();
    let mm = m * m;
    let q: Vec<D<N>> = (0..mm)
        .map(|i| {
            tau2 * (k2 * k2 * D::c(d[i]) + D::c(2.0) * k2 * D::c(d[mm + i]) + D::c(d[2 * mm + i]))
        })
        .collect();
    let h: Vec<D<N>> = (0..mm).map(|i| q[i] + D::c(d[3 * mm + i]) / ss).collect();
    let base = 4 * mm;
    let b: Vec<D<N>> = (0..m)
        .map(|i| {
            let ax = (0..p).fold(D::c(0.0), |s, j| s + D::c(d[base + m + i * p + j]) * th[j]);
            (D::c(d[base + i]) - ax) / ss
        })
        .collect();
    let xx = base + m + m * p;
    let xy = xx + p * p;
    let yy = xy + p;
    let mut rr = D::c(d[yy]);
    for i in 0..p {
        rr = rr - D::c(2.0 * d[xy + i]) * th[i];
        for j in 0..p {
            rr = rr + th[i] * D::c(d[xx + i * p + j]) * th[j];
        }
    }
    let lq = chol(&q, m);
    let lh = chol(&h, m);
    let u = solve(&lh, &b, m);
    let bu = (0..m).fold(D::c(0.0), |s, i| s + b[i] * u[i]);
    let f = D::c(0.5)
        * (D::c(n as f64 * (2.0 * std::f64::consts::PI).ln())
            + D::c(n as f64) * ss.ln()
            + logdet(&lh, m)
            - logdet(&lq, m)
            + rr / ss
            - bu);
    let mut out = vec![f.v];
    out.extend(f.d);
    out
}
/// Narrow .C ABI. Buffers and lengths must be provided by R/bridge.R.
/// status=0 denotes finite output; status=1 denotes invalid dimensions/values.
#[no_mangle]
pub unsafe extern "C" fn sdm_spatial(
    data: *const f64,
    len: *const i32,
    n: *const i32,
    m: *const i32,
    p: *const i32,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
) {
    *status = 1;
    let (nn, mm, pp, ll) = (*n, *m, *p, *len);
    if nn <= 0 || mm <= 0 || mm > 4096 || !(1..=8).contains(&pp) || ll <= 0 {
        return;
    }
    let (nn, mm, pp) = (nn as usize, mm as usize, pp as usize);
    if ll as usize != 4 * mm * mm + mm + mm * pp + pp * pp + pp + 1 {
        return;
    }
    let d = std::slice::from_raw_parts(data, ll as usize);
    let t = std::slice::from_raw_parts(theta, pp + 3);
    if !d.iter().chain(t).all(|v| v.is_finite()) {
        return;
    }
    let r = match pp {
        1 => spatial::<4>(d, nn, mm, pp, t),
        2 => spatial::<5>(d, nn, mm, pp, t),
        3 => spatial::<6>(d, nn, mm, pp, t),
        4 => spatial::<7>(d, nn, mm, pp, t),
        5 => spatial::<8>(d, nn, mm, pp, t),
        6 => spatial::<9>(d, nn, mm, pp, t),
        7 => spatial::<10>(d, nn, mm, pp, t),
        _ => spatial::<11>(d, nn, mm, pp, t),
    };
    if r.iter().all(|v| v.is_finite()) {
        std::slice::from_raw_parts_mut(out, r.len()).copy_from_slice(&r);
        *status = 0;
    }
}
#[no_mangle]
pub unsafe extern "C" fn sdm_binomial(
    x: *const f64,
    y: *const f64,
    n: *const i32,
    p: *const i32,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
) {
    *status = 1;
    let (nn, pp) = (*n, *p);
    if nn <= 0 || pp <= 0 || pp > 1000 {
        return;
    }
    let (nn, pp) = (nn as usize, pp as usize);
    let xx = std::slice::from_raw_parts(x, nn * pp);
    let yy = std::slice::from_raw_parts(y, nn);
    let t = std::slice::from_raw_parts(theta, pp);
    if !xx.iter().chain(yy).chain(t).all(|v| v.is_finite())
        || !yy.iter().all(|&v| v == 0.0 || v == 1.0)
    {
        return;
    }
    let o = std::slice::from_raw_parts_mut(out, pp + 1);
    o.fill(0.0);
    for i in 0..nn {
        let eta = (0..pp).map(|j| xx[i * pp + j] * t[j]).sum::<f64>();
        let prob = if eta >= 0.0 {
            1.0 / (1.0 + (-eta).exp())
        } else {
            let z = eta.exp();
            z / (1.0 + z)
        };
        o[0] += eta.max(0.0) - yy[i] * eta + (-eta.abs()).exp().ln_1p();
        for j in 0..pp {
            o[j + 1] += xx[i * pp + j] * (prob - yy[i]);
        }
    }
    if o.iter().all(|v| v.is_finite()) {
        *status = 0;
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cholesky_solve() {
        let a = vec![4., 1., 1., 3.];
        let l = chol(&a, 2);
        let x = solve(&l, &[1., 2.], 2);
        assert!((x[0] - 1. / 11.).abs() < 1e-12);
        assert!((x[1] - 7. / 11.).abs() < 1e-12);
    }
    #[test]
    fn logdet_derivative() {
        let x = Dual::<f64, 1>::variable(4., 0);
        let l = chol(&[x, Dual::c(1.), Dual::c(1.), Dual::c(3.)], 2);
        let f = logdet(&l, 2);
        assert!((f.d[0] - 3. / 11.).abs() < 1e-12);
    }
}
