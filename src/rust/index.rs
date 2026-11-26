// Annual area-weighted sums for an intercept and a single stationary Tweedie field.
use super::{eta_ad, unpack, Data, Observation, Tweedie, D};
use crate::{Dual, Real};
use std::slice::from_raw_parts;

struct Projection<'a> {
    ptr: &'a [i32],
    col: &'a [i32],
    val: &'a [f64],
    block: &'a [i32],
    area: &'a [f64],
    years: usize,
}

impl Data<'_> {
    fn annual_index(
        &self,
        t: &[f64],
        u: &[f64],
        grid: &Projection,
        correct: bool,
    ) -> Option<Vec<f64>> {
        let th: Vec<_> = t
            .iter()
            .enumerate()
            .map(|(j, &x)| D::variable(x, j))
            .collect();
        let mode: Vec<_> = u.iter().map(|&x| D::c(x)).collect();
        let q = self.precision::<Tweedie, _>(&th);
        let (_, mixed, h) = self.derivatives::<Tweedie, _>(&th, &mode, &q);
        let mut factor: Vec<_> = h.iter().map(|x| x.v).collect();
        drop(h);
        if !self
            .pat
            .factor(&mut factor, &mut vec![0.; self.m])
            .is_finite()
        {
            return None;
        }

        // d log|H| / d H_ij gives the selected inverse, doubled off-diagonal.
        let mut adj = Vec::new();
        let mut skew = vec![0.; self.m];
        if correct {
            adj = self.pat.logdet_gradient(&factor);
            let mut v_obs = vec![0.; self.n];
            for k in 0..self.hv.len() {
                v_obs[self.oi[k] as usize] += adj[self.hi[k] as usize] * self.hv[k];
            }
            let (phi, p) = Tweedie::distribution(t, self.p);
            type Jet = Dual<f64, 1>;
            for (i, eta) in self.eta(t, u).into_iter().enumerate() {
                let third = eta_ad::<Tweedie, Jet>(
                    Jet::variable(eta, 0),
                    self.y[i],
                    Jet::c(phi),
                    Jet::c(p),
                )
                .2
                .d[0];
                for k in self.bp[i] as usize..self.bp[i + 1] as usize {
                    skew[self.bi[k] as usize] += self.bv[k] * third * v_obs[i];
                }
            }
            self.pat.solve(&factor, &mut skew);
        }
        let stride = 3 + t.len();
        let mut out = vec![0.; grid.years * stride];
        let mut gradient = vec![vec![0.; self.m]; grid.years];
        for (i, &year) in grid.block.iter().enumerate() {
            let year = year as usize;
            let row = grid.ptr[i] as usize..grid.ptr[i + 1] as usize;
            let eta = t[0]
                + row
                    .clone()
                    .map(|k| grid.val[k] * u[grid.col[k] as usize])
                    .sum::<f64>();
            let value = grid.area[i] * eta.exp();
            let mut projected_var = 0.;
            let mut projected_skew = 0.;
            for a in row.clone() {
                let j = grid.col[a] as usize;
                gradient[year][j] += value * grid.val[a];
                if correct {
                    projected_skew += grid.val[a] * skew[j];
                    for b in a..row.end {
                        let k = grid.col[b] as usize;
                        let col = self.pat.col(j.min(k));
                        let pos = self.pat.rows[col.clone()]
                            .binary_search(&(j.max(k) as i32))
                            .ok()?;
                        projected_var += grid.val[a] * grid.val[b] * adj[col.start + pos];
                    }
                }
            }
            let dst = &mut out[year * stride..(year + 1) * stride];
            dst[0] += value;
            dst[1] += value * (1. + 0.5 * (projected_var - projected_skew));
        }
        for (year, g) in gradient.into_iter().enumerate() {
            let dst = &mut out[year * stride..(year + 1) * stride];
            let mut solution = g.clone();
            self.pat.solve(&factor, &mut solution);
            dst[2] = g.iter().zip(&solution).map(|(a, b)| a * b).sum();
            // Total fixed-effect gradient includes the dependence of the mode on theta.
            dst[3] = dst[0];
            for (deriv, &v) in mixed.iter().zip(&solution) {
                for j in 0..t.len() {
                    dst[3 + j] -= deriv.d[j] * v;
                }
            }
        }
        out.iter().all(|x| x.is_finite()).then_some(out)
    }
}

// The registered .Call wrapper checks all R types and buffer lengths.
#[no_mangle]
pub unsafe extern "C" fn sdm_index_calc(
    dm: *const i32,
    ix: *const i32,
    z: *const f64,
    theta: *const f64,
    mode: *const f64,
    ptr: *const i32,
    col: *const i32,
    val: *const f64,
    block: *const i32,
    area: *const f64,
    n: i32,
    nval: i32,
    years: i32,
    correct: i32,
    output: *mut f64,
) -> i32 {
    let dm = from_raw_parts(dm, 9);
    let Some(d) = unpack::<Tweedie>(
        true,
        dm,
        from_raw_parts(ix, dm[7] as usize),
        from_raw_parts(z, dm[8] as usize),
    ) else {
        return 1;
    };
    if d.p != 1 || d.ns != 0 {
        return 1;
    }
    let n = n as usize;
    let grid = Projection {
        ptr: from_raw_parts(ptr, n + 1),
        col: from_raw_parts(col, nval as usize),
        val: from_raw_parts(val, nval as usize),
        block: from_raw_parts(block, n),
        area: from_raw_parts(area, n),
        years: years as usize,
    };
    if grid.ptr[0] != 0
        || grid.ptr[n] != nval
        || grid.ptr.windows(2).any(|p| p[0] >= p[1])
        || grid.col.iter().any(|&x| x < 0 || x as usize >= d.m)
        || grid.block.iter().any(|&x| x < 0 || x >= years)
        || grid.area.iter().any(|x| !x.is_finite() || *x < 0.)
        || grid.val.iter().any(|x| !x.is_finite())
    {
        return 1;
    }
    match d.annual_index(
        from_raw_parts(theta, 6),
        from_raw_parts(mode, d.m),
        &grid,
        correct != 0,
    ) {
        None => 1,
        Some(v) => {
            std::slice::from_raw_parts_mut(output, v.len()).copy_from_slice(&v);
            0
        }
    }
}
