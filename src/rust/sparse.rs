// Fixed symbolic structure: lower CSC factor columns and their transpose
// incidence (for each row, earlier columns and the index of the row entry).
use super::{Dual, Real};

pub(super) struct Pattern<'a> {
    cp: &'a [i32],
    pub(super) rows: &'a [i32],
    rp: &'a [i32],
    prev: &'a [i32],
    positions: &'a [i32],
    // Exclusive end of the contiguous row run containing each factor entry.
    run_end: Vec<i32>,
}

impl<'a> Pattern<'a> {
    pub(super) fn parse(idx: &'a [i32], m: usize, nz: usize) -> Option<Self> {
        if nz < m || idx.len() != 3 * nz + 2 {
            return None;
        }
        let (cp, rem) = idx.split_at(m + 1);
        let (rows, rem) = rem.split_at(nz);
        let (rp, rem) = rem.split_at(m + 1);
        let (prev, positions) = rem.split_at(nz - m);
        if cp[0] != 0
            || cp[m] != nz as i32
            || rp[0] != 0
            || rp[m] != (nz - m) as i32
            || cp.iter().any(|&v| v < 0 || v > nz as i32)
            || rp.iter().any(|&v| v < 0 || v > (nz - m) as i32)
            || cp.windows(2).any(|w| w[0] >= w[1])
            || rp.windows(2).any(|w| w[0] > w[1])
        {
            return None;
        }
        for j in 0..m {
            let col = &rows[cp[j] as usize..cp[j + 1] as usize];
            if col[0] != j as i32
                || col[col.len() - 1] >= m as i32
                || col.windows(2).any(|w| w[0] >= w[1])
            {
                return None;
            }
            let mut last = -1;
            for k in rp[j] as usize..rp[j + 1] as usize {
                let c = prev[k];
                if c < 0 || c <= last || c >= j as i32 {
                    return None;
                }
                let cidx = c as usize;
                let pos = positions[k];
                if pos <= cp[cidx] || pos >= cp[cidx + 1] || rows[pos as usize] != j as i32 {
                    return None;
                }
                last = c;
            }
        }
        let mut run_end = Vec::new();
        if nz / m.max(1) >= 8 {
            let runs = m
                + (0..m)
                    .map(|j| {
                        rows[cp[j] as usize..cp[j + 1] as usize]
                            .windows(2)
                            .filter(|w| w[1] - w[0] > 1)
                            .count()
                    })
                    .sum::<usize>();
            // Indexing individual rows is cheaper when little of L is contiguous.
            if nz / runs >= 8 {
                run_end.resize(nz, 0);
                for j in 0..m {
                    let mut start = cp[j] as usize;
                    let end = cp[j + 1] as usize;
                    for i in start + 1..end {
                        if rows[i] != rows[i - 1] + 1 {
                            run_end[start..i].fill(i as i32);
                            start = i;
                        }
                    }
                    run_end[start..end].fill(end as i32);
                }
            }
        }
        Some(Self {
            run_end,
            cp,
            rows,
            rp,
            prev,
            positions,
        })
    }

    #[inline]
    pub(super) fn col(&self, j: usize) -> std::ops::Range<usize> {
        self.cp[j] as usize..self.cp[j + 1] as usize
    }

    // Cholesky updates can start halfway through a run. Each returned pair
    // addresses the same consecutive rows in the factor and dense workspace.
    #[inline]
    fn runs(
        &self,
        start: usize,
        end: usize,
    ) -> impl Iterator<Item = (std::ops::Range<usize>, std::ops::Range<usize>)> + '_ {
        let mut at = start;
        std::iter::from_fn(move || {
            if at == end {
                return None;
            }
            let first = at;
            at = self.run_end[first] as usize;
            let row = self.rows[first] as usize;
            Some((first..at, row..row + (at - first)))
        })
    }

    pub(super) fn factor<T: Real>(&self, l: &mut [T], work: &mut [T]) -> T {
        let mut ld = T::c(0.0);
        for j in 0..work.len() {
            let col = self.col(j);
            for i in col.clone() {
                work[self.rows[i] as usize] = l[i];
            }
            for k in self.rp[j] as usize..self.rp[j + 1] as usize {
                let c = self.prev[k] as usize;
                let pos = self.positions[k] as usize;
                let scale = l[pos];
                let end = self.cp[c + 1] as usize;
                if self.run_end.is_empty() {
                    for i in pos..end {
                        let row = self.rows[i] as usize;
                        work[row] = work[row] - l[i] * scale;
                    }
                } else {
                    for (src, dst) in self.runs(pos, end) {
                        for (w, &v) in work[dst].iter_mut().zip(&l[src]) {
                            *w = *w - v * scale;
                        }
                    }
                }
            }
            let diag = work[j].sqrt();
            l[col.start] = diag;
            ld = ld + T::c(2.0) * diag.ln();
            let inv_diag = T::c(1.0) / diag;
            for i in col.start + 1..col.end {
                l[i] = work[self.rows[i] as usize] * inv_diag;
            }
            // The symbolic fill envelope guarantees all discovered rows are
            // in this column. Every such location is overwritten next use.
        }
        ld
    }

    /// Reverse the scalar Cholesky factorization to obtain the derivative of
    /// log|H| for each lower-triangle input slot (twice H^-1 off diagonal).
    /// The factor envelope is closed under elimination, so each work entry
    /// read in a column was initialized in that column.
    pub(super) fn logdet_gradient(&self, factor: &[f64]) -> Vec<f64> {
        let n = self.cp.len() - 1;
        let mut adj = vec![0.; factor.len()];
        let mut work = vec![0.; n];
        for j in (0..n).rev() {
            let col = self.col(j);
            let inv = 1.0 / factor[col.start];
            let mut diag = adj[col.start] + 2.0 * inv;
            for i in col.start + 1..col.end {
                work[self.rows[i] as usize] = adj[i] * inv;
                diag -= adj[i] * factor[i] * inv;
            }
            work[j] = 0.5 * diag * inv;
            for k in self.rp[j] as usize..self.rp[j + 1] as usize {
                let pos = self.positions[k] as usize;
                let scale = factor[pos];
                let mut dot = 0.;
                let end = self.cp[self.prev[k] as usize + 1] as usize;
                if self.run_end.is_empty() {
                    for i in pos..end {
                        let w = work[self.rows[i] as usize];
                        adj[i] -= scale * w;
                        dot += factor[i] * w;
                    }
                } else {
                    for (dst, src) in self.runs(pos, end) {
                        for ((a, &v), &w) in adj[dst.clone()]
                            .iter_mut()
                            .zip(&factor[dst])
                            .zip(&work[src])
                        {
                            *a -= scale * w;
                            dot += v * w;
                        }
                    }
                }
                adj[pos] -= dot;
            }
            for i in col {
                adj[i] = work[self.rows[i] as usize];
            }
        }
        adj
    }

    pub(super) fn solve<T: Real>(&self, l: &[T], x: &mut [T]) {
        for j in 0..x.len() {
            let col = self.col(j);
            x[j] = x[j] / l[col.start];
            for i in col.start + 1..col.end {
                let r = self.rows[i] as usize;
                x[r] = x[r] - l[i] * x[j];
            }
        }
        for j in (0..x.len()).rev() {
            let col = self.col(j);
            for i in col.start + 1..col.end {
                x[j] = x[j] - l[i] * x[self.rows[i] as usize];
            }
            x[j] = x[j] / l[col.start];
        }
    }
}

fn objective<const N: usize>(pat: &Pattern, d: &[f64], n: usize, p: usize, t: &[f64]) -> Vec<f64> {
    type D<const N: usize> = Dual<f64, N>;
    let m = pat.cp.len() - 1;
    let nz = pat.rows.len();
    let th: [D<N>; N] = std::array::from_fn(|i| D::variable(t[i], i));
    let ss = (th[p] * D::c(2.0)).exp();
    let k2 = (th[p + 1] * D::c(2.0)).exp();
    let tau2 = (th[p + 2] * D::c(2.0)).exp();
    let c0 = tau2 * k2 * k2;
    let c1 = tau2 * D::c(2.0) * k2;
    let ss_inv = D::c(1.0) / ss;
    let mut q = Vec::with_capacity(nz);
    let mut h = Vec::with_capacity(nz);
    for i in 0..nz {
        let z = c0 * D::c(d[i]) + c1 * D::c(d[nz + i]) + tau2 * D::c(d[2 * nz + i]);
        q.push(z);
        h.push(z + D::c(d[3 * nz + i]) * ss_inv);
    }
    let base = 4 * nz;
    let b: Vec<D<N>> = (0..m)
        .map(|i| {
            let ax = (0..p).fold(D::c(0.0), |s, j| s + D::c(d[base + m + i * p + j]) * th[j]);
            (D::c(d[base + i]) - ax) * ss_inv
        })
        .collect();
    let xx = base + m + m * p;
    let xy = xx + p * p;
    let mut rr = D::c(d[xy + p]);
    for i in 0..p {
        rr = rr - D::c(2.0 * d[xy + i]) * th[i];
        for j in 0..p {
            rr = rr + th[i] * D::c(d[xx + i * p + j]) * th[j];
        }
    }
    let mut work = vec![D::c(0.0); m];
    let ldq = pat.factor(&mut q, &mut work);
    let ldh = pat.factor(&mut h, &mut work);
    let mut u = b.clone();
    pat.solve(&h, &mut u);
    let bu = (0..m).fold(D::c(0.0), |s, i| s + b[i] * u[i]);
    let f = D::c(0.5)
        * (D::c(n as f64 * (2.0 * std::f64::consts::PI).ln()) + D::c(n as f64) * ss.ln() + ldh
            - ldq
            + rr * ss_inv
            - bu);
    let mut out = vec![f.v];
    out.extend(f.d);
    out
}

/// Internal R .C entry point. The wrapper provides pointers to live buffers
/// of the documented lengths; the pattern is structurally checked here.
#[no_mangle]
pub unsafe extern "C" fn sdm_spatial_sparse(
    data: *const f64,
    len: *const i32,
    pattern: *const i32,
    pattern_len: *const i32,
    nz: *const i32,
    n: *const i32,
    m: *const i32,
    p: *const i32,
    theta: *const f64,
    out: *mut f64,
    status: *mut i32,
) {
    *status = 1;
    if *n <= 0 || *m <= 0 || !(1..=8).contains(&*p) || *nz <= 0 || *len <= 0 || *pattern_len <= 0 {
        return;
    }
    let (n, m, p, nz) = (*n as usize, *m as usize, *p as usize, *nz as usize);
    if *len as usize != 4 * nz + m + m * p + p * p + p + 1 || *pattern_len as usize != 3 * nz + 2 {
        return;
    }
    let Some(pat) = Pattern::parse(
        std::slice::from_raw_parts(pattern, *pattern_len as usize),
        m,
        nz,
    ) else {
        return;
    };
    let d = std::slice::from_raw_parts(data, *len as usize);
    let t = std::slice::from_raw_parts(theta, p + 3);
    if !d.iter().chain(t).all(|v| v.is_finite()) {
        return;
    }
    let r = match p {
        1 => objective::<4>(&pat, d, n, p, t),
        2 => objective::<5>(&pat, d, n, p, t),
        3 => objective::<6>(&pat, d, n, p, t),
        4 => objective::<7>(&pat, d, n, p, t),
        5 => objective::<8>(&pat, d, n, p, t),
        6 => objective::<9>(&pat, d, n, p, t),
        7 => objective::<10>(&pat, d, n, p, t),
        _ => objective::<11>(&pat, d, n, p, t),
    };
    if r.iter().all(|v| v.is_finite()) {
        std::slice::from_raw_parts_mut(out, r.len()).copy_from_slice(&r);
        *status = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn contiguous_updates_match_indexed_updates_across_gaps() {
        // Two interleaved cliques produce long runs, gaps, and update starts
        // inside a run. Exercise both directions on the identical factor.
        let n = 64;
        let mut columns = vec![0];
        let mut rows = Vec::new();
        let mut earlier = vec![Vec::new(); n];
        let mut values = Vec::new();
        for j in 0..n {
            for (i, links) in earlier.iter_mut().enumerate().skip(j) {
                if (24..40).contains(&i) != (24..40).contains(&j) {
                    continue;
                }
                if i != j {
                    links.push((j as i32, rows.len() as i32));
                }
                rows.push(i as i32);
                values.push(if i == j {
                    6.
                } else {
                    0.02 * ((i + j) % 5) as f64
                });
            }
            columns.push(rows.len() as i32);
        }
        let mut pattern = columns;
        pattern.extend_from_slice(&rows);
        let mut ptr = 0;
        pattern.push(ptr);
        for links in &earlier {
            ptr += links.len() as i32;
            pattern.push(ptr);
        }
        pattern.extend(earlier.iter().flatten().map(|&(j, _)| j));
        pattern.extend(earlier.iter().flatten().map(|&(_, pos)| pos));
        let mut pat = Pattern::parse(&pattern, n, rows.len()).unwrap();
        assert!(!pat.run_end.is_empty());
        let mut fast = values.clone();
        let ld = pat.factor(&mut fast, &mut vec![0.; n]);
        let adj = pat.logdet_gradient(&fast);
        pat.run_end.clear();
        let indexed_ld = pat.factor(&mut values, &mut vec![0.; n]);
        assert!((ld - indexed_ld).abs() < 1e-12);
        for (a, b) in fast.iter().zip(&values) {
            assert!((a - b).abs() < 1e-13);
        }
        for (a, b) in adj.iter().zip(pat.logdet_gradient(&values)) {
            assert!((a - b).abs() < 1e-13);
        }
    }

    #[test]
    fn sparse_fill_solve_and_logdet_gradient() {
        // Edges (0,1), (0,3), (1,2), (2,3) create fill (1,3).
        let pat = Pattern::parse(
            &[
                0, 3, 6, 8, 9, 0, 1, 3, 1, 2, 3, 2, 3, 3, 0, 0, 1, 2, 5, 0, 1, 0, 1, 2, 1, 4, 2, 5,
                7,
            ],
            4,
            9,
        )
        .unwrap();
        type D = Dual<f64, 1>;
        let v = D::variable(4., 0);
        let a = [
            v,
            D::c(1.),
            D::c(0.),
            D::c(1.),
            D::c(1.),
            v,
            D::c(1.),
            D::c(0.),
            D::c(0.),
            D::c(1.),
            v,
            D::c(1.),
            D::c(1.),
            D::c(0.),
            D::c(1.),
            v,
        ];
        let mut l = vec![v, D::c(1.), D::c(1.), v, D::c(1.), D::c(0.), v, D::c(1.), v];
        let mut work = [D::c(0.); 4];
        let ld = pat.factor(&mut l, &mut work);
        let adj = pat.logdet_gradient(&l.iter().map(|x| x.v).collect::<Vec<_>>());
        // For a packed symmetric matrix d logdet / d a_ij equals
        // (A^-1)_ii on the diagonal and 2 (A^-1)_ij off diagonal.
        for j in 0..4 {
            let mut e = [D::c(0.); 4];
            e[j] = D::c(1.);
            pat.solve(&l, &mut e);
            for slot in pat.col(j) {
                let i = pat.rows[slot] as usize;
                let expected = e[i].v * if j == i { 1. } else { 2. };
                assert!((adj[slot] - expected).abs() < 1e-13);
            }
        }
        let dense = super::super::chol(&a, 4);
        let expected = super::super::logdet(&dense, 4);
        assert!((ld.v - expected.v).abs() < 1e-13);
        assert!((ld.d[0] - expected.d[0]).abs() < 1e-13);
        let mut x = [D::c(3.), D::c(2.), D::c(4.), D::c(1.)];
        let want = super::super::solve(&dense, &x, 4);
        pat.solve(&l, &mut x);
        for (a, b) in x.iter().zip(want) {
            assert!((a.v - b.v).abs() < 1e-13);
            assert!((a.d[0] - b.d[0]).abs() < 1e-13);
        }
    }
}
