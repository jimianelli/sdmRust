// At the conditional mode the implicit derivative is du/dtheta = -H^-1 f_u,theta.
// For a scalar marginal likelihood, its transpose needs only one sparse solve.
use super::{
    ar1_weights, correlation, eta_ad, Data, Dual, Instant, Observation, Real, SpatialPrior, D,
};

impl Data<'_> {
    pub(super) fn observation_variances(&self, inverse_entries: &[f64]) -> Vec<f64> {
        let mut variances = vec![0.; self.n];
        for k in 0..self.hv.len() {
            variances[self.oi[k] as usize] += inverse_entries[self.hi[k] as usize] * self.hv[k];
        }
        variances
    }

    pub(super) fn logdet_mode_score<F: Observation>(
        &self,
        t: &[f64],
        u: &[f64],
        variances: &[f64],
    ) -> Vec<f64> {
        let mut score = vec![0.; self.m];
        let (phi, shape) = F::distribution(t, self.p);
        type Jet = Dual<f64, 1>;
        for (i, eta) in self.eta(t, u).into_iter().enumerate() {
            let third =
                eta_ad::<F, Jet>(Jet::variable(eta, 0), self.y[i], Jet::c(phi), Jet::c(shape))
                    .2
                    .d[0];
            for k in self.bp[i] as usize..self.bp[i + 1] as usize {
                score[self.bi[k] as usize] += self.bv[k] * third * variances[i];
            }
        }
        score
    }

    // Contract dQ with the joint quadratic, the selected inverse and the
    // implicit-mode term. The three finite-element bases share coefficients
    // within each temporal band. Pure Cholesky fill contributes nothing.
    fn prior_derivative<F: Observation>(&self, t: &[D], u: &[f64], adj: &[f64], v: &[f64]) -> D {
        let mut weights = [[0.; 3]; 3];
        let mut smooth = vec![0.; self.ns];
        for j in 0..self.m {
            for slot in self.pat.col(j) {
                let group = self.group[slot];
                let basis = [
                    self.q[slot],
                    self.q[self.nz + slot],
                    self.q[2 * self.nz + slot],
                ];
                if group < 0 && basis == [0.; 3] {
                    continue;
                }
                let i = self.pat.rows[slot] as usize;
                let energy = if i == j {
                    0.5 * u[i] * u[i] - v[i] * u[i]
                } else {
                    u[i] * u[j] - v[i] * u[j] - v[j] * u[i]
                };
                let w = energy + 0.5 * adj[slot];
                if group >= 0 {
                    smooth[group as usize] += w;
                } else {
                    for (sum, a) in weights[(-group - 1) as usize].iter_mut().zip(basis) {
                        *sum += w * a;
                    }
                }
            }
        }
        let k2 = (D::c(2.) * t[self.p + 1]).exp();
        let tau2 = (D::c(2.) * t[self.p + 2]).exp();
        let temporal = ar1_weights(correlation(t[self.p + F::EXTRA]));
        let mut derivative = D::c(0.);
        for (w, band) in weights.iter().zip(temporal) {
            derivative = derivative
                + band * tau2 * (k2 * k2 * D::c(w[0]) + D::c(2. * w[1]) * k2 + D::c(w[2]));
        }
        for (s, w) in smooth.into_iter().enumerate() {
            derivative = derivative + D::c(w) * (D::c(-2.) * t[self.p + F::EXTRA + 1 + s]).exp();
        }
        derivative
    }

    pub(super) fn ar1_adjoint<F: Observation>(
        &self,
        t: &[f64],
        th: &[D],
        u: &[f64],
        prior: &SpatialPrior,
        profile: &mut [f64; 9],
    ) -> Option<D> {
        let tick = Instant::now();
        let q = self.precision::<F, _>(t);
        let (joint, g, mut factor) = self.derivatives::<F, _>(t, u, &q);
        profile[3] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        let log_h = self.pat.factor(&mut factor, &mut vec![0.; self.m]);
        if !log_h.is_finite() {
            return None;
        }
        profile[4] += tick.elapsed().as_secs_f64();

        let tick = Instant::now();
        let adj = self.pat.logdet_gradient(&factor);
        profile[8] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        let variances = self.observation_variances(&adj);
        let mut v = self.logdet_mode_score::<F>(t, u, &variances);
        for (x, score) in v.iter_mut().zip(g) {
            *x = 0.5 * *x + score;
        }
        self.pat.solve(&factor, &mut v);
        profile[4] += tick.elapsed().as_secs_f64();

        let tick = Instant::now();
        let mut result = self.prior_derivative::<F>(th, u, &adj, &v);
        result.v = joint + 0.5 * log_h;
        let (phi, shape) = F::distribution(th, self.p);
        let eta = self.eta(th, &u.iter().map(|&x| D::c(x)).collect::<Vec<_>>());
        for (i, linear_predictor) in eta.into_iter().enumerate() {
            let bv: f64 = (self.bp[i] as usize..self.bp[i + 1] as usize)
                .map(|k| self.bv[k] * v[self.bi[k] as usize])
                .sum();
            let (value, score, curvature) = eta_ad::<F, D>(linear_predictor, self.y[i], phi, shape);
            for j in 0..t.len() {
                result.d[j] += value.d[j] + 0.5 * variances[i] * curvature.d[j] - bv * score.d[j];
            }
        }
        profile[5] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        result = result + F::constant(self.y, phi, shape)?;
        profile[6] += tick.elapsed().as_secs_f64();
        let tick = Instant::now();
        result =
            result - D::c(0.5) * prior.logdet(th, self.p, self.m - prior.vertices * prior.years);
        profile[7] += tick.elapsed().as_secs_f64();
        Some(result)
    }
}
