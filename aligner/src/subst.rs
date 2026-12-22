//! HKY85 substitution model and its transition-probability matrices.
//!
//! The rate matrix is `Q[i][j] = mu * phi[j] * (kappa if i<->j is a transition
//! else 1)` for `i != j`, with `mu` fixed by `-sum_i phi[i] Q[i][i] = 1`, so one
//! unit of branch length is one expected substitution per site.

/// `true` when `a <-> b` is a transition (A<->G or C<->T).
pub fn is_transition(a: usize, b: usize) -> bool {
    (a == 0 && b == 2) || (a == 2 && b == 0) || (a == 1 && b == 3) || (a == 3 && b == 1)
}

#[derive(Clone, Debug)]
pub struct Hky {
    pub phi: [f64; 4],
    pub kappa: f64,
}

impl Default for Hky {
    fn default() -> Self {
        Hky { phi: [0.25; 4], kappa: 2.0 }
    }
}

impl Hky {
    /// Rate matrix, normalised to one expected substitution per unit time.
    pub fn rate_matrix(&self) -> [[f64; 4]; 4] {
        let mut q = [[0.0f64; 4]; 4];
        for i in 0..4 {
            let mut row = 0.0;
            for j in 0..4 {
                if i != j {
                    let r = self.phi[j] * if is_transition(i, j) { self.kappa } else { 1.0 };
                    q[i][j] = r;
                    row += r;
                }
            }
            q[i][i] = -row;
        }
        let scale: f64 = -(0..4).map(|i| self.phi[i] * q[i][i]).sum::<f64>();
        let mu = 1.0 / scale;
        for i in 0..4 {
            for j in 0..4 {
                q[i][j] *= mu;
            }
        }
        q
    }

    /// `P(t) = exp(Q t)`, by scaling and squaring with a Taylor series.
    pub fn transition_matrix(&self, t: f64) -> [[f64; 4]; 4] {
        let q = self.rate_matrix();
        expm_scaled(&q, t)
    }
}

/// `exp(A t)` for a 4x4 generator, by scaling and squaring.
pub fn expm_scaled(a: &[[f64; 4]; 4], t: f64) -> [[f64; 4]; 4] {
    let norm: f64 = (0..4)
        .map(|i| (0..4).map(|j| a[i][j].abs()).sum::<f64>())
        .fold(0.0f64, f64::max)
        * t.abs();
    let m = if norm <= 0.5 { 0usize } else { (norm / 0.5).log2().ceil() as usize };
    let s = t / (1u64 << m) as f64;

    // Taylor series of exp(A s); with |A s| <= 0.5 this is accurate to 1e-18
    // by the 18th term.
    let mut term = [[0.0f64; 4]; 4];
    let mut acc = [[0.0f64; 4]; 4];
    for i in 0..4 {
        term[i][i] = 1.0;
        acc[i][i] = 1.0;
    }
    for k in 1..19 {
        let mut next = [[0.0f64; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                let mut v = 0.0;
                for l in 0..4 {
                    v += term[i][l] * a[l][j];
                }
                next[i][j] = v * s / k as f64;
            }
        }
        term = next;
        for i in 0..4 {
            for j in 0..4 {
                acc[i][j] += term[i][j];
            }
        }
    }
    for _ in 0..m {
        let mut sq = [[0.0f64; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                let mut v = 0.0;
                for l in 0..4 {
                    v += acc[i][l] * acc[l][j];
                }
                sq[i][j] = v;
            }
        }
        acc = sq;
    }
    acc
}
