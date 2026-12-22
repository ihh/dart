//! Model parameters, and the transition matrix they induce.

use crate::alphabet::NCTX;
use crate::states::*;
use crate::subst::Hky;

/// Composition-model index: 0, 1, 2 are codon positions, 3 is intergenic, 4 is
/// the null model. The null is the same third-order family as the signal
/// models, which is what makes the log-odds free of coding signal; it is a
/// separate table from the intergenic one, and is estimated from every position
/// of both sequences.
pub const NFRAME: usize = 5;
pub const IG: usize = 3;
pub const NUL: usize = 4;

/// Emission composition: `pi[f][ctx][base] = P(base | preceding three bases, f)`.
pub type Pi = Vec<[[f64; 4]; NCTX]>;

#[derive(Clone, Debug)]
pub struct Params {
    pub pi: Pi,
    pub hky: Hky,
    /// Expected substitutions between `x` and `y` at each codon position, and
    /// in intergenic sequence. Each lineage gets half of it. The entry at
    /// `NUL` is unused.
    pub t: [f64; NFRAME],
    /// Probability of opening a gap from a coding / intergenic match.
    pub gamma_c: f64,
    pub gamma_i: f64,
    /// Probability of extending a coding / intergenic gap.
    pub eps_c: f64,
    pub eps_i: f64,
    /// Weight of a gene start out of intergenic, and of a gene stop out of the
    /// third codon position.
    pub tau_start: f64,
    pub tau_stop: f64,
    /// Weight of termination, from every state.
    pub tau_end: f64,
    /// Relative weight of closing a coding gap whose length is not a multiple
    /// of three. `psi = 0` forbids frameshifting indels outright.
    pub psi: f64,
}

impl Default for Params {
    fn default() -> Self {
        let mut pi: Pi = vec![[[0.25; 4]; NCTX]; NFRAME];
        // A mild third-codon-position wobble, so that the default is not
        // degenerate in frame.
        for ctx in 0..NCTX {
            pi[2][ctx] = [0.22, 0.28, 0.28, 0.22];
        }
        for f in 0..NFRAME {
            for ctx in 0..NCTX {
                normalise(&mut pi[f][ctx]);
            }
        }
        Params {
            pi,
            hky: Hky::default(),
            t: [0.15, 0.10, 0.60, 0.35, 0.0],
            gamma_c: 0.005,
            gamma_i: 0.02,
            eps_c: 0.6,
            eps_i: 0.7,
            tau_start: 0.002,
            tau_stop: 0.0005,
            tau_end: 1e-5,
            psi: 0.0,
        }
    }
}

pub fn normalise(v: &mut [f64; 4]) {
    let s: f64 = v.iter().sum();
    if s > 0.0 {
        for x in v.iter_mut() {
            *x /= s;
        }
    } else {
        *v = [0.25; 4];
    }
}

impl Params {
    /// Base composition implied by the null composition model, used
    /// as the substitution model's equilibrium so that the match and insert
    /// states agree on the marginal distribution of a base to first order in
    /// the branch length.
    pub fn null_composition(&self) -> [f64; 4] {
        let mut acc = [0.0f64; 4];
        for ctx in 0..NCTX {
            for b in 0..4 {
                acc[b] += self.pi[NUL][ctx][b];
            }
        }
        normalise(&mut acc);
        acc
    }

    /// `exp(Q t_f / 2)`: one lineage's share of the divergence at each frame.
    pub fn half_matrices(&self) -> [[[f64; 4]; 4]; NFRAME] {
        let mut out = [[[0.0f64; 4]; 4]; NFRAME];
        for f in 0..NFRAME {
            out[f] = self.hky.transition_matrix(self.t[f] * 0.5);
        }
        out
    }

    /// Raw transition weights out of one state, as `(target state, weight)`
    /// pairs together with the termination weight. Probabilities are these
    /// weights normalised; `Transitions::from_params` does the normalising.
    fn raw_out(&self, s: usize) -> (Vec<(usize, f64)>, f64) {
        let r = region_of(s);
        let a = align_of(s);
        let tgt = successor_region(r, a);
        let mut out = Vec::with_capacity(4);
        match a {
            M => {
                if r == INTERGENIC {
                    out.push((state(INTERGENIC, M), 1.0 - 2.0 * self.gamma_i));
                    out.push((state(INTERGENIC, X), self.gamma_i));
                    out.push((state(INTERGENIC, Y), self.gamma_i));
                    out.push((state(coding(0, 0), M), self.tau_start));
                } else {
                    out.push((state(tgt, M), 1.0 - 2.0 * self.gamma_c));
                    out.push((state(tgt, X), self.gamma_c));
                    out.push((state(tgt, Y), self.gamma_c));
                    // A gene stops only at a codon boundary and only when the
                    // two frames agree, so a gene spans a whole number of
                    // codons in both sequences.
                    if r == coding(2, 0) {
                        out.push((state(INTERGENIC, M), self.tau_stop));
                    }
                }
            }
            X | Y => {
                let eps = if r == INTERGENIC { self.eps_i } else { self.eps_c };
                let shift = match delta(tgt) {
                    None => 1.0,
                    Some(0) => 1.0,
                    Some(_) => self.psi,
                };
                out.push((state(tgt, a), eps));
                out.push((state(tgt, M), (1.0 - eps) * shift));
            }
            _ => unreachable!(),
        }
        (out, self.tau_end)
    }

    pub fn transitions(&self) -> Transitions {
        let mut edges = Vec::new();
        let mut end = [0.0f64; NSTATE];
        for s in 0..NSTATE {
            let (raw, we) = self.raw_out(s);
            let total: f64 = raw.iter().map(|&(_, w)| w).sum::<f64>() + we;
            if total <= 0.0 {
                continue;
            }
            for (t, w) in raw {
                if w > 0.0 {
                    edges.push(Edge { from: s, to: t, prob: w / total });
                }
            }
            end[s] = we / total;
        }
        let mut begin = [0.0f64; NSTATE];
        let bw = [
            (state(INTERGENIC, M), 1.0),
            (state(INTERGENIC, X), self.gamma_i),
            (state(INTERGENIC, Y), self.gamma_i),
            (state(coding(0, 0), M), self.tau_start),
        ];
        let bt: f64 = bw.iter().map(|&(_, w)| w).sum();
        for (s, w) in bw {
            begin[s] = w / bt;
        }
        Transitions::new(edges, begin, end)
    }
}
