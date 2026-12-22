//! Per-position emission tables.
//!
//! Every emission is expressed as an odds ratio against the third-order null
//! model `pi[NUL]`, one factor per base consumed. The null cancels exactly from
//! every posterior, so this is a change of units rather than of model; what it
//! buys is that the dynamic programming values stay near one, and that the
//! forward total is directly the log-odds score of the pair.
//!
//! # The match emission
//!
//! An insert state consumes one base of one fully observed sequence, so its
//! third-order context is a function of the position alone. A match state is
//! different: the context that governs an ancestral base is the *ancestor's*,
//! which is not observed. Summing over it exactly would put 64 ancestral
//! contexts into the hidden state.
//!
//! Instead the ancestral composition is pooled from the two observed contexts
//! as a normalised geometric mean,
//!
//! ```text
//!   Ptilde(a | cx, cy) = sqrt( pi[fx][cx][a] * pi[fy][cy][a] ) / Z,
//!   P(x_i, y_j | cx, cy, fx, fy)
//!       = sum_a Ptilde(a | cx, cy) * Mhalf[fx][a][x_i] * Mhalf[fy][a][y_j],
//! ```
//!
//! which is exact whenever the two contexts agree and whenever the two frames
//! agree, and otherwise interpolates between them. Each factor is a dot product
//! of two precomputed four-vectors, so a match emission costs eight
//! multiplications and one division.

use crate::alphabet::{context_at, AMBIG};
use crate::params::{Params, IG, NFRAME, NUL};
use crate::states::{frame_x, frame_y, NREGION};

/// Composition index used by each sequence in each region.
pub fn region_frames() -> [(usize, usize); NREGION] {
    let mut out = [(IG, IG); NREGION];
    for r in 0..NREGION {
        out[r] = (frame_x(r).unwrap_or(IG), frame_y(r).unwrap_or(IG));
    }
    out
}

/// Emission vectors for one sequence, laid out for sequential access.
pub struct SeqEmit {
    pub len: usize,
    /// The encoded sequence, and its third-order context at each position.
    pub base: Vec<u8>,
    pub ctx: Vec<u16>,
    /// `ins[(k * NFRAME) + f]`: odds of emitting base `k` from an insert state
    /// whose composition index is `f`.
    pub ins: Vec<f64>,
    /// `u[((k * NFRAME) + f) * 4 + a]`: `sqrt(pi[f][ctx][a]) * Mhalf[f][a][b_k]`,
    /// divided by this position's null probability.
    pub u: Vec<f64>,
    /// `s[((k * NFRAME) + f) * 4 + a]`: `sqrt(pi[f][ctx][a])`.
    pub s: Vec<f64>,
}

impl SeqEmit {
    pub fn new(seq: &[u8], p: &Params) -> SeqEmit {
        let half = p.half_matrices();
        let n = seq.len();
        let mut ctxs = vec![0u16; n];
        let mut ins = vec![0.0f64; n * NFRAME];
        let mut u = vec![0.0f64; n * NFRAME * 4];
        let mut s = vec![0.0f64; n * NFRAME * 4];
        for k in 0..n {
            let ctx = context_at(seq, k);
            ctxs[k] = ctx as u16;
            let b = seq[k];
            let null = if b == AMBIG { 1.0 } else { p.pi[NUL][ctx][b as usize] };
            let inv_null = if null > 0.0 { 1.0 / null } else { 0.0 };
            for f in 0..NFRAME {
                let pif = &p.pi[f][ctx];
                ins[k * NFRAME + f] =
                    if b == AMBIG { 1.0 } else { pif[b as usize] * inv_null };
                let base = (k * NFRAME + f) * 4;
                for a in 0..4 {
                    let sq = pif[a].sqrt();
                    s[base + a] = sq;
                    let m = if b == AMBIG { 1.0 } else { half[f][a][b as usize] };
                    u[base + a] = sq * m * inv_null;
                }
            }
        }
        SeqEmit { len: n, base: seq.to_vec(), ctx: ctxs, ins, u, s }
    }

    #[inline]
    pub fn ins_odds(&self, k: usize, f: usize) -> f64 {
        self.ins[k * NFRAME + f]
    }
}

/// Odds of the match emission at `(i, j)` (zero-based base indices) for every
/// region, written into `out`.
/// Odds of the match emission at `(i, j)` (zero-based base indices) for each
/// region in `want`, written into `out` at that region's index.
#[inline]
pub fn match_odds_for(
    ex: &SeqEmit,
    ey: &SeqEmit,
    i: usize,
    j: usize,
    rf: &[(usize, usize); NREGION],
    want: &[usize],
    out: &mut [f64; NREGION],
) {
    let ub = i * NFRAME * 4;
    let vb = j * NFRAME * 4;
    for &r in want {
        let (fx, fy) = rf[r];
        let ua = &ex.u[ub + fx * 4..ub + fx * 4 + 4];
        let va = &ey.u[vb + fy * 4..vb + fy * 4 + 4];
        let sa = &ex.s[ub + fx * 4..ub + fx * 4 + 4];
        let ta = &ey.s[vb + fy * 4..vb + fy * 4 + 4];
        let num = ua[0] * va[0] + ua[1] * va[1] + ua[2] * va[2] + ua[3] * va[3];
        let den = sa[0] * ta[0] + sa[1] * ta[1] + sa[2] * ta[2] + sa[3] * ta[3];
        out[r] = if den > 0.0 { num / den } else { 0.0 };
    }
}

/// Every region's match emission.
#[inline]
pub fn match_odds(
    ex: &SeqEmit,
    ey: &SeqEmit,
    i: usize,
    j: usize,
    rf: &[(usize, usize); NREGION],
    out: &mut [f64; NREGION],
) {
    const ALL: [usize; NREGION] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
    match_odds_for(ex, ey, i, j, rf, &ALL, out)
}
