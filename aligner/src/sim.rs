//! Generation of sequence pairs with a known alignment and a known frame.
//!
//! The simulator is the exact ancestral-context process: an ancestral base at a
//! matched column is drawn from `pi[f]` given the three preceding *ancestral*
//! bases, and the two observed bases are then drawn independently through
//! `exp(Q t_f / 2)`. An inserted base is drawn from `pi[f]` given the three
//! preceding bases of the lineage that carries it.
//!
//! The dynamic programming does not sum over ancestral contexts; it pools the
//! two observed contexts instead (see `emit`). Simulating from the exact
//! process rather than from the approximation is deliberate, so that accuracy
//! and parameter recovery are measured against the process the approximation is
//! standing in for.

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use crate::alphabet::{context_at, NCTX};
use crate::params::{normalise, Params, Pi, IG, NFRAME, NUL};
use crate::states::*;

pub struct SimPair {
    pub x: Vec<u8>,
    pub y: Vec<u8>,
    /// Codon position 0, 1 or 2, or 3 for non-coding, per base.
    pub frame_x: Vec<u8>,
    pub frame_y: Vec<u8>,
    /// Zero-based aligned pairs, in order.
    pub pairs: Vec<(u32, u32)>,
}

fn pick(r: &mut ChaCha8Rng, w: &[f64]) -> usize {
    let total: f64 = w.iter().sum();
    let mut u = r.gen::<f64>() * total;
    for (k, &v) in w.iter().enumerate() {
        u -= v;
        if u <= 0.0 {
            return k;
        }
    }
    w.len() - 1
}

/// Draw a pair, stopping once `x` reaches `target` bases.
pub fn simulate(p: &Params, target: usize, seed: u64) -> SimPair {
    let mut r = ChaCha8Rng::seed_from_u64(seed);
    let tr = p.transitions();
    let half = p.half_matrices();

    let mut x: Vec<u8> = Vec::with_capacity(target + 64);
    let mut y: Vec<u8> = Vec::with_capacity(target + 64);
    let mut anc: Vec<u8> = Vec::with_capacity(target + 64);
    let mut fr_x: Vec<u8> = Vec::with_capacity(target + 64);
    let mut fr_y: Vec<u8> = Vec::with_capacity(target + 64);
    let mut pairs: Vec<(u32, u32)> = Vec::new();

    // Outgoing distribution of each state over successors, as a dense row.
    let mut row = vec![[0.0f64; NSTATE]; NSTATE];
    for e in &tr.edges {
        row[e.from][e.to] = e.prob;
    }

    let mut s = pick(&mut r, &tr.begin);
    loop {
        let reg = region_of(s);
        let a = align_of(s);
        let fx = frame_x(reg).unwrap_or(IG);
        let fy = frame_y(reg).unwrap_or(IG);
        match a {
            M => {
                let ctx = context_at(&anc, anc.len());
                let base = pick(&mut r, &p.pi[fx][ctx]);
                let bx = pick(&mut r, &half[fx][base]);
                let by = pick(&mut r, &half[fy][base]);
                pairs.push((x.len() as u32, y.len() as u32));
                anc.push(base as u8);
                x.push(bx as u8);
                y.push(by as u8);
                fr_x.push(fx as u8);
                fr_y.push(fy as u8);
            }
            X => {
                let ctx = context_at(&x, x.len());
                let b = pick(&mut r, &p.pi[fx][ctx]);
                x.push(b as u8);
                fr_x.push(fx as u8);
            }
            _ => {
                let ctx = context_at(&y, y.len());
                let b = pick(&mut r, &p.pi[fy][ctx]);
                y.push(b as u8);
                fr_y.push(fy as u8);
            }
        }
        if x.len() >= target {
            break;
        }
        // Next state, conditioned on not terminating until `target` is reached.
        let w = &row[s];
        let total: f64 = w.iter().sum();
        if total <= 0.0 {
            break;
        }
        s = pick(&mut r, w);
    }

    SimPair { x, y, frame_x: fr_x, frame_y: fr_y, pairs }
}

/// A composition model with real codon structure: `pi[0..3]` are derived from a
/// random sense-codon usage table, and `pi[IG]` is a mild first-order model
/// whose base composition is matched to the coding model's, so that nothing
/// about the frame is inferable from composition alone.
pub fn codon_params(seed: u64, stop_weight: f64) -> Pi {
    let mut r = ChaCha8Rng::seed_from_u64(seed ^ 0x9E3779B97F4A7C15);
    let stops = [codon_index(3, 0, 0), codon_index(3, 0, 2), codon_index(3, 2, 0)];
    let mut f = [0.0f64; 64];
    for c in 0..64 {
        // A spread-out draw, so that codon usage is far from uniform.
        let g: f64 = -r.gen::<f64>().max(1e-12).ln();
        f[c] = g.powf(2.0);
        if stops.contains(&c) {
            f[c] *= stop_weight;
        }
    }
    let tot: f64 = f.iter().sum();
    for v in f.iter_mut() {
        *v /= tot;
    }

    let mut pi: Pi = vec![[[0.25f64; 4]; NCTX]; NFRAME];

    // First codon position: the marginal over c1.
    let mut m1 = [0.0f64; 4];
    for c1 in 0..4 {
        for c2 in 0..4 {
            for c3 in 0..4 {
                m1[c1] += f[codon_index(c1, c2, c3)];
            }
        }
    }
    normalise(&mut m1);
    for ctx in 0..NCTX {
        pi[0][ctx] = m1;
    }

    // Second codon position: P(c2 | c1), with c1 the last base of the context.
    for ctx in 0..NCTX {
        let c1 = ctx & 3;
        let mut v = [0.0f64; 4];
        for c2 in 0..4 {
            for c3 in 0..4 {
                v[c2] += f[codon_index(c1, c2, c3)];
            }
        }
        normalise(&mut v);
        pi[1][ctx] = v;
    }

    // Third codon position: P(c3 | c1, c2), the last two bases of the context.
    for ctx in 0..NCTX {
        let c1 = (ctx >> 2) & 3;
        let c2 = ctx & 3;
        let mut v = [0.0f64; 4];
        for c3 in 0..4 {
            v[c3] = f[codon_index(c1, c2, c3)];
        }
        normalise(&mut v);
        pi[2][ctx] = v;
    }

    // Intergenic: the coding base composition, perturbed by a weak dependence
    // on the preceding base.
    let mut comp = [0.0f64; 4];
    for c1 in 0..4 {
        for c2 in 0..4 {
            for c3 in 0..4 {
                let w = f[codon_index(c1, c2, c3)];
                comp[c1] += w;
                comp[c2] += w;
                comp[c3] += w;
            }
        }
    }
    normalise(&mut comp);
    for ctx in 0..NCTX {
        let mut v = comp;
        for b in 0..4 {
            v[b] *= 1.0 + 0.3 * (r.gen::<f64>() - 0.5);
        }
        normalise(&mut v);
        pi[IG][ctx] = v;
    }

    // The null table scores but does not generate: a complete alignment path
    // consumes every base of both sequences exactly once, so the null divisor
    // is the same for every path and cancels from every posterior.
    for ctx in 0..NCTX {
        pi[NUL][ctx] = comp;
    }
    pi
}

#[inline]
pub fn codon_index(c1: usize, c2: usize, c3: usize) -> usize {
    16 * c1 + 4 * c2 + c3
}
