//! A dense log-space forward-backward, used to check the scaled implementation.
//!
//! This holds the whole `(lx + 1) * (ly + 1) * NSTATE` matrix and calls `ln`
//! and `exp` in the inner loop, so it is for small cases only. It computes the
//! same quantities as `dp`, by a route that shares no arithmetic with it.

use crate::emit::{match_odds, region_frames, SeqEmit};
use crate::params::{Params, IG};
use crate::states::*;

const NEG_INF: f64 = f64::NEG_INFINITY;

fn lse(a: f64, b: f64) -> f64 {
    if a == NEG_INF {
        return b;
    }
    if b == NEG_INF {
        return a;
    }
    let (hi, lo) = if a > b { (a, b) } else { (b, a) };
    hi + (lo - hi).exp().ln_1p()
}

pub struct RefResult {
    pub ln_odds_forward: f64,
    pub ln_odds_backward: f64,
    /// `match_post[i * ly + j]`, zero-based base indices.
    pub match_post: Vec<f64>,
    pub frame_x: Vec<[f64; 4]>,
    pub frame_y: Vec<[f64; 4]>,
}

pub fn forward_backward(p: &Params, ex: &SeqEmit, ey: &SeqEmit) -> RefResult {
    let lx = ex.len;
    let ly = ey.len;
    let tr = p.transitions();
    let rf = region_frames();
    let mut ins_frame = [IG; NSTATE];
    for s in 0..NSTATE {
        let r = region_of(s);
        ins_frame[s] = match align_of(s) {
            Y => frame_y(r).unwrap_or(IG),
            _ => frame_x(r).unwrap_or(IG),
        };
    }
    let w = ly + 1;
    let idx = |i: usize, j: usize, s: usize| (i * w + j) * NSTATE + s;
    let mut mo = [0.0f64; NREGION];

    // Log emission of state `s` at cell `(i, j)`.
    let lemis = |i: usize, j: usize, s: usize, mo: &[f64; NREGION]| -> f64 {
        match align_of(s) {
            M => {
                if i == 0 || j == 0 {
                    NEG_INF
                } else {
                    mo[region_of(s)].ln()
                }
            }
            X => {
                if i == 0 {
                    NEG_INF
                } else {
                    ex.ins_odds(i - 1, ins_frame[s]).ln()
                }
            }
            _ => {
                if j == 0 {
                    NEG_INF
                } else {
                    ey.ins_odds(j - 1, ins_frame[s]).ln()
                }
            }
        }
    };

    let mut f = vec![NEG_INF; (lx + 1) * w * NSTATE];
    for i in 0..=lx {
        for j in 0..=ly {
            if i == 0 && j == 0 {
                continue;
            }
            if i > 0 && j > 0 {
                match_odds(ex, ey, i - 1, j - 1, &rf, &mut mo);
            }
            for t in 0..NSTATE {
                let a = align_of(t);
                let (pi_, pj) = match a {
                    M => (i.wrapping_sub(1), j.wrapping_sub(1)),
                    X => (i.wrapping_sub(1), j),
                    _ => (i, j.wrapping_sub(1)),
                };
                if pi_ > lx || pj > ly {
                    continue;
                }
                let mut acc = NEG_INF;
                if pi_ == 0 && pj == 0 {
                    acc = lse(acc, tr.begin[t].ln());
                }
                for &k in &tr.by_target[t] {
                    let e = &tr.edges[k];
                    let v = f[idx(pi_, pj, e.from)];
                    if v != NEG_INF {
                        acc = lse(acc, v + e.prob.ln());
                    }
                }
                if acc != NEG_INF {
                    f[idx(i, j, t)] = acc + lemis(i, j, t, &mo);
                }
            }
        }
    }
    let mut zf = NEG_INF;
    for s in 0..NSTATE {
        if tr.end[s] > 0.0 {
            zf = lse(zf, f[idx(lx, ly, s)] + tr.end[s].ln());
        }
    }

    let mut b = vec![NEG_INF; (lx + 1) * w * NSTATE];
    for i in (0..=lx).rev() {
        for j in (0..=ly).rev() {
            if i < lx && j < ly {
                match_odds(ex, ey, i, j, &rf, &mut mo);
            }
            for s in 0..NSTATE {
                let mut acc = if i == lx && j == ly && tr.end[s] > 0.0 {
                    tr.end[s].ln()
                } else {
                    NEG_INF
                };
                for &k in &tr.by_source[s] {
                    let e = &tr.edges[k];
                    let t = e.to;
                    let a = align_of(t);
                    let (ni, nj) = match a {
                        M => (i + 1, j + 1),
                        X => (i + 1, j),
                        _ => (i, j + 1),
                    };
                    if ni > lx || nj > ly {
                        continue;
                    }
                    let v = b[idx(ni, nj, t)];
                    if v == NEG_INF {
                        continue;
                    }
                    let le = lemis(ni, nj, t, &mo);
                    if le == NEG_INF {
                        continue;
                    }
                    acc = lse(acc, e.prob.ln() + le + v);
                }
                b[idx(i, j, s)] = acc;
            }
        }
    }
    let mut zb = NEG_INF;
    {
        match_odds(ex, ey, 0, 0, &rf, &mut mo);
        for t in 0..NSTATE {
            if tr.begin[t] <= 0.0 {
                continue;
            }
            let a = align_of(t);
            let (ni, nj) = match a {
                M => (1, 1),
                X => (1, 0),
                _ => (0, 1),
            };
            if ni > lx || nj > ly {
                continue;
            }
            let le = lemis(ni, nj, t, &mo);
            if le == NEG_INF {
                continue;
            }
            let v = b[idx(ni, nj, t)];
            if v == NEG_INF {
                continue;
            }
            zb = lse(zb, tr.begin[t].ln() + le + v);
        }
    }

    let mut match_post = vec![0.0f64; lx * ly];
    let mut fr_x = vec![[0.0f64; 4]; lx];
    let mut fr_y = vec![[0.0f64; 4]; ly];
    for i in 0..=lx {
        for j in 0..=ly {
            for s in 0..NSTATE {
                let lv = f[idx(i, j, s)] + b[idx(i, j, s)];
                if lv == NEG_INF {
                    continue;
                }
                let pr = (lv - zf).exp();
                let a = align_of(s);
                let r = region_of(s);
                if a == M && i > 0 && j > 0 {
                    match_post[(i - 1) * ly + (j - 1)] += pr;
                }
                if a != Y && i > 0 {
                    fr_x[i - 1][frame_x(r).unwrap_or(3)] += pr;
                }
                if a != X && j > 0 {
                    fr_y[j - 1][frame_y(r).unwrap_or(3)] += pr;
                }
            }
        }
    }

    RefResult { ln_odds_forward: zf, ln_odds_backward: zb, match_post, frame_x: fr_x, frame_y: fr_y }
}
