//! Forward, backward and posteriors over the pair HMM.
//!
//! # Numerics
//!
//! Emissions are odds ratios against the third-order null, so a cell's value is
//! a likelihood ratio and sits near one for homologous sequence. On top of that
//! each row is divided by its own maximum and the logarithm of the divisor is
//! accumulated, which bounds every stored value by one and makes underflow
//! impossible for any row that is reachable at all. There are no transcendental
//! functions in the inner loop. `reference::forward_log` is an independent
//! log-space implementation of the same recursion, and `tests` requires the two
//! to agree.
//!
//! # Memory
//!
//! The backward recursion needs the forward value of the row it is on. Keeping
//! the whole forward matrix costs `NSTATE` values per cell, which is 240 bytes
//! and far too much at genome scale, so forward rows are checkpointed every `k`
//! rows and the rows between checkpoints are recomputed during the backward
//! sweep. That costs one extra forward pass and reduces the residency to
//! `(lx / k + k)` rows. Checkpoints and the recomputation buffer are held as
//! `f32`, which is ample for quantities that are already scaled to `[0, 1]` and
//! are only used to form posteriors.
//!
//! The state-resolved posterior is never materialised. `P(i ~ j)` is summed over
//! the match states as each cell is visited and is kept only where it exceeds
//! `post_threshold`.
//!
//! # Restricting the cells visited
//!
//! Every sweep iterates `for j in env.lo(i) ..= env.hi(i)`, and cells outside
//! that range read as zero, which is exactly the restriction of the model to a
//! subset of cells. Replacing the full rectangle with a narrower `Envelope` is
//! therefore all that banding requires of this module.

use crate::alphabet::{AMBIG, NCTX};
use crate::emit::{match_odds, match_odds_for, region_frames, SeqEmit};
use crate::params::{Params, IG, NFRAME};
use crate::states::*;

type Store = f32;

/// The set of cells the recursions visit: a contiguous range of `j` per row.
#[derive(Clone, Debug)]
pub struct Envelope {
    pub lx: usize,
    pub ly: usize,
    pub lo: Vec<u32>,
    pub hi: Vec<u32>,
}

impl Envelope {
    pub fn full(lx: usize, ly: usize) -> Envelope {
        Envelope { lx, ly, lo: vec![0; lx + 1], hi: vec![ly as u32; lx + 1] }
    }

    /// A fixed-width band about the main diagonal, scaled for unequal lengths.
    pub fn band(lx: usize, ly: usize, width: usize) -> Envelope {
        let mut lo = vec![0u32; lx + 1];
        let mut hi = vec![0u32; lx + 1];
        for i in 0..=lx {
            let centre = if lx == 0 { 0.0 } else { i as f64 * ly as f64 / lx as f64 };
            let l = (centre - width as f64).max(0.0) as usize;
            let h = ((centre + width as f64) as usize).min(ly);
            lo[i] = l as u32;
            hi[i] = h as u32;
        }
        // The corners must stay reachable or the alignment cannot start or end.
        lo[0] = 0;
        hi[lx] = ly as u32;
        Envelope { lx, ly, lo, hi }
    }

    #[inline]
    pub fn width(&self, i: usize) -> usize {
        (self.hi[i] - self.lo[i]) as usize + 1
    }

    pub fn max_width(&self) -> usize {
        (0..=self.lx).map(|i| self.width(i)).max().unwrap_or(0)
    }

    pub fn cells(&self) -> u64 {
        (0..=self.lx).map(|i| self.width(i) as u64).sum()
    }

    #[inline]
    pub fn contains(&self, i: usize, j: usize) -> bool {
        i <= self.lx && j >= self.lo[i] as usize && j <= self.hi[i] as usize
    }
}

/// Transitions flattened by target, which is the order the forward recursion
/// reads them in.
struct Flat {
    /// `(from, prob)` for each target, in `off[t] .. off[t + 1]`.
    ent: Vec<(u32, f64)>,
    off: [usize; NSTATE + 1],
    /// `(to, prob)` for each source, for the backward recursion.
    src_ent: Vec<(u32, f64)>,
    src_off: [usize; NSTATE + 1],
    begin: [f64; NSTATE],
    end: [f64; NSTATE],
}

impl Flat {
    fn new(tr: &Transitions) -> Flat {
        let mut ent = Vec::new();
        let mut off = [0usize; NSTATE + 1];
        for t in 0..NSTATE {
            off[t] = ent.len();
            for &k in &tr.by_target[t] {
                ent.push((tr.edges[k].from as u32, tr.edges[k].prob));
            }
        }
        off[NSTATE] = ent.len();
        let mut src_ent = Vec::new();
        let mut src_off = [0usize; NSTATE + 1];
        for s in 0..NSTATE {
            src_off[s] = src_ent.len();
            for &k in &tr.by_source[s] {
                src_ent.push((tr.edges[k].to as u32, tr.edges[k].prob));
            }
        }
        src_off[NSTATE] = src_ent.len();
        Flat {
            ent,
            off,
            src_ent,
            src_off,
            begin: tr.begin,
            end: tr.end,
        }
    }
}

/// Everything the recursions need that does not change between sweeps.
pub struct Dp<'a> {
    flat: Flat,
    pub env: Envelope,
    ex: &'a SeqEmit,
    ey: &'a SeqEmit,
    p: &'a Params,
    half: [[[f64; 4]; 4]; NFRAME],
    rf: [(usize, usize); NREGION],
    /// Composition index each state's consumed base uses, for insert emissions.
    ins_frame: [usize; NSTATE],
    /// States that carry probability under the current parameters, grouped by
    /// alignment state. With `psi = 0` six of the thirty are dead, and only
    /// four of the ten regions have a live match state, which is what the
    /// per-cell match emission cost scales with.
    live: [Vec<usize>; 3],
    /// Regions whose match emission has to be evaluated.
    mregions: Vec<usize>,
}

/// Expected sufficient statistics from one or more forward-backward sweeps.
#[derive(Clone)]
pub struct Counts {
    /// Expected transition usage.
    pub trans: Vec<Vec<f64>>,
    /// Expected `(frame, context, base)` emission counts for the composition
    /// tables. Ancestral counts at a match column are credited half to each of
    /// the two observed contexts.
    pub emit: Vec<[[f64; 4]; NCTX]>,
    /// Expected ancestor-to-descendant counts over one lineage's half branch.
    pub sub: [[[f64; 4]; 4]; NFRAME],
    /// Sum of `ln_odds` over the pairs accumulated.
    pub ln_odds: f64,
    pub pairs: usize,
}

impl Default for Counts {
    fn default() -> Self {
        Counts {
            trans: vec![vec![0.0; NSTATE]; NSTATE],
            emit: vec![[[0.0; 4]; NCTX]; NFRAME],
            sub: [[[0.0; 4]; 4]; NFRAME],
            ln_odds: 0.0,
            pairs: 0,
        }
    }
}

/// Posteriors produced by one forward-backward.
pub struct Posteriors {
    /// Natural logarithm of the odds of the pair against the null model.
    pub ln_odds: f64,
    /// `match_post[i]` holds `(j, P(x_{i+1} ~ y_{j+1}))` above the threshold,
    /// with `i` and `j` zero-based base indices.
    pub match_post: Vec<Vec<(u32, f32)>>,
    /// `frame_x[i][f]`: posterior that base `i` of `x` is at codon position `f`
    /// for `f < 3`, or is non-coding for `f == 3`.
    pub frame_x: Vec<[f32; 4]>,
    pub frame_y: Vec<[f32; 4]>,
    /// Peak resident bytes of forward checkpoints and buffers.
    pub store_bytes: usize,
}

impl<'a> Dp<'a> {
    pub fn new(p: &'a Params, ex: &'a SeqEmit, ey: &'a SeqEmit, env: Envelope) -> Dp<'a> {
        let rf = region_frames();
        let mut ins_frame = [IG; NSTATE];
        for s in 0..NSTATE {
            let r = region_of(s);
            ins_frame[s] = match align_of(s) {
                Y => frame_y(r).unwrap_or(IG),
                _ => frame_x(r).unwrap_or(IG),
            };
        }
        let tr = p.transitions();
        let mut reach = [false; NSTATE];
        for s in 0..NSTATE {
            if tr.begin[s] > 0.0 {
                reach[s] = true;
            }
        }
        for _ in 0..NSTATE {
            for e in &tr.edges {
                if reach[e.from] && e.prob > 0.0 {
                    reach[e.to] = true;
                }
            }
        }
        let mut live: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut mreg: Vec<usize> = Vec::new();
        for s in 0..NSTATE {
            if !reach[s] {
                continue;
            }
            live[align_of(s)].push(s);
            if align_of(s) == M && !mreg.contains(&region_of(s)) {
                mreg.push(region_of(s));
            }
        }
        Dp {
            flat: Flat::new(&tr),
            env,
            ex,
            ey,
            p,
            half: p.half_matrices(),
            rf,
            ins_frame,
            live,
            mregions: mreg,
        }
    }

    /// Posterior over the ancestral base at a match column, and the composition
    /// indices and observed bases that go with it.
    #[inline]
    fn ancestral(&self, i: usize, j: usize, r: usize) -> ([f64; 4], usize, usize) {
        let (fx, fy) = self.rf[r];
        let cx = self.ex.ctx[i] as usize;
        let cy = self.ey.ctx[j] as usize;
        let bx = self.ex.base[i];
        let by = self.ey.base[j];
        let mut q = [0.0f64; 4];
        for a in 0..4 {
            let pr = (self.p.pi[fx][cx][a] * self.p.pi[fy][cy][a]).sqrt();
            let mx = if bx == AMBIG { 1.0 } else { self.half[fx][a][bx as usize] };
            let my = if by == AMBIG { 1.0 } else { self.half[fy][a][by as usize] };
            q[a] = pr * mx * my;
        }
        let tot: f64 = q.iter().sum();
        if tot > 0.0 {
            for v in q.iter_mut() {
                *v /= tot;
            }
        }
        (q, fx, fy)
    }

    /// One forward row, computed in the units of row `i - 1` and left unscaled.
    /// Returns the row maximum.
    ///
    /// `begin_scale` converts the start distribution into those same units: a
    /// cell whose predecessor is `(0, 0)` picks up start mass, which is an
    /// absolute probability and so has to be divided by the scale already
    /// accumulated over rows `0 .. i - 1`. Only rows 0 and 1 have such cells.
    fn forward_row(&self, i: usize, prev: &[f64], cur: &mut [f64], begin_scale: f64) -> f64 {
        let env = &self.env;
        let (lo, hi) = (env.lo[i] as usize, env.hi[i] as usize);
        let plo = if i > 0 { env.lo[i - 1] as usize } else { 0 };
        let phi = if i > 0 { env.hi[i - 1] as usize } else { 0 };
        for v in cur[..(hi - lo + 1) * NSTATE].iter_mut() {
            *v = 0.0;
        }
        let mut mo = [0.0f64; NREGION];
        let mut rowmax = 0.0f64;
        let xins: &[f64] = if i > 0 {
            &self.ex.ins[(i - 1) * NFRAME..i * NFRAME]
        } else {
            &self.ex.ins[0..0]
        };
        let ent = &self.flat.ent;
        let off = &self.flat.off;
        for j in lo..=hi {
            if i == 0 && j == 0 {
                continue;
            }
            let base = (j - lo) * NSTATE;
            let (head, tail) = cur.split_at_mut(base);
            let out = &mut tail[..NSTATE];

            if i > 0 && j > 0 {
                match_odds_for(self.ex, self.ey, i - 1, j - 1, &self.rf, &self.mregions, &mut mo);
                let pj = j - 1;
                let src: Option<&[f64]> = if pj >= plo && pj <= phi {
                    Some(&prev[(pj - plo) * NSTATE..][..NSTATE])
                } else {
                    None
                };
                let at_begin = i == 1 && pj == 0;
                for &t in &self.live[M] {
                    let mut acc = if at_begin { self.flat.begin[t] * begin_scale } else { 0.0 };
                    if let Some(pr) = src {
                        for &(f, w) in &ent[off[t]..off[t + 1]] {
                            acc += pr[f as usize] * w;
                        }
                    }
                    if acc != 0.0 {
                        let v = acc * mo[region_of(t)];
                        out[t] = v;
                        if v > rowmax {
                            rowmax = v;
                        }
                    }
                }
            }

            if i > 0 {
                let src: Option<&[f64]> = if j >= plo && j <= phi {
                    Some(&prev[(j - plo) * NSTATE..][..NSTATE])
                } else {
                    None
                };
                let at_begin = i == 1 && j == 0;
                for &t in &self.live[X] {
                    let mut acc = if at_begin { self.flat.begin[t] * begin_scale } else { 0.0 };
                    if let Some(pr) = src {
                        for &(f, w) in &ent[off[t]..off[t + 1]] {
                            acc += pr[f as usize] * w;
                        }
                    }
                    if acc != 0.0 {
                        let v = acc * xins[self.ins_frame[t]];
                        out[t] = v;
                        if v > rowmax {
                            rowmax = v;
                        }
                    }
                }
            }

            if j > 0 {
                let yins = &self.ey.ins[(j - 1) * NFRAME..j * NFRAME];
                let src: Option<&[f64]> = if j - 1 >= lo {
                    Some(&head[(j - 1 - lo) * NSTATE..][..NSTATE])
                } else {
                    None
                };
                let at_begin = i == 0 && j == 1;
                for &t in &self.live[Y] {
                    let mut acc = if at_begin { self.flat.begin[t] * begin_scale } else { 0.0 };
                    if let Some(pr) = src {
                        for &(f, w) in &ent[off[t]..off[t + 1]] {
                            acc += pr[f as usize] * w;
                        }
                    }
                    if acc != 0.0 {
                        let v = acc * yins[self.ins_frame[t]];
                        out[t] = v;
                        if v > rowmax {
                            rowmax = v;
                        }
                    }
                }
            }
        }
        rowmax
    }

    /// One backward row, computed in the units of row `i + 1` and left unscaled.
    fn backward_row(&self, i: usize, next: &[f64], cur: &mut [f64]) -> f64 {
        let env = &self.env;
        let (lo, hi) = (env.lo[i] as usize, env.hi[i] as usize);
        let (nlo, nhi) = if i < env.lx {
            (env.lo[i + 1] as usize, env.hi[i + 1] as usize)
        } else {
            (1, 0)
        };
        for v in cur[..(hi - lo + 1) * NSTATE].iter_mut() {
            *v = 0.0;
        }
        let mut mo = [0.0f64; NREGION];
        let mut rowmax = 0.0f64;
        let xins: &[f64] = if i < env.lx {
            &self.ex.ins[i * NFRAME..(i + 1) * NFRAME]
        } else {
            &self.ex.ins[0..0]
        };
        let ent = &self.flat.src_ent;
        let off = &self.flat.src_off;
        for j in (lo..=hi).rev() {
            let base = (j - lo) * NSTATE;
            let (head, tail) = cur.split_at_mut(base + NSTATE);
            let out = &mut head[base..base + NSTATE];

            // Rows the three kinds of successor read from.
            let diag: Option<&[f64]> = if i < env.lx && j < env.ly && j + 1 >= nlo && j + 1 <= nhi {
                Some(&next[(j + 1 - nlo) * NSTATE..][..NSTATE])
            } else {
                None
            };
            let down: Option<&[f64]> = if i < env.lx && j >= nlo && j <= nhi {
                Some(&next[(j - nlo) * NSTATE..][..NSTATE])
            } else {
                None
            };
            let right: Option<&[f64]> = if j < hi { Some(&tail[..NSTATE]) } else { None };

            if diag.is_some() {
                match_odds_for(self.ex, self.ey, i, j, &self.rf, &self.mregions, &mut mo);
            }
            let yins: &[f64] = if j < env.ly {
                &self.ey.ins[j * NFRAME..(j + 1) * NFRAME]
            } else {
                &self.ey.ins[0..0]
            };

            let at_end = i == env.lx && j == env.ly;
            for g in 0..3 {
                for &s in &self.live[g] {
                    let mut acc = if at_end { self.flat.end[s] } else { 0.0 };
                    for &(t, w) in &ent[off[s]..off[s + 1]] {
                        let t = t as usize;
                        let (row, e) = match align_of(t) {
                            M => (diag, mo[region_of(t)]),
                            X => (down, xins.get(self.ins_frame[t]).copied().unwrap_or(0.0)),
                            _ => (right, yins.get(self.ins_frame[t]).copied().unwrap_or(0.0)),
                        };
                        if let Some(r) = row {
                            acc += w * e * r[t];
                        }
                    }
                    out[s] = acc;
                    if acc > rowmax {
                        rowmax = acc;
                    }
                }
            }
        }
        rowmax
    }

    /// Forward pass. Returns `(ln_odds, ln_scale_per_row, checkpoints)`.
    fn forward(&self, stride: usize) -> (f64, Vec<f64>, Vec<Vec<Store>>) {
        let w = self.env.max_width();
        let mut prev = vec![0.0f64; w * NSTATE];
        let mut cur = vec![0.0f64; w * NSTATE];
        let mut ln_scale = vec![0.0f64; self.env.lx + 1];
        let mut ckpt: Vec<Vec<Store>> = Vec::new();
        let mut cum = 0.0f64;
        for i in 0..=self.env.lx {
            let bs = if i <= 1 { (-cum).exp() } else { 0.0 };
            let max = self.forward_row(i, &prev, &mut cur, bs);
            let c = if max > 0.0 { max } else { 1.0 };
            let inv = 1.0 / c;
            let n = self.env.width(i) * NSTATE;
            for v in cur[..n].iter_mut() {
                *v *= inv;
            }
            ln_scale[i] = c.ln();
            cum += ln_scale[i];
            if i % stride == 0 {
                ckpt.push(cur[..n].iter().map(|&v| v as Store).collect());
            }
            std::mem::swap(&mut prev, &mut cur);
        }
        // `prev` now holds the final row.
        let lo = self.env.lo[self.env.lx] as usize;
        let j = self.env.ly - lo;
        let mut z = 0.0f64;
        for s in 0..NSTATE {
            z += prev[j * NSTATE + s] * self.flat.end[s];
        }
        (cum + z.ln(), ln_scale, ckpt)
    }

    /// Forward-backward, accumulating match and frame posteriors.
    pub fn posteriors(&self, stride_hint: usize, threshold: f32) -> Posteriors {
        self.sweep(stride_hint, threshold, None)
    }

    /// Forward-backward, optionally also accumulating expected counts.
    pub fn sweep(
        &self,
        stride_hint: usize,
        threshold: f32,
        mut counts: Option<&mut Counts>,
    ) -> Posteriors {
        let lx = self.env.lx;
        let ly = self.env.ly;
        let w = self.env.max_width();
        let stride = stride_hint.max(1).min(lx.max(1));
        let (ln_odds, ln_scale, ckpt) = self.forward(stride);

        // Cumulative forward scale by row.
        let mut cum_f = vec![0.0f64; lx + 1];
        let mut acc = 0.0f64;
        for i in 0..=lx {
            acc += ln_scale[i];
            cum_f[i] = acc;
        }

        let mut buf: Vec<Vec<Store>> = vec![Vec::new(); stride];
        let mut fwd_prev = vec![0.0f64; w * NSTATE];
        let mut fwd_cur = vec![0.0f64; w * NSTATE];
        let mut bwd_next = vec![0.0f64; w * NSTATE];
        let mut bwd_cur = vec![0.0f64; w * NSTATE];
        let mut frow = vec![0.0f64; w * NSTATE];

        let mut match_post: Vec<Vec<(u32, f32)>> = vec![Vec::new(); lx];
        let mut frame_x = vec![[0.0f64; 4]; lx];
        let mut frame_y = vec![[0.0f64; 4]; ly];

        let mut cum_b = 0.0f64;
        let nblocks = lx / stride + 1;
        let store_bytes =
            (ckpt.iter().map(|c| c.len()).sum::<usize>() + stride * w * NSTATE)
                * std::mem::size_of::<Store>();

        for b in (0..nblocks).rev() {
            let bs = b * stride;
            let be = ((b + 1) * stride - 1).min(lx);
            if bs > lx {
                continue;
            }
            // Recompute the forward rows of this block from its checkpoint.
            let n0 = self.env.width(bs) * NSTATE;
            buf[0] = ckpt[b].clone();
            debug_assert_eq!(buf[0].len(), n0);
            for (k, v) in ckpt[b].iter().enumerate() {
                fwd_prev[k] = *v as f64;
            }
            for i in (bs + 1)..=be {
                let gs = if i <= 1 { (-cum_f[i - 1]).exp() } else { 0.0 };
                let max_unused = self.forward_row(i, &fwd_prev, &mut fwd_cur, gs);
                let _ = max_unused;
                let inv = (-ln_scale[i]).exp();
                let n = self.env.width(i) * NSTATE;
                for v in fwd_cur[..n].iter_mut() {
                    *v *= inv;
                }
                buf[i - bs] = fwd_cur[..n].iter().map(|&v| v as Store).collect();
                std::mem::swap(&mut fwd_prev, &mut fwd_cur);
            }

            for i in (bs..=be).rev() {
                let max = self.backward_row(i, &bwd_next, &mut bwd_cur);
                let c = if max > 0.0 { max } else { 1.0 };
                let inv = 1.0 / c;
                let n = self.env.width(i) * NSTATE;
                for v in bwd_cur[..n].iter_mut() {
                    *v *= inv;
                }
                let cum_b_next = cum_b;
                cum_b += c.ln();

                // Combine with the forward row.
                for (k, v) in buf[i - bs].iter().enumerate() {
                    frow[k] = *v as f64;
                }
                let corr = (cum_f[i] + cum_b - ln_odds).exp();
                let corr_same = corr;
                let corr_next = (cum_f[i] + cum_b_next - ln_odds).exp();
                let lo = self.env.lo[i] as usize;
                let (nlo, nhi) = if i < lx {
                    (self.env.lo[i + 1] as usize, self.env.hi[i + 1] as usize)
                } else {
                    (1, 0)
                };
                let mut mo_next = [0.0f64; NREGION];
                for j in lo..=self.env.hi[i] as usize {
                    let o = (j - lo) * NSTATE;
                    let mut mp = 0.0f64;
                    if counts.is_some() && i < lx && j < ly {
                        match_odds(self.ex, self.ey, i, j, &self.rf, &mut mo_next);
                    }
                    for s in 0..NSTATE {
                        let fv = frow[o + s];
                        let pv = fv * bwd_cur[o + s];
                        let a = align_of(s);
                        let r = region_of(s);
                        if pv != 0.0 {
                            let p = pv * corr;
                            if a == M {
                                mp += p;
                            }
                            if a != Y && i > 0 {
                                frame_x[i - 1][frame_x_idx(r)] += p;
                            }
                            if a != X && j > 0 {
                                frame_y[j - 1][frame_y_idx(r)] += p;
                            }
                            if let Some(ct) = counts.as_deref_mut() {
                                match a {
                                    M => {
                                        if i > 0 && j > 0 {
                                            let (q, fx, fy) = self.ancestral(i - 1, j - 1, r);
                                            let cx = self.ex.ctx[i - 1] as usize;
                                            let cy = self.ey.ctx[j - 1] as usize;
                                            let bx = self.ex.base[i - 1];
                                            let by = self.ey.base[j - 1];
                                            for anc in 0..4 {
                                                let w = p * q[anc];
                                                if w == 0.0 {
                                                    continue;
                                                }
                                                ct.emit[fx][cx][anc] += 0.5 * w;
                                                ct.emit[fy][cy][anc] += 0.5 * w;
                                                if bx != AMBIG {
                                                    ct.sub[fx][anc][bx as usize] += w;
                                                }
                                                if by != AMBIG {
                                                    ct.sub[fy][anc][by as usize] += w;
                                                }
                                            }
                                        }
                                    }
                                    X => {
                                        if i > 0 {
                                            let b = self.ex.base[i - 1];
                                            if b != AMBIG {
                                                ct.emit[self.ins_frame[s]]
                                                    [self.ex.ctx[i - 1] as usize]
                                                    [b as usize] += p;
                                            }
                                        }
                                    }
                                    _ => {
                                        if j > 0 {
                                            let b = self.ey.base[j - 1];
                                            if b != AMBIG {
                                                ct.emit[self.ins_frame[s]]
                                                    [self.ey.ctx[j - 1] as usize]
                                                    [b as usize] += p;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        // Transition counts leaving this cell.
                        if fv != 0.0 {
                            if let Some(ct) = counts.as_deref_mut() {
                                for &(t, pr) in &self.flat.src_ent
                                    [self.flat.src_off[s]..self.flat.src_off[s + 1]]
                                {
                                    let t = t as usize;
                                    let ta = align_of(t);
                                    let (ni, nj) = match ta {
                                        M => (i + 1, j + 1),
                                        X => (i + 1, j),
                                        _ => (i, j + 1),
                                    };
                                    if ni > lx || nj > ly {
                                        continue;
                                    }
                                    let (row, rlo, rhi, cf): (&[f64], usize, usize, f64) =
                                        if ta == Y {
                                            (&bwd_cur[..], lo, self.env.hi[i] as usize, corr_same)
                                        } else {
                                            (&bwd_next[..], nlo, nhi, corr_next)
                                        };
                                    if nj < rlo || nj > rhi {
                                        continue;
                                    }
                                    let e = match ta {
                                        M => mo_next[region_of(t)],
                                        X => self.ex.ins_odds(i, self.ins_frame[t]),
                                        _ => self.ey.ins_odds(j, self.ins_frame[t]),
                                    };
                                    let bv = row[(nj - rlo) * NSTATE + t];
                                    if bv == 0.0 || e == 0.0 {
                                        continue;
                                    }
                                    ct.trans[s][t] += fv * pr * e * bv * cf;
                                }
                            }
                        }
                    }
                    if i > 0 && j > 0 && mp as f32 > threshold {
                        match_post[i - 1].push((j as u32 - 1, mp as f32));
                    }
                }
                std::mem::swap(&mut bwd_next, &mut bwd_cur);
            }
        }

        if let Some(ct) = counts.as_deref_mut() {
            ct.ln_odds += ln_odds;
            ct.pairs += 1;
        }

        Posteriors {
            ln_odds,
            match_post,
            frame_x: frame_x.iter().map(|r| to_f32(r)).collect(),
            frame_y: frame_y.iter().map(|r| to_f32(r)).collect(),
            store_bytes,
        }
    }

    /// Forward total only, in natural logarithms of the odds against the null.
    pub fn ln_odds(&self, stride: usize) -> f64 {
        self.forward(stride.max(1)).0
    }
}

fn to_f32(r: &[f64; 4]) -> [f32; 4] {
    [r[0] as f32, r[1] as f32, r[2] as f32, r[3] as f32]
}

#[inline]
fn frame_x_idx(r: usize) -> usize {
    frame_x(r).unwrap_or(3)
}

#[inline]
fn frame_y_idx(r: usize) -> usize {
    frame_y(r).unwrap_or(3)
}

/// Choose the checkpoint stride.
///
/// Residency is `lx / k + k` rows, so memory is least at `k = sqrt(lx)`. The
/// recomputation costs one extra forward pass at every `k` above one, and `k`
/// of one checkpoints every row and so recomputes nothing. Time therefore
/// wants the smallest `k` the budget allows and memory wants `sqrt(lx)`; this
/// takes `k = 1` when every row fits in the budget and `sqrt(lx)` otherwise.
pub fn choose_stride(lx: usize, width: usize, budget_mb: usize) -> usize {
    let row = width * NSTATE * std::mem::size_of::<Store>();
    if row == 0 || lx == 0 {
        return 1;
    }
    let rows = budget_mb.saturating_mul(1024 * 1024) / row;
    if lx + 2 <= rows {
        return 1;
    }
    (lx as f64).sqrt().ceil().max(1.0) as usize
}
