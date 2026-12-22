//! The hidden state space and its transition structure.
//!
//! A hidden state is a pair `(region, align)`.
//!
//! `region` is either `Coding(p, d)` or `Intergenic`. `p` is the codon position
//! (0, 1 or 2) of the next base of `x` to be consumed, and `d = (p - q) mod 3`
//! where `q` is the codon position of the next base of `y`. A state's `(p, d)`
//! always describes the frame coordinates *at the moment that state emits*.
//!
//! `align` is `M` (consumes one base of each), `X` (consumes `x` only) or `Y`
//! (consumes `y` only). Self-transitions on `X` and `Y` make gaps affine.
//!
//! Frame bookkeeping is a deterministic function of the source state, because
//! what a state consumes determines how the two codon-position pointers move:
//!
//! | source        | next `(p, d)`      |
//! |---------------|--------------------|
//! | `(p, d)`, `M` | `(p+1, d)`         |
//! | `(p, d)`, `X` | `(p+1, d+1)`       |
//! | `(p, d)`, `Y` | `(p,   d-1)`       |
//!
//! All three alignment states reachable from a given source therefore share one
//! region, so the only free transition parameters are over `{M, X, Y}`.
//!
//! The third-order emission context is deliberately *not* part of the state. For
//! the insert states both sequences are fully observed, so the context of `x_i`
//! is a function of `i` alone and merely indexes the parameter table. For the
//! match states the context that matters is the unobserved ancestor's; see
//! `emit::match_vectors` for the factorisation used in its place.

pub const NALIGN: usize = 3;
pub const M: usize = 0;
pub const X: usize = 1;
pub const Y: usize = 2;

/// Nine coding regions `(p, d)` plus one intergenic region.
pub const NREGION: usize = 10;
pub const INTERGENIC: usize = 9;
pub const NSTATE: usize = NREGION * NALIGN;

#[inline]
pub fn coding(p: usize, d: usize) -> usize {
    3 * p + d
}

#[inline]
pub fn region_of(s: usize) -> usize {
    s / NALIGN
}

#[inline]
pub fn align_of(s: usize) -> usize {
    s % NALIGN
}

#[inline]
pub fn state(region: usize, align: usize) -> usize {
    region * NALIGN + align
}

#[inline]
pub fn is_coding(region: usize) -> bool {
    region != INTERGENIC
}

/// Codon position of `x` in a coding region, `None` when intergenic.
#[inline]
pub fn frame_x(region: usize) -> Option<usize> {
    if region == INTERGENIC {
        None
    } else {
        Some(region / 3)
    }
}

/// Codon position of `y` in a coding region, `None` when intergenic.
#[inline]
pub fn frame_y(region: usize) -> Option<usize> {
    if region == INTERGENIC {
        None
    } else {
        let p = region / 3;
        let d = region % 3;
        Some((p + 3 - d) % 3)
    }
}

/// The frame offset `d`, `None` when intergenic.
#[inline]
pub fn delta(region: usize) -> Option<usize> {
    if region == INTERGENIC {
        None
    } else {
        Some(region % 3)
    }
}

/// How many bases of `x` and of `y` an alignment state consumes.
#[inline]
pub fn consumes(align: usize) -> (usize, usize) {
    match align {
        M => (1, 1),
        X => (1, 0),
        _ => (0, 1),
    }
}

/// The region a state hands on to its successors.
pub fn successor_region(region: usize, align: usize) -> usize {
    if region == INTERGENIC {
        return INTERGENIC;
    }
    let p = region / 3;
    let d = region % 3;
    match align {
        M => coding((p + 1) % 3, d),
        X => coding((p + 1) % 3, (d + 1) % 3),
        _ => coding(p, (d + 2) % 3),
    }
}

/// One transition, with the index of the parameter whose expected count it
/// contributes to.
#[derive(Clone, Copy, Debug)]
pub struct Edge {
    pub from: usize,
    pub to: usize,
    pub prob: f64,
}

/// Transitions grouped by target state, which is the order the forward
/// recursion wants, and by source state, which is the order the backward
/// recursion wants.
#[derive(Clone, Debug)]
pub struct Transitions {
    pub edges: Vec<Edge>,
    pub by_target: Vec<Vec<usize>>,
    pub by_source: Vec<Vec<usize>>,
    pub begin: [f64; NSTATE],
    pub end: [f64; NSTATE],
}

impl Transitions {
    pub fn new(edges: Vec<Edge>, begin: [f64; NSTATE], end: [f64; NSTATE]) -> Self {
        let mut by_target = vec![Vec::new(); NSTATE];
        let mut by_source = vec![Vec::new(); NSTATE];
        for (k, e) in edges.iter().enumerate() {
            by_target[e.to].push(k);
            by_source[e.from].push(k);
        }
        Transitions { edges, by_target, by_source, begin, end }
    }
}
