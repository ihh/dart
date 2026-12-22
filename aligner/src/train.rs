//! Baum-Welch for the pair HMM.
//!
//! The E step is `Dp::sweep`, which accumulates expected transition usage,
//! expected composition counts and expected ancestor-to-descendant counts. The
//! M step is in closed form for the composition tables and numerical for the
//! eight transition parameters and the five substitution parameters, which is
//! cheap because each objective is a weighted sum of logarithms over a
//! thirty-state transition matrix or a four-by-four matrix.
//!
//! Crediting a match column's ancestral count half to each of the two observed
//! contexts is the generalised-EM step for the pooled-context factorisation of
//! `emit`: it is the exact gradient of the pooled log composition term with
//! respect to each table, up to the normaliser that the pooling introduces.

use crate::alphabet::NCTX;
use crate::dp::{choose_stride, Counts, Dp, Envelope};
use crate::emit::SeqEmit;
use crate::params::{normalise, Params, Pi, IG, NFRAME, NUL};
use crate::states::NSTATE;
use crate::subst::Hky;

/// Maximise a unimodal function on `[lo, hi]`.
pub fn golden<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64, iters: usize) -> f64 {
    let phi = 0.5 * (5.0f64.sqrt() - 1.0);
    let (mut a, mut b) = (lo, hi);
    let mut c = b - phi * (b - a);
    let mut d = a + phi * (b - a);
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..iters {
        if fc > fd {
            b = d;
            d = c;
            fd = fc;
            c = b - phi * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + phi * (b - a);
            fd = f(d);
        }
    }
    0.5 * (a + b)
}

/// What the M step is allowed to move.
#[derive(Clone, Copy, Debug)]
pub struct Fit {
    pub transitions: bool,
    pub substitution: bool,
    pub composition: bool,
    /// Fit `psi`, the weight of a frameshifting indel. Leave this off to hold
    /// coding indels to multiples of three.
    pub frameshift: bool,
    /// Dirichlet pseudocount on each composition table row.
    pub prior: f64,
}

impl Default for Fit {
    fn default() -> Self {
        Fit {
            transitions: true,
            substitution: true,
            composition: true,
            frameshift: false,
            prior: 0.5,
        }
    }
}

fn dense_transitions(p: &Params) -> Vec<Vec<f64>> {
    let tr = p.transitions();
    let mut t = vec![vec![0.0; NSTATE]; NSTATE];
    for e in &tr.edges {
        t[e.from][e.to] = e.prob;
    }
    t
}

fn transition_ll(p: &Params, c: &[Vec<f64>]) -> f64 {
    let t = dense_transitions(p);
    let mut ll = 0.0;
    for s in 0..NSTATE {
        for d in 0..NSTATE {
            if c[s][d] > 0.0 {
                if t[s][d] > 0.0 {
                    ll += c[s][d] * t[s][d].ln();
                } else {
                    ll += c[s][d] * -1e9;
                }
            }
        }
    }
    ll
}

fn subst_ll(p: &Params, c: &[[[f64; 4]; 4]; NFRAME]) -> f64 {
    let half = p.half_matrices();
    let mut ll = 0.0;
    for f in 0..NFRAME {
        if f == NUL {
            continue;
        }
        for a in 0..4 {
            for b in 0..4 {
                if c[f][a][b] > 0.0 {
                    ll += c[f][a][b] * half[f][a][b].max(1e-300).ln();
                }
            }
        }
    }
    ll
}

/// Third-order composition of a set of sequences, in closed form. This is the
/// maximum likelihood null model, which is what `pi[NUL]` holds.
pub fn fit_null(seqs: &[&[u8]], prior: f64) -> [[f64; 4]; NCTX] {
    let mut t = [[prior; 4]; NCTX];
    for s in seqs {
        for k in 0..s.len() {
            let b = s[k];
            if b == crate::alphabet::AMBIG {
                continue;
            }
            t[crate::alphabet::context_at(s, k)][b as usize] += 1.0;
        }
    }
    for ctx in 0..NCTX {
        normalise(&mut t[ctx]);
    }
    t
}

/// One M step.
pub fn maximise(p: &mut Params, c: &Counts, fit: &Fit) {
    if fit.transitions {
        let bounds: Vec<(&str, f64, f64)> = vec![
            ("gamma_c", 1e-6, 0.2),
            ("gamma_i", 1e-6, 0.3),
            ("eps_c", 0.01, 0.985),
            ("eps_i", 0.01, 0.985),
            ("tau_start", 1e-7, 0.1),
            ("tau_stop", 1e-7, 0.1),
            ("psi", 1e-6, 1.0),
        ];
        for _ in 0..3 {
            for (name, lo, hi) in &bounds {
                if *name == "psi" && !fit.frameshift {
                    continue;
                }
                let cur = get(p, name);
                let best = golden(
                    |v| {
                        let mut q = p.clone();
                        set(&mut q, name, v);
                        transition_ll(&q, &c.trans)
                    },
                    *lo,
                    *hi,
                    40,
                );
                let mut q = p.clone();
                set(&mut q, name, best);
                if transition_ll(&q, &c.trans) >= transition_ll(p, &c.trans) {
                    set(p, name, best);
                } else {
                    set(p, name, cur);
                }
            }
        }
    }

    if fit.substitution {
        for _ in 0..3 {
            for f in 0..NFRAME {
                if f == NUL {
                    continue;
                }
                let best = golden(
                    |v| {
                        let mut q = p.clone();
                        q.t[f] = v;
                        subst_ll(&q, &c.sub)
                    },
                    0.001,
                    4.0,
                    40,
                );
                p.t[f] = best;
            }
            let best = golden(
                |v| {
                    let mut q = p.clone();
                    q.hky.kappa = v;
                    subst_ll(&q, &c.sub)
                },
                0.2,
                25.0,
                40,
            );
            p.hky.kappa = best;
        }
    }

    if fit.composition {
        for f in 0..NFRAME {
            if f == NUL {
                continue;
            }
            for ctx in 0..NCTX {
                let mut v = c.emit[f][ctx];
                for b in 0..4 {
                    v[b] += fit.prior;
                }
                normalise(&mut v);
                p.pi[f][ctx] = v;
            }
        }
    }
}

fn get(p: &Params, name: &str) -> f64 {
    match name {
        "gamma_c" => p.gamma_c,
        "gamma_i" => p.gamma_i,
        "eps_c" => p.eps_c,
        "eps_i" => p.eps_i,
        "tau_start" => p.tau_start,
        "tau_stop" => p.tau_stop,
        "psi" => p.psi,
        _ => unreachable!(),
    }
}

fn set(p: &mut Params, name: &str, v: f64) {
    match name {
        "gamma_c" => p.gamma_c = v,
        "gamma_i" => p.gamma_i = v,
        "eps_c" => p.eps_c = v,
        "eps_i" => p.eps_i = v,
        "tau_start" => p.tau_start = v,
        "tau_stop" => p.tau_stop = v,
        "psi" => p.psi = v,
        _ => unreachable!(),
    }
}

/// Run Baum-Welch over a set of pairs. Returns the fitted parameters and the
/// log-odds of the training set after each iteration.
pub fn em(
    start: &Params,
    pairs: &[(Vec<u8>, Vec<u8>)],
    iters: usize,
    fit: &Fit,
    budget_mb: usize,
    verbose: bool,
) -> (Params, Vec<f64>) {
    let mut p = start.clone();
    let mut trace = Vec::new();

    // The null is the pooled third-order composition of the training pairs and
    // does not change between iterations.
    let mut seqs: Vec<&[u8]> = Vec::new();
    for (x, y) in pairs {
        seqs.push(x);
        seqs.push(y);
    }
    p.pi[NUL] = fit_null(&seqs, fit.prior);
    p.hky.phi = p.null_composition();

    for it in 0..iters {
        let mut c = Counts::default();
        for (x, y) in pairs {
            let ex = SeqEmit::new(x, &p);
            let ey = SeqEmit::new(y, &p);
            let env = Envelope::full(x.len(), y.len());
            let stride = choose_stride(x.len(), env.max_width(), budget_mb);
            let dp = Dp::new(&p, &ex, &ey, env);
            dp.sweep(stride, 2.0, Some(&mut c));
        }
        trace.push(c.ln_odds);
        if verbose {
            eprintln!(
                "  iteration {:2}  ln-odds {:.3}  t = [{:.4} {:.4} {:.4} {:.4}]  \
                 gamma_c {:.5} eps_c {:.3}",
                it, c.ln_odds, p.t[0], p.t[1], p.t[2], p.t[IG], p.gamma_c, p.eps_c
            );
        }
        maximise(&mut p, &c, fit);
        p.hky.phi = p.null_composition();
    }
    (p, trace)
}

/// Mean Kullback-Leibler divergence from `a` to `b` over contexts, in nats.
pub fn mean_kl(a: &[[f64; 4]; NCTX], b: &[[f64; 4]; NCTX]) -> f64 {
    let mut acc = 0.0;
    for ctx in 0..NCTX {
        for k in 0..4 {
            if a[ctx][k] > 0.0 {
                acc += a[ctx][k] * (a[ctx][k] / b[ctx][k].max(1e-12)).ln();
            }
        }
    }
    acc / NCTX as f64
}

/// Composition tables for a real genome, started from its own three-periodic
/// structure: `pi[f]` counts positions whose index is congruent to `f` modulo
/// three, and `pi[IG]` counts every position.
///
/// A protein-coding genome is three-periodic in composition whatever its genes'
/// phase, so this separates the three codon positions from each other and from
/// the mean without being told where any gene is. Which of the three tables
/// ends up meaning "first codon position" depends on where the genome's coding
/// happens to start, so the frame labels this produces are determined only up
/// to a rotation; nothing downstream depends on which rotation it is.
pub fn phase_init(seqs: &[&[u8]], prior: f64) -> Pi {
    let mut pi: Pi = vec![[[prior; 4]; NCTX]; NFRAME];
    for s in seqs {
        for k in 0..s.len() {
            let b = s[k];
            if b == crate::alphabet::AMBIG {
                continue;
            }
            let ctx = crate::alphabet::context_at(s, k);
            pi[k % 3][ctx][b as usize] += 1.0;
            pi[IG][ctx][b as usize] += 1.0;
        }
    }
    for f in 0..NFRAME {
        for ctx in 0..NCTX {
            normalise(&mut pi[f][ctx]);
        }
    }
    pi
}

/// A starting point that knows nothing about the truth: flat composition, a
/// mild third-position wobble and generic indel rates.
pub fn naive_start(hky: Hky) -> Params {
    let mut p = Params::default();
    p.hky = hky;
    p
}
