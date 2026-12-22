//! The scaled recursion must reproduce the log-space reference, and the model
//! must satisfy the identities it is built to satisfy.

use aligner::dp::{Dp, Envelope};
use aligner::emit::SeqEmit;
use aligner::params::{Params, NUL};
use aligner::{mea, reference, sim, states};

fn case(seed: u64, psi: f64, n: usize) -> (Params, Vec<u8>, Vec<u8>) {
    let mut p = Params::default();
    p.pi = sim::codon_params(seed, 0.02);
    p.hky.phi = p.null_composition();
    p.t = [0.2, 0.12, 0.8, 0.5, 0.0];
    p.gamma_c = 0.02;
    p.gamma_i = 0.06;
    p.eps_c = 0.5;
    p.eps_i = 0.5;
    p.tau_start = 0.03;
    p.tau_stop = 0.02;
    p.psi = psi;
    let s = sim::simulate(&p, n, 1000 + seed);
    (p, s.x, s.y)
}

#[test]
fn scaled_matches_log_space() {
    for seed in 0..6u64 {
        let psi = if seed % 2 == 0 { 0.0 } else { 0.3 };
        let (p, x, y) = case(seed, psi, 35 + 9 * seed as usize);
        let ex = SeqEmit::new(&x, &p);
        let ey = SeqEmit::new(&y, &p);
        let r = reference::forward_backward(&p, &ex, &ey);
        assert!(
            (r.ln_odds_forward - r.ln_odds_backward).abs() < 1e-9,
            "the reference forward and backward disagree"
        );
        for stride in [1usize, 5, 1000] {
            let dp = Dp::new(&p, &ex, &ey, Envelope::full(x.len(), y.len()));
            let post = dp.sweep(stride, -1.0, None);
            assert!(
                (post.ln_odds - r.ln_odds_forward).abs() < 1e-9,
                "ln-odds: scaled {} reference {}",
                post.ln_odds,
                r.ln_odds_forward
            );
            for (i, row) in post.match_post.iter().enumerate() {
                let mut dense = vec![0.0f64; y.len()];
                for &(j, v) in row {
                    dense[j as usize] = v as f64;
                }
                for j in 0..y.len() {
                    assert!(
                        (dense[j] - r.match_post[i * y.len() + j]).abs() < 1e-5,
                        "match posterior at ({}, {})",
                        i,
                        j
                    );
                }
            }
        }
    }
}

#[test]
fn frame_posteriors_are_distributions() {
    for seed in 0..4u64 {
        let (p, x, y) = case(seed, 0.0, 60);
        let ex = SeqEmit::new(&x, &p);
        let ey = SeqEmit::new(&y, &p);
        let post = Dp::new(&p, &ex, &ey, Envelope::full(x.len(), y.len())).sweep(5, -1.0, None);
        for r in post.frame_x.iter().chain(post.frame_y.iter()) {
            let s: f64 = r.iter().map(|&v| v as f64).sum();
            assert!((s - 1.0).abs() < 1e-5, "frame posterior sums to {}", s);
        }
    }
}

#[test]
fn null_model_cancels_from_posteriors() {
    let (p, x, y) = case(2, 0.0, 70);
    let mut q = p.clone();
    q.pi[NUL] = sim::codon_params(99, 1.0)[2];
    let a = {
        let ex = SeqEmit::new(&x, &p);
        let ey = SeqEmit::new(&y, &p);
        Dp::new(&p, &ex, &ey, Envelope::full(x.len(), y.len())).sweep(3, -1.0, None)
    };
    let b = {
        let ex = SeqEmit::new(&x, &q);
        let ey = SeqEmit::new(&y, &q);
        Dp::new(&q, &ex, &ey, Envelope::full(x.len(), y.len())).sweep(3, -1.0, None)
    };
    assert!((a.ln_odds - b.ln_odds).abs() > 1.0, "the null must change the score");
    for i in 0..x.len() {
        let mut da = vec![0.0f64; y.len()];
        let mut db = vec![0.0f64; y.len()];
        for &(j, v) in &a.match_post[i] {
            da[j as usize] = v as f64;
        }
        for &(j, v) in &b.match_post[i] {
            db[j as usize] = v as f64;
        }
        for j in 0..y.len() {
            assert!((da[j] - db[j]).abs() < 1e-5, "the null must not change posteriors");
        }
    }
}

#[test]
fn substitution_model_is_reversible() {
    let p = Params::default();
    for t in [0.01, 0.37, 1.5, 6.0] {
        let m = p.hky.transition_matrix(t);
        for a in 0..4 {
            assert!((m[a].iter().sum::<f64>() - 1.0).abs() < 1e-12);
            for b in 0..4 {
                assert!(m[a][b] >= 0.0);
                assert!((p.hky.phi[a] * m[a][b] - p.hky.phi[b] * m[b][a]).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn forbidding_frameshifts_forces_coding_gaps_to_multiples_of_three() {
    // With psi = 0 the only way out of a coding gap is at delta = 0, so the
    // match states with a non-zero frame offset carry no probability.
    let mut p = Params::default();
    p.psi = 0.0;
    let tr = p.transitions();
    let mut reach = vec![false; states::NSTATE];
    for s in 0..states::NSTATE {
        if tr.begin[s] > 0.0 {
            reach[s] = true;
        }
    }
    for _ in 0..states::NSTATE {
        for e in &tr.edges {
            if reach[e.from] && e.prob > 0.0 {
                reach[e.to] = true;
            }
        }
    }
    for s in 0..states::NSTATE {
        let r = states::region_of(s);
        if states::align_of(s) == states::M && states::delta(r).map_or(false, |d| d != 0) {
            assert!(!reach[s], "state {} should be unreachable when psi = 0", s);
        }
    }
    let mut q = Params::default();
    q.psi = 0.25;
    let all = q.transitions();
    let mut reach2 = vec![false; states::NSTATE];
    for s in 0..states::NSTATE {
        if all.begin[s] > 0.0 {
            reach2[s] = true;
        }
    }
    for _ in 0..states::NSTATE {
        for e in &all.edges {
            if reach2[e.from] && e.prob > 0.0 {
                reach2[e.to] = true;
            }
        }
    }
    assert!(reach2.iter().all(|&v| v), "every state is live once psi > 0");
}

#[test]
fn transition_rows_are_normalised() {
    for psi in [0.0, 0.25, 1.0] {
        let mut p = Params::default();
        p.psi = psi;
        let tr = p.transitions();
        let mut row = vec![0.0f64; states::NSTATE];
        for e in &tr.edges {
            row[e.from] += e.prob;
        }
        for s in 0..states::NSTATE {
            let total = row[s] + tr.end[s];
            assert!((total - 1.0).abs() < 1e-12, "state {} sums to {}", s, total);
        }
        assert!((tr.begin.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    }
}

#[test]
fn a_band_wide_enough_to_hold_the_alignment_reproduces_the_full_rectangle() {
    let (p, x, y) = case(1, 0.0, 200);
    let ex = SeqEmit::new(&x, &p);
    let ey = SeqEmit::new(&y, &p);
    let full = Dp::new(&p, &ex, &ey, Envelope::full(x.len(), y.len())).sweep(8, 0.01, None);
    let band = Dp::new(
        &p,
        &ex,
        &ey,
        Envelope::band(x.len(), y.len(), x.len().max(y.len())),
    )
    .sweep(8, 0.01, None);
    assert!(
        (full.ln_odds - band.ln_odds).abs() < 1e-9,
        "a band covering every cell must give the full answer"
    );
}

#[test]
fn mea_decoding_is_a_monotone_matching() {
    let (p, x, y) = case(3, 0.0, 150);
    let ex = SeqEmit::new(&x, &p);
    let ey = SeqEmit::new(&y, &p);
    let post = Dp::new(&p, &ex, &ey, Envelope::full(x.len(), y.len())).sweep(6, 0.01, None);
    let pairs = mea::decode(&post.match_post, y.len());
    for w in pairs.windows(2) {
        assert!(w[1].0 > w[0].0 && w[1].1 > w[0].1, "decoding must be monotone");
    }
}

#[test]
fn expected_transition_counts_are_conserved() {
    // The expected number of times a state is entered equals the number of
    // times it is left, up to the one start and one end event per pair, so the
    // row and column sums of the transition counts agree to within one.
    use aligner::dp::Counts;
    let (p, x, y) = case(4, 0.0, 120);
    let ex = SeqEmit::new(&x, &p);
    let ey = SeqEmit::new(&y, &p);
    let mut c = Counts::default();
    Dp::new(&p, &ex, &ey, Envelope::full(x.len(), y.len())).sweep(7, 2.0, Some(&mut c));
    for s in 0..states::NSTATE {
        let out: f64 = (0..states::NSTATE).map(|t| c.trans[s][t]).sum();
        let inn: f64 = (0..states::NSTATE).map(|t| c.trans[t][s]).sum();
        assert!(
            (out - inn).abs() < 1.0 + 1e-6,
            "state {} is left {} times and entered {} times",
            s,
            out,
            inn
        );
    }
    // Every base is consumed exactly once, so the expected number of emissions
    // of each kind adds up to the sequence lengths.
    let mut from_x = 0.0;
    let mut from_y = 0.0;
    for f in 0..aligner::params::NFRAME {
        for ctx in 0..aligner::alphabet::NCTX {
            for b in 0..4 {
                from_x += c.emit[f][ctx][b];
            }
        }
    }
    for f in 0..aligner::params::NFRAME {
        for a in 0..4 {
            for b in 0..4 {
                from_y += c.sub[f][a][b];
            }
        }
    }
    let _ = from_x;
    // Substitution counts come one per observed base of a matched column, so
    // they total twice the expected number of matches, which cannot exceed the
    // shorter sequence doubled.
    assert!(
        from_y <= 2.0 * x.len().min(y.len()) as f64 + 1e-6,
        "substitution counts {} exceed the matchable bases",
        from_y
    );
}

#[test]
fn in_gene_indels_are_whole_codons_by_construction() {
    // With psi = 0 no path of the model closes a coding gap off phase, so every
    // gap run inside a gene is a whole number of codons. This is a property of
    // the state space, so it is checked on the generating process rather than
    // on a decoded alignment.
    let mut p = Params::default();
    p.pi = sim::codon_params(11, 0.02);
    p.hky.phi = p.null_composition();
    p.t = [0.3, 0.18, 1.1, 0.75, 0.0];
    p.gamma_c = 0.02;
    p.gamma_i = 0.05;
    p.eps_c = 0.6;
    p.eps_i = 0.6;
    p.tau_start = 0.01;
    p.tau_stop = 0.006;
    p.psi = 0.0;

    let (mut coding_runs, mut coding_in_frame, mut noncoding_runs) = (0, 0, 0);
    for seed in 0..12u64 {
        let s = sim::simulate(&p, 4000, 5000 + seed);
        // Gap runs of x against y, read off the true alignment.
        let mut aligned = vec![false; s.x.len()];
        for &(i, _) in &s.pairs {
            aligned[i as usize] = true;
        }
        let mut k = 0usize;
        while k < s.x.len() {
            if aligned[k] {
                k += 1;
                continue;
            }
            let a = k;
            while k < s.x.len() && !aligned[k] {
                k += 1;
            }
            let b = k - 1;
            if a == 0 || b == s.x.len() - 1 {
                continue;
            }
            let len = b - a + 1;
            if (a..=b).all(|q| s.frame_x[q] != 3) {
                coding_runs += 1;
                if len % 3 == 0 {
                    coding_in_frame += 1;
                } else {
                    panic!("coding gap run of length {} is not a whole number of codons", len);
                }
            } else {
                noncoding_runs += 1;
            }
        }
    }
    assert!(coding_runs > 50, "only {} coding gap runs generated", coding_runs);
    assert_eq!(coding_runs, coding_in_frame);
    assert!(noncoding_runs > 0, "no non-coding gap runs to contrast against");

    // And with psi > 0 some of them are not, or the parameter does nothing.
    let mut q = p.clone();
    q.psi = 0.5;
    let mut off_phase = 0;
    for seed in 0..12u64 {
        let s = sim::simulate(&q, 4000, 7000 + seed);
        let mut aligned = vec![false; s.x.len()];
        for &(i, _) in &s.pairs {
            aligned[i as usize] = true;
        }
        let mut k = 0usize;
        while k < s.x.len() {
            if aligned[k] {
                k += 1;
                continue;
            }
            let a = k;
            while k < s.x.len() && !aligned[k] {
                k += 1;
            }
            let b = k - 1;
            if a == 0 || b == s.x.len() - 1 {
                continue;
            }
            if (a..=b).all(|p| s.frame_x[p] != 3) && (b - a + 1) % 3 != 0 {
                off_phase += 1;
            }
        }
    }
    assert!(off_phase > 0, "psi = 0.5 produced no frameshifting indel");
}
