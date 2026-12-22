//! Command line driver: validation, accuracy sweeps, training, timing and a
//! real-data check against GenBank CDS annotations.

use std::time::Instant;

use aligner::alphabet::{encode_seq, AMBIG};
use aligner::dp::{choose_stride, Dp, Envelope};
use aligner::emit::SeqEmit;
use aligner::genbank;
use aligner::mea;
use aligner::params::{Params, IG, NFRAME, NUL};
use aligner::reference;
use aligner::sim;
use aligner::train::{self, Fit};
use aligner::{fasta, states};

fn scaled(base: &Params, factor: f64) -> Params {
    let mut p = base.clone();
    for f in 0..NFRAME {
        if f != NUL {
            p.t[f] *= factor;
        }
    }
    p
}

/// Fraction of aligned pairs whose two bases agree.
fn identity(x: &[u8], y: &[u8], pairs: &[(u32, u32)]) -> f64 {
    if pairs.is_empty() {
        return 0.0;
    }
    let same = pairs
        .iter()
        .filter(|&&(i, j)| x[i as usize] == y[j as usize])
        .count();
    same as f64 / pairs.len() as f64
}

/// Frame recovery from a posterior table against a known per-base frame.
/// Returns (coding positions, coding correct, non-coding positions,
/// non-coding correct).
fn frame_recovery(post: &[[f32; 4]], truth: &[u8]) -> (usize, usize, usize, usize) {
    let (mut nc, mut cc, mut ni, mut ci) = (0, 0, 0, 0);
    for (k, p) in post.iter().enumerate() {
        let mut best = 0usize;
        for f in 1..4 {
            if p[f] > p[best] {
                best = f;
            }
        }
        if truth[k] == 3 {
            ni += 1;
            if best == 3 {
                ci += 1;
            }
        } else {
            nc += 1;
            if best == truth[k] as usize {
                cc += 1;
            }
        }
    }
    (nc, cc, ni, ci)
}

fn cmd_validate() {
    println!("# Agreement of the scaled recursion with the log-space reference");
    println!();
    println!("| case | lx | ly | ln-odds (scaled) | ln-odds (log fwd) | ln-odds (log bwd) | max |dP(i~j)| | max |dP(frame)| | max row-sum error |");
    println!("|---|---|---|---|---|---|---|---|---|");
    let mut worst_z: f64 = 0.0;
    let mut worst_p: f64 = 0.0;
    let mut worst_f: f64 = 0.0;
    let mut worst_r: f64 = 0.0;
    for case in 0..8u64 {
        let mut p = Params::default();
        p.pi = sim::codon_params(case, 0.02);
        p.hky.phi = p.null_composition();
        p.t = [0.2, 0.12, 0.8, 0.5, 0.0];
        p.gamma_c = 0.02;
        p.gamma_i = 0.06;
        p.eps_c = 0.5;
        p.eps_i = 0.5;
        p.tau_start = 0.03;
        p.tau_stop = 0.02;
        p.psi = if case % 2 == 0 { 0.0 } else { 0.3 };
        let s = sim::simulate(&p, 40 + 7 * case as usize, 1000 + case);
        let (x, y) = (s.x.clone(), s.y.clone());
        if x.is_empty() || y.is_empty() {
            continue;
        }
        let ex = SeqEmit::new(&x, &p);
        let ey = SeqEmit::new(&y, &p);
        let r = reference::forward_backward(&p, &ex, &ey);
        let env = Envelope::full(x.len(), y.len());
        let dp = Dp::new(&p, &ex, &ey, env);
        // A stride of 1 and a large stride exercise both the checkpointed and
        // the non-checkpointed paths.
        let stride = if case % 3 == 0 { 1 } else { 7 };
        let post = dp.sweep(stride, -1.0, None);

        let dz = (post.ln_odds - r.ln_odds_forward).abs();
        let dzb = (r.ln_odds_backward - r.ln_odds_forward).abs();
        let mut dp_max: f64 = 0.0;
        for (i, row) in post.match_post.iter().enumerate() {
            let mut dense = vec![0.0f64; y.len()];
            for &(j, v) in row {
                dense[j as usize] = v as f64;
            }
            for j in 0..y.len() {
                dp_max = dp_max.max((dense[j] - r.match_post[i * y.len() + j]).abs());
            }
        }
        let mut df_max: f64 = 0.0;
        for i in 0..x.len() {
            for f in 0..4 {
                df_max = df_max.max((post.frame_x[i][f] as f64 - r.frame_x[i][f]).abs());
            }
        }
        for j in 0..y.len() {
            for f in 0..4 {
                df_max = df_max.max((post.frame_y[j][f] as f64 - r.frame_y[j][f]).abs());
            }
        }
        // Every base of x is emitted exactly once, so its frame posterior must
        // sum to one.
        let mut dr_max: f64 = 0.0;
        for i in 0..x.len() {
            let s: f64 = post.frame_x[i].iter().map(|&v| v as f64).sum();
            dr_max = dr_max.max((s - 1.0).abs());
        }
        for j in 0..y.len() {
            let s: f64 = post.frame_y[j].iter().map(|&v| v as f64).sum();
            dr_max = dr_max.max((s - 1.0).abs());
        }
        println!(
            "| {} | {} | {} | {:.9} | {:.9} | {:.9} | {:.2e} | {:.2e} | {:.2e} |",
            case,
            x.len(),
            y.len(),
            post.ln_odds,
            r.ln_odds_forward,
            r.ln_odds_backward,
            dp_max,
            df_max,
            dr_max
        );
        worst_z = worst_z.max(dz.max(dzb));
        worst_p = worst_p.max(dp_max);
        worst_f = worst_f.max(df_max);
        worst_r = worst_r.max(dr_max);
    }
    println!();
    println!("worst ln-odds discrepancy   {:.3e}", worst_z);
    println!("worst match-posterior error {:.3e}", worst_p);
    println!("worst frame-posterior error {:.3e}", worst_f);
    println!("worst row-sum error         {:.3e}", worst_r);

    // The null model must cancel from the posteriors exactly.
    let mut p = Params::default();
    p.pi = sim::codon_params(5, 0.02);
    p.hky.phi = p.null_composition();
    let s = sim::simulate(&p, 60, 77);
    let ex = SeqEmit::new(&s.x, &p);
    let ey = SeqEmit::new(&s.y, &p);
    let a = Dp::new(&p, &ex, &ey, Envelope::full(s.x.len(), s.y.len())).sweep(3, -1.0, None);
    let mut q = p.clone();
    q.pi[NUL] = sim::codon_params(99, 1.0)[2];
    let ex2 = SeqEmit::new(&s.x, &q);
    let ey2 = SeqEmit::new(&s.y, &q);
    let b = Dp::new(&q, &ex2, &ey2, Envelope::full(s.x.len(), s.y.len())).sweep(3, -1.0, None);
    let mut dmax: f64 = 0.0;
    for i in 0..s.x.len() {
        let mut da = vec![0.0f64; s.y.len()];
        let mut db = vec![0.0f64; s.y.len()];
        for &(j, v) in &a.match_post[i] {
            da[j as usize] = v as f64;
        }
        for &(j, v) in &b.match_post[i] {
            db[j as usize] = v as f64;
        }
        for j in 0..s.y.len() {
            dmax = dmax.max((da[j] - db[j]).abs());
        }
    }
    println!();
    println!(
        "replacing the null model changes ln-odds by {:.3} and the match \
         posteriors by at most {:.3e}",
        b.ln_odds - a.ln_odds,
        dmax
    );

    // Detailed balance and row sums of the substitution model.
    let hky = p.hky.clone();
    let m = hky.transition_matrix(0.37);
    let mut rs: f64 = 0.0;
    let mut db2: f64 = 0.0;
    for a in 0..4 {
        rs = rs.max((m[a].iter().sum::<f64>() - 1.0).abs());
        for b in 0..4 {
            db2 = db2.max((hky.phi[a] * m[a][b] - hky.phi[b] * m[b][a]).abs());
        }
    }
    println!(
        "substitution matrix: max row-sum error {:.2e}, max detailed-balance error {:.2e}",
        rs, db2
    );
}

struct SweepRow {
    factor: f64,
    identity: f64,
    frame_cod: (usize, usize),
    frame_ig: (usize, usize),
    mea: (f64, f64),
    thr: (f64, f64),
    cells: u64,
    secs: f64,
}

fn run_sweep(factors: &[f64], target: usize, reps: usize, trained: bool, gene_rich: bool) -> Vec<SweepRow> {
    let mut out = Vec::new();
    for &factor in factors {
        let mut base = Params::default();
        base.pi = sim::codon_params(7, 0.02);
        base.hky.kappa = 4.0;
        base.hky.phi = base.null_composition();
        base.t = [0.30, 0.18, 1.10, 0.75, 0.0];
        base.gamma_c = 0.004;
        base.gamma_i = 0.02;
        base.eps_c = 0.55;
        base.eps_i = 0.65;
        if gene_rich {
            base.tau_start = 0.006;
            base.tau_stop = 0.004;
        } else {
            base.tau_start = 0.0015;
            base.tau_stop = 0.0008;
        }
        base.psi = 0.0;
        let truth = scaled(&base, factor);

        let mut idsum = 0.0;
        let (mut nc, mut cc, mut ni, mut ci) = (0usize, 0usize, 0usize, 0usize);
        let (mut ms, mut mp) = (0.0, 0.0);
        let (mut ts, mut tp) = (0.0, 0.0);
        let mut cells = 0u64;
        let mut secs = 0.0;
        for rep in 0..reps {
            let s = sim::simulate(&truth, target, 4242 + rep as u64 * 31);
            let score = if trained {
                truth.clone()
            } else {
                let mut q = truth.clone();
                q.pi[NUL] = train::fit_null(&[&s.x, &s.y], 0.5);
                q
            };
            let mut score = score;
            score.pi[NUL] = train::fit_null(&[&s.x, &s.y], 0.5);
            score.hky.phi = score.null_composition();
            let ex = SeqEmit::new(&s.x, &score);
            let ey = SeqEmit::new(&s.y, &score);
            let env = Envelope::full(s.x.len(), s.y.len());
            cells += env.cells();
            let stride = choose_stride(s.x.len(), env.max_width(), 512);
            let dp = Dp::new(&score, &ex, &ey, env);
            let t0 = Instant::now();
            let post = dp.posteriors(stride, 0.01);
            secs += t0.elapsed().as_secs_f64();

            idsum += identity(&s.x, &s.y, &s.pairs);
            let (a, b, c, d) = frame_recovery(&post.frame_x, &s.frame_x);
            nc += a;
            cc += b;
            ni += c;
            ci += d;
            let (a2, b2, c2, d2) = frame_recovery(&post.frame_y, &s.frame_y);
            nc += a2;
            cc += b2;
            ni += c2;
            ci += d2;

            let truth_pairs = s.pairs.clone();
            let pred = mea::decode(&post.match_post, s.y.len());
            let (sn, pv) = mea::accuracy(&pred, &truth_pairs);
            ms += sn;
            mp += pv;
            let pred2 = mea::threshold(&post.match_post, 0.5);
            let (sn2, pv2) = mea::accuracy(&pred2, &truth_pairs);
            ts += sn2;
            tp += pv2;
        }
        let r = reps as f64;
        out.push(SweepRow {
            factor,
            identity: idsum / r,
            frame_cod: (nc, cc),
            frame_ig: (ni, ci),
            mea: (ms / r, mp / r),
            thr: (ts / r, tp / r),
            cells,
            secs,
        });
    }
    out
}

fn cmd_accuracy(target: usize, reps: usize, gene_rich: bool) {
    let factors = [0.3, 0.6, 1.0, 1.4, 1.8, 2.4, 3.0];
    let rows = run_sweep(&factors, target, reps, true, gene_rich);
    println!("# Accuracy against the known frame and the known alignment");
    println!();
    println!(
        "Simulated pairs of about {} bases, {} replicates per row, scoring with \
         the generating parameters. Gene structure: {}.",
        target,
        reps,
        if gene_rich {
            "several short genes per sequence"
        } else {
            "one long polyprotein, as the target viruses have"
        }
    );
    println!();
    println!("| divergence factor | nucleotide identity | coding positions | frame correct | non-coding positions | non-coding correct | MEA sensitivity | MEA PPV | P>0.5 sensitivity | P>0.5 PPV |");
    println!("|---|---|---|---|---|---|---|---|---|---|");
    for r in &rows {
        println!(
            "| {:.1} | {:.3} | {} | {:.3} | {} | {:.3} | {:.3} | {:.3} | {:.3} | {:.3} |",
            r.factor,
            r.identity,
            r.frame_cod.0,
            r.frame_cod.1 as f64 / r.frame_cod.0.max(1) as f64,
            r.frame_ig.0,
            r.frame_ig.1 as f64 / r.frame_ig.0.max(1) as f64,
            r.mea.0,
            r.mea.1,
            r.thr.0,
            r.thr.1
        );
    }
    let tc: u64 = rows.iter().map(|r| r.cells).sum();
    let ts: f64 = rows.iter().map(|r| r.secs).sum();
    println!();
    println!(
        "{} cells of forward-backward in {:.2} s: {:.3} M cells/s",
        tc,
        ts,
        tc as f64 / ts / 1e6
    );
}


/// Dispersion of a composition model across frames: the mean over contexts of
/// the Jensen-Shannon divergence between the coding and the intergenic
/// conditional, in bits. Zero means the frame is invisible to composition.
fn frame_signal(p: &Params) -> [f64; 3] {
    let mut out = [0.0f64; 3];
    for f in 0..3 {
        let mut acc = 0.0;
        for ctx in 0..aligner::alphabet::NCTX {
            let a = p.pi[f][ctx];
            let b = p.pi[IG][ctx];
            let mut js = 0.0;
            for k in 0..4 {
                let m = 0.5 * (a[k] + b[k]);
                if a[k] > 0.0 {
                    js += 0.5 * a[k] * (a[k] / m).ln();
                }
                if b[k] > 0.0 {
                    js += 0.5 * b[k] * (b[k] / m).ln();
                }
            }
            acc += js / std::f64::consts::LN_2;
        }
        out[f] = acc / aligner::alphabet::NCTX as f64;
    }
    out
}

/// Where the frame posterior's information comes from: composition, which is
/// visible in one sequence, or the per-codon-position substitution rate, which
/// needs both.
fn cmd_ablate(target: usize, reps: usize, gene_rich: bool) {
    let mut truth = Params::default();
    truth.pi = sim::codon_params(7, 0.02);
    truth.hky.kappa = 4.0;
    truth.hky.phi = truth.null_composition();
    truth.t = [0.30, 0.18, 1.10, 0.75, 0.0];
    truth.gamma_c = 0.004;
    truth.gamma_i = 0.02;
    truth.eps_c = 0.55;
    truth.eps_i = 0.65;
    if gene_rich {
        truth.tau_start = 0.006;
        truth.tau_stop = 0.004;
    } else {
        truth.tau_start = 0.0015;
        truth.tau_stop = 0.0008;
    }
    truth.psi = 0.0;

    let fs = frame_signal(&truth);
    println!("# Which signal the frame posterior is using");
    println!();
    println!(
        "The generating composition model separates the codon positions from \
         intergenic sequence by {:.3}, {:.3} and {:.3} bits of Jensen-Shannon \
         divergence per position, averaged over contexts.",
        fs[0], fs[1], fs[2]
    );
    println!();
    println!("Scoring models:");
    println!();
    println!("- *full* is the generating model.");
    println!("- *no composition* flattens the three coding conditionals onto the");
    println!("  intergenic one, leaving only the per-codon-position substitution rates.");
    println!("- *no rate contrast* sets every coding position's divergence to their");
    println!("  mean, leaving only composition.");
    println!("- *neither* removes both and should recover nothing.");
    println!();
    println!("A model with neither signal has nothing to tell it the phase of a gene, so");
    println!("it locks each gene into an arbitrary one; per-replicate accuracy is then");
    println!("close to zero or close to one, which the range column shows.");
    println!();
    println!("| divergence factor | nucleotide identity | scoring model | coding frame correct | range over replicates | non-coding correct | MEA sensitivity |");
    println!("|---|---|---|---|---|---|---|");
    for &factor in &[0.6f64, 1.0, 1.8, 3.0] {
        let gen = scaled(&truth, factor);
        let mut variants: Vec<(&str, Params)> = Vec::new();
        variants.push(("full", gen.clone()));
        let mut nc = gen.clone();
        for f in 0..3 {
            nc.pi[f] = nc.pi[IG];
        }
        variants.push(("no composition", nc));
        let mut nr = gen.clone();
        let mean = (nr.t[0] + nr.t[1] + nr.t[2]) / 3.0;
        for f in 0..3 {
            nr.t[f] = mean;
        }
        variants.push(("no rate contrast", nr));
        let mut nn = gen.clone();
        for f in 0..3 {
            nn.pi[f] = nn.pi[IG];
            nn.t[f] = mean;
        }
        nn.t[IG] = mean;
        variants.push(("neither", nn));

        let mut idsum = 0.0;
        let mut res: Vec<(usize, usize, usize, usize, f64)> = vec![(0, 0, 0, 0, 0.0); variants.len()];
        let mut per_rep: Vec<Vec<f64>> = vec![Vec::new(); variants.len()];
        for rep in 0..reps {
            let s = sim::simulate(&gen, target, 8800 + rep as u64 * 17);
            idsum += identity(&s.x, &s.y, &s.pairs);
            for (v, (_, q)) in variants.iter().enumerate() {
                let mut q = q.clone();
                q.pi[NUL] = train::fit_null(&[&s.x, &s.y], 0.5);
                q.hky.phi = q.null_composition();
                let ex = SeqEmit::new(&s.x, &q);
                let ey = SeqEmit::new(&s.y, &q);
                let env = Envelope::full(s.x.len(), s.y.len());
                let stride = choose_stride(s.x.len(), env.max_width(), 512);
                let post = Dp::new(&q, &ex, &ey, env).posteriors(stride, 0.01);
                let (a, b, c, d) = frame_recovery(&post.frame_x, &s.frame_x);
                let pred = mea::decode(&post.match_post, s.y.len());
                let (sn, _) = mea::accuracy(&pred, &s.pairs);
                res[v].0 += a;
                res[v].1 += b;
                res[v].2 += c;
                res[v].3 += d;
                res[v].4 += sn;
                per_rep[v].push(b as f64 / a.max(1) as f64);
            }
        }
        for (v, (name, _)) in variants.iter().enumerate() {
            let r = res[v];
            let lo = per_rep[v].iter().cloned().fold(f64::INFINITY, f64::min);
            let hi = per_rep[v].iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            println!(
                "| {:.1} | {:.3} | {} | {:.3} | {:.2} to {:.2} | {:.3} | {:.3} |",
                factor,
                idsum / reps as f64,
                name,
                r.1 as f64 / r.0.max(1) as f64,
                lo,
                hi,
                r.3 as f64 / r.2.max(1) as f64,
                r.4 / reps as f64
            );
        }
    }
}


/// Whether allowing frameshifting indels buys anything on data that has them.
fn cmd_frameshift(target: usize, reps: usize) {
    let mut base = Params::default();
    base.pi = sim::codon_params(7, 0.02);
    base.hky.kappa = 4.0;
    base.hky.phi = base.null_composition();
    base.t = [0.30, 0.18, 1.10, 0.75, 0.0];
    base.gamma_c = 0.004;
    base.gamma_i = 0.02;
    base.eps_c = 0.55;
    base.eps_i = 0.65;
    base.tau_start = 0.006;
    base.tau_stop = 0.004;

    println!("# Frameshifting indels");
    println!();
    println!("Data generated with `psi` as given, then scored both ways. `psi = 0` in the");
    println!("scoring model forbids a coding indel whose length is not a multiple of three,");
    println!("so on frameshifted data it has to explain the indel some other way.");
    println!();
    println!("| generating psi | scoring psi | coding frame correct | non-coding correct | MEA sensitivity | MEA PPV | mean ln-odds |");
    println!("|---|---|---|---|---|---|---|");
    for &gen_psi in &[0.0f64, 0.25] {
        let mut gen = base.clone();
        gen.psi = gen_psi;
        for &score_psi in &[0.0f64, 0.25] {
            let (mut nc, mut cc, mut ni, mut ci) = (0usize, 0usize, 0usize, 0usize);
            let (mut sn, mut pv, mut lo) = (0.0, 0.0, 0.0);
            for rep in 0..reps {
                let s = sim::simulate(&gen, target, 6100 + rep as u64 * 29);
                let mut q = gen.clone();
                q.psi = score_psi;
                q.pi[NUL] = train::fit_null(&[&s.x, &s.y], 0.5);
                q.hky.phi = q.null_composition();
                let ex = SeqEmit::new(&s.x, &q);
                let ey = SeqEmit::new(&s.y, &q);
                let env = Envelope::full(s.x.len(), s.y.len());
                let stride = choose_stride(s.x.len(), env.max_width(), 512);
                let post = Dp::new(&q, &ex, &ey, env).posteriors(stride, 0.01);
                let (a, b, c, d) = frame_recovery(&post.frame_x, &s.frame_x);
                nc += a;
                cc += b;
                ni += c;
                ci += d;
                let pred = mea::decode(&post.match_post, s.y.len());
                let (a2, b2) = mea::accuracy(&pred, &s.pairs);
                sn += a2;
                pv += b2;
                lo += post.ln_odds;
            }
            println!(
                "| {:.2} | {:.2} | {:.3} | {:.3} | {:.3} | {:.3} | {:.0} |",
                gen_psi,
                score_psi,
                cc as f64 / nc.max(1) as f64,
                ci as f64 / ni.max(1) as f64,
                sn / reps as f64,
                pv / reps as f64,
                lo / reps as f64
            );
        }
    }
}

fn cmd_bench(sizes: &[usize], budget: usize, frameshift: bool) {
    let mut p = Params::default();
    p.pi = sim::codon_params(7, 0.02);
    p.hky.phi = p.null_composition();
    if frameshift {
        p.psi = 0.25;
    }
    println!("# Timing and scaling, unbanded");
    println!();
    println!("| lx | ly | cells | checkpoint stride | forward checkpoint store | wall time (s) | M cells/s |");
    println!("|---|---|---|---|---|---|---|");
    for &n in sizes {
        let s = sim::simulate(&p, n + 400, 9001);
        assert!(s.x.len() >= n && s.y.len() >= n, "simulation too short");
        let x = &s.x[..n];
        let y = &s.y[..n];
        let ex = SeqEmit::new(x, &p);
        let ey = SeqEmit::new(y, &p);
        let env = Envelope::full(x.len(), y.len());
        let cells = env.cells();
        let stride = choose_stride(x.len(), env.max_width(), budget);
        let dp = Dp::new(&p, &ex, &ey, env);
        let t1 = Instant::now();
        let lnz = dp.ln_odds(stride);
        let dtf = t1.elapsed().as_secs_f64();
        let t0 = Instant::now();
        let post = dp.posteriors(stride, 0.01);
        let dt = t0.elapsed().as_secs_f64();
        let kept: usize = post.match_post.iter().map(|r| r.len()).sum();
        eprintln!("  n={} forward-only {:.2} s ({:.1} M cells/s), full {:.2} s, lnz {:.3}",
            n, dtf, cells as f64 / dtf / 1e6, dt, lnz);
        println!(
            "| {} | {} | {} | {} | {:.0} MB | {:.2} | {:.1} |",
            x.len(),
            y.len(),
            cells,
            stride,
            post.store_bytes as f64 / 1048576.0,
            dt,
            cells as f64 / dt / 1e6
        );
        eprintln!(
            "  n={} ln-odds {:.1}, {} posterior entries kept above 0.01 ({:.2} per row)",
            n,
            post.ln_odds,
            kept,
            kept as f64 / x.len() as f64
        );
    }
}

fn cmd_band(n: usize, widths: &[usize]) {
    let mut p = Params::default();
    p.pi = sim::codon_params(7, 0.02);
    p.hky.phi = p.null_composition();
    p.t = [0.30, 0.18, 1.10, 0.75, 0.0];
    let s = sim::simulate(&p, n, 515);
    let ex = SeqEmit::new(&s.x, &p);
    let ey = SeqEmit::new(&s.y, &p);
    println!("# What a band costs and saves at n = {}", n);
    println!();
    println!("| half-width | cells | fraction of full | wall time (s) | ln-odds | MEA sensitivity | MEA PPV |");
    println!("|---|---|---|---|---|---|---|");
    let full = Envelope::full(s.x.len(), s.y.len()).cells();
    let mut rows: Vec<(Option<usize>, Envelope)> = widths
        .iter()
        .map(|&w| (Some(w), Envelope::band(s.x.len(), s.y.len(), w)))
        .collect();
    rows.push((None, Envelope::full(s.x.len(), s.y.len())));
    for (w, env) in rows {
        let cells = env.cells();
        let stride = choose_stride(s.x.len(), env.max_width(), 512);
        let dp = Dp::new(&p, &ex, &ey, env);
        let t0 = Instant::now();
        let post = dp.posteriors(stride, 0.01);
        let dt = t0.elapsed().as_secs_f64();
        let pred = mea::decode(&post.match_post, s.y.len());
        let (sn, pv) = mea::accuracy(&pred, &s.pairs);
        println!(
            "| {} | {} | {:.4} | {:.2} | {:.1} | {:.3} | {:.3} |",
            w.map(|v| v.to_string()).unwrap_or_else(|| "full".into()),
            cells,
            cells as f64 / full as f64,
            dt,
            post.ln_odds,
            sn,
            pv
        );
    }
}

fn cmd_train(target: usize, pairs: usize, iters: usize, frameshift: bool) {
    let mut truth = Params::default();
    truth.pi = sim::codon_params(7, 0.02);
    truth.hky.kappa = 4.0;
    truth.hky.phi = truth.null_composition();
    truth.t = [0.30, 0.18, 1.10, 0.75, 0.0];
    truth.gamma_c = 0.004;
    truth.gamma_i = 0.02;
    truth.eps_c = 0.55;
    truth.eps_i = 0.65;
    // Genes short enough that a simulated sequence holds several of them, so
    // that gene starts, gene stops and intergenic sequence are all observed
    // often enough to be identifiable.
    truth.tau_start = 0.006;
    truth.tau_stop = 0.004;
    truth.psi = if frameshift { 0.25 } else { 0.0 };

    let mut data = Vec::new();
    for k in 0..pairs {
        let s = sim::simulate(&truth, target, 777 + k as u64 * 13);
        data.push((s.x, s.y));
    }

    let mut nseg = (0usize, 0usize, 0usize);
    for (k, _) in data.iter().enumerate() {
        let s = sim::simulate(&truth, target, 777 + k as u64 * 13);
        let mut prev_cod = false;
        for f in &s.frame_x {
            let cod = *f != 3;
            if cod && !prev_cod {
                nseg.0 += 1;
            }
            if !cod && prev_cod {
                nseg.1 += 1;
            }
            prev_cod = cod;
        }
        nseg.2 += s.frame_x.iter().filter(|&&f| f == 3).count();
    }

    let start = train::naive_start(Default::default());
    let mut fit = Fit::default();
    fit.frameshift = frameshift;
    let t0 = Instant::now();
    let (fitted, trace) = train::em(&start, &data, iters, &fit, 512, true);
    let dt = t0.elapsed().as_secs_f64();

    println!("# Parameter recovery from simulation");
    println!();
    println!(
        "{} pairs of about {} bases, {} Baum-Welch iterations from a flat start, {:.1} s.",
        pairs, target, iters, dt
    );
    println!();
    println!(
        "The training sequences `x` hold {} gene starts, {} gene stops and {} \
         non-coding bases, which is how much data each of those parameters has.",
        nseg.0, nseg.1, nseg.2
    );
    println!();
    println!("| parameter | true | start | fitted |");
    println!("|---|---|---|---|");
    let rows: Vec<(&str, f64, f64, f64)> = vec![
        ("t, codon position 1", truth.t[0], start.t[0], fitted.t[0]),
        ("t, codon position 2", truth.t[1], start.t[1], fitted.t[1]),
        ("t, codon position 3", truth.t[2], start.t[2], fitted.t[2]),
        ("t, intergenic", truth.t[IG], start.t[IG], fitted.t[IG]),
        ("kappa", truth.hky.kappa, start.hky.kappa, fitted.hky.kappa),
        ("gamma, coding", truth.gamma_c, start.gamma_c, fitted.gamma_c),
        ("gamma, intergenic", truth.gamma_i, start.gamma_i, fitted.gamma_i),
        ("epsilon, coding", truth.eps_c, start.eps_c, fitted.eps_c),
        ("epsilon, intergenic", truth.eps_i, start.eps_i, fitted.eps_i),
        ("tau, gene start", truth.tau_start, start.tau_start, fitted.tau_start),
        ("tau, gene stop", truth.tau_stop, start.tau_stop, fitted.tau_stop),
        ("psi", truth.psi, start.psi, fitted.psi),
    ];
    for (n, a, b, c) in rows {
        println!("| {} | {:.5} | {:.5} | {:.5} |", n, a, b, c);
    }
    println!();
    println!("| composition table | mean KL(true || start) | mean KL(true || fitted) |");
    println!("|---|---|---|");
    for (f, name) in [(0, "codon position 1"), (1, "codon position 2"), (2, "codon position 3"), (IG, "intergenic")] {
        println!(
            "| {} | {:.4} | {:.4} |",
            name,
            train::mean_kl(&truth.pi[f], &start.pi[f]),
            train::mean_kl(&truth.pi[f], &fitted.pi[f])
        );
    }
    println!();
    {
        let mut c = aligner::dp::Counts::default();
        for (x, y) in &data {
            let ex = SeqEmit::new(x, &fitted);
            let ey = SeqEmit::new(y, &fitted);
            let env = Envelope::full(x.len(), y.len());
            let stride = choose_stride(x.len(), env.max_width(), 512);
            Dp::new(&fitted, &ex, &ey, env).sweep(stride, 2.0, Some(&mut c));
        }
        let mut open_c = 0.0;
        let mut open_i = 0.0;
        let mut ext_c = 0.0;
        for s in 0..states::NSTATE {
            for t in 0..states::NSTATE {
                let (sa, ta) = (states::align_of(s), states::align_of(t));
                let coding = states::region_of(s) != states::INTERGENIC;
                if sa == states::M && ta != states::M {
                    if coding {
                        open_c += c.trans[s][t];
                    } else {
                        open_i += c.trans[s][t];
                    }
                }
                if sa != states::M && ta == sa && coding {
                    ext_c += c.trans[s][t];
                }
            }
        }
        println!(
            "Expected gap openings in the training set: {:.0} coding, {:.0} intergenic; \
             {:.0} coding gap extensions. A coding gap is a whole number of codons, so \
             only every third extension is informative about epsilon.",
            open_c, open_i, ext_c
        );
    }
    println!();
    print!("ln-odds by iteration:");
    for v in &trace {
        print!(" {:.0}", v);
    }
    println!();

    // Does training change what the model recovers?
    let s = sim::simulate(&truth, target, 31337);
    for (label, p) in [("true parameters", &truth), ("fitted parameters", &fitted)] {
        let mut q = p.clone();
        q.pi[NUL] = train::fit_null(&[&s.x, &s.y], 0.5);
        q.hky.phi = q.null_composition();
        let ex = SeqEmit::new(&s.x, &q);
        let ey = SeqEmit::new(&s.y, &q);
        let env = Envelope::full(s.x.len(), s.y.len());
        let stride = choose_stride(s.x.len(), env.max_width(), 512);
        let post = Dp::new(&q, &ex, &ey, env).posteriors(stride, 0.01);
        let (nc, cc, ni, ci) = frame_recovery(&post.frame_x, &s.frame_x);
        let pred = mea::decode(&post.match_post, s.y.len());
        let (sn, pv) = mea::accuracy(&pred, &s.pairs);
        println!(
            "held-out pair scored with {}: frame correct {:.3} of {} coding, \
             {:.3} of {} non-coding; MEA sensitivity {:.3}, PPV {:.3}",
            label,
            cc as f64 / nc.max(1) as f64,
            nc,
            ci as f64 / ni.max(1) as f64,
            ni,
            sn,
            pv
        );
    }
}

fn load(path: &str) -> Vec<(String, Vec<u8>)> {
    fasta::read(path)
        .expect("fasta")
        .into_iter()
        .map(|r| (r.name, encode_seq(&r.seq)))
        .collect()
}

fn cmd_real(set: &str, gbk: &str, refname: &str, others: &[String], iters: usize) {
    let recs = load(set);
    let ann = genbank::read(gbk).expect("genbank");
    let refseq = recs
        .iter()
        .find(|(n, _)| n == refname)
        .unwrap_or_else(|| panic!("no record named {}", refname));
    println!("# {}", set);
    println!();
    println!(
        "Reference {} is {} bases; {} carries {} forward-strand CDS features over {} bases.",
        refname,
        refseq.1.len(),
        gbk,
        ann.n_cds,
        ann.length
    );
    if ann.length != refseq.1.len() {
        println!();
        println!(
            "The annotation is {} bases and the record is {}; positions are compared \
             over the shorter of the two.",
            ann.length,
            refseq.1.len()
        );
    }
    println!();

    let mut data: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for o in others {
        let r = recs
            .iter()
            .find(|(n, _)| n == o)
            .unwrap_or_else(|| panic!("no record named {}", o));
        data.push((refseq.1.clone(), r.1.clone()));
    }

    let mut p = train::naive_start(Default::default());
    let all: Vec<&[u8]> = data.iter().flat_map(|(a, b)| [a.as_slice(), b.as_slice()]).collect();
    p.pi = train::phase_init(&all, 0.5);
    p.t = [0.35, 0.22, 1.2, 0.9, 0.0];
    p.gamma_c = 0.006;
    p.gamma_i = 0.03;
    p.eps_c = 0.6;
    p.eps_i = 0.7;
    p.tau_start = 0.001;
    p.tau_stop = 0.0005;
    let t0 = Instant::now();
    let (fitted, trace) = train::em(&p, &data, iters, &Fit::default(), 1024, true);
    println!(
        "Baum-Welch on {} pairs, {} iterations, {:.1} s; ln-odds {:.0} -> {:.0}.",
        data.len(),
        iters,
        t0.elapsed().as_secs_f64(),
        trace.first().copied().unwrap_or(0.0),
        trace.last().copied().unwrap_or(0.0)
    );
    println!();
    println!(
        "Fitted divergence: codon positions {:.3}, {:.3}, {:.3}; intergenic {:.3}; \
         kappa {:.2}. Coding gap open {:.4}, extend {:.3}.",
        fitted.t[0], fitted.t[1], fitted.t[2], fitted.t[IG], fitted.hky.kappa,
        fitted.gamma_c, fitted.eps_c
    );
    println!();
    let mut boundary: Vec<Boundary> = Vec::new();
    let mut gaps: Vec<GapStats> = Vec::new();
    println!("| pair | identity over MEA pairs | ln-odds | aligned fraction of reference | CDS positions | frame correct | frame correct up to a constant offset | non-CDS positions | called non-coding |");
    println!("|---|---|---|---|---|---|---|---|---|");
    for (k, o) in others.iter().enumerate() {
        let (x, y) = &data[k];
        let ex = SeqEmit::new(x, &fitted);
        let ey = SeqEmit::new(y, &fitted);
        let env = Envelope::full(x.len(), y.len());
        let stride = choose_stride(x.len(), env.max_width(), 1024);
        let post = Dp::new(&fitted, &ex, &ey, env).posteriors(stride, 0.01);
        let pred = mea::decode(&post.match_post, y.len());
        let id = identity(x, y, &pred);

        let n = x.len().min(ann.frames.len());
        // Per-position frame calls, with the posterior mass behind each.
        let mut calls: Vec<u8> = Vec::with_capacity(n);
        let mut conf: Vec<f32> = Vec::with_capacity(n);
        for k in 0..n {
            let mut b = 0usize;
            for f in 1..4 {
                if post.frame_x[k][f] > post.frame_x[k][b] {
                    b = f;
                }
            }
            calls.push(b as u8);
            conf.push(post.frame_x[k][b]);
        }
        gaps.push(gap_runs(x.len(), &pred, &ann.frames, &calls, o));
        let (mut ncds, mut hit, mut nig, mut igok) = (0usize, 0usize, 0usize, 0usize);
        // The model has no notion of where translation starts, so a whole gene
        // may be recovered in a consistent but shifted phase. Count both the
        // exact agreement and the best agreement under one global offset.
        let mut off_hits = [0usize; 3];
        for k in 0..n {
            let mut best = 0usize;
            for f in 1..4 {
                if post.frame_x[k][f] > post.frame_x[k][best] {
                    best = f;
                }
            }
            if ann.frames[k] == 0 {
                nig += 1;
                if best == 3 {
                    igok += 1;
                }
            } else {
                ncds += 1;
                if best < 3 && (ann.frames[k] >> best) & 1 == 1 {
                    hit += 1;
                }
                if best < 3 {
                    for (o, h) in off_hits.iter_mut().enumerate() {
                        let shifted = (best + o) % 3;
                        if (ann.frames[k] >> shifted) & 1 == 1 {
                            *h += 1;
                        }
                    }
                }
            }
        }
        let ncds_off = *off_hits.iter().max().unwrap_or(&0);
        let called_cod = |k: usize| calls[k] < 3;
        let first_c = (0..n).find(|&k| called_cod(k)).map(|v| v + 1).unwrap_or(0);
        let last_c = (0..n).rev().find(|&k| called_cod(k)).map(|v| v + 1).unwrap_or(0);
        let ann_first = (0..n).find(|&k| ann.frames[k] != 0).map(|v| v + 1).unwrap_or(0);
        let ann_last = (0..n).rev().find(|&k| ann.frames[k] != 0).map(|v| v + 1).unwrap_or(0);
        let cod_recall = (0..n).filter(|&k| ann.frames[k] != 0 && called_cod(k)).count() as f64
            / ncds.max(1) as f64;
        let ncalled = (0..n).filter(|&k| called_cod(k)).count();
        let cod_prec = (0..n).filter(|&k| ann.frames[k] != 0 && called_cod(k)).count() as f64
            / ncalled.max(1) as f64;
        // Confidence of the frame call, over annotated coding positions only.
        let mut csum = 0.0f64;
        for k in 0..n {
            if ann.frames[k] != 0 {
                csum += conf[k] as f64;
            }
        }
        boundary.push(Boundary {
            name: o.clone(),
            first_c,
            last_c,
            ann_first,
            ann_last,
            cod_recall,
            cod_prec,
            mean_conf: csum / ncds.max(1) as f64,
            calls,
            conf,
        });
        println!(
            "| {} vs {} | {:.3} | {:.0} | {:.3} | {} | {:.3} | {:.3} | {} | {:.3} |",
            refname,
            o,
            id,
            post.ln_odds,
            pred.len() as f64 / x.len() as f64,
            ncds,
            hit as f64 / ncds.max(1) as f64,
            ncds_off as f64 / ncds.max(1) as f64,
            nig,
            igok as f64 / nig.max(1) as f64
        );
    }
    report_boundaries(&boundary, &ann);
    report_gaps(&gaps);
}

fn cmd_annot(gbk: &str) {
    let a = genbank::read(gbk).expect("genbank");
    let mut hist = [0usize; 8];
    for &f in &a.frames {
        hist[f as usize & 7] += 1;
    }
    let ncov = a.frames.iter().filter(|&&f| f != 0).count();
    let nmulti = a.frames.iter().filter(|&&f| f.count_ones() > 1).count();
    println!(
        "{}: accession {}, {} bases, {} forward CDS features; {} bases in a CDS \
         ({:.1}%), of which {} sit in more than one reading frame ({:.1}% of covered)",
        gbk,
        a.accession,
        a.length,
        a.n_cds,
        ncov,
        100.0 * ncov as f64 / a.length as f64,
        nmulti,
        100.0 * nmulti as f64 / ncov.max(1) as f64
    );
    print!("  codon-position mask histogram:");
    for (k, h) in hist.iter().enumerate() {
        if *h > 0 {
            print!(" {:03b}={}", k, h);
        }
    }
    println!();
}

struct Boundary {
    name: String,
    first_c: usize,
    last_c: usize,
    ann_first: usize,
    ann_last: usize,
    cod_recall: f64,
    cod_prec: f64,
    mean_conf: f64,
    calls: Vec<u8>,
    conf: Vec<f32>,
}

fn report_boundaries(b: &[Boundary], ann: &genbank::Annotation) {
    println!();
    println!("Extent called coding, against the annotated extent, in one-based reference");
    println!("coordinates; recall is annotated coding positions called coding, precision is");
    println!("positions called coding that are annotated coding. Confidence is the mean");
    println!("posterior behind the chosen frame over annotated coding positions.");
    println!();
    println!("| pair | called coding from | to | annotated from | to | coding recall | coding precision | mean confidence |");
    println!("|---|---|---|---|---|---|---|---|");
    for e in b {
        println!(
            "| {} | {} | {} | {} | {} | {:.3} | {:.3} | {:.3} |",
            e.name, e.first_c, e.last_c, e.ann_first, e.ann_last, e.cod_recall, e.cod_prec,
            e.mean_conf
        );
    }
    if let Some(e) = b.first() {
        println!();
        println!(
            "Codon positions called around the annotated start at {}, for {}. `.` is a \
             non-coding call; digits are the codon position; a call carrying less than \
             half the posterior is written as `a`, `b`, `c` for codon positions 1, 2, \
             3 and as `,` for non-coding, meaning the model is not committing there.",
            e.ann_first, e.name
        );
        println!();
        let lo = e.ann_first.saturating_sub(16);
        let hi = (e.ann_first + 29).min(e.calls.len());
        let mut pred = String::new();
        let mut truth = String::new();
        for k in lo..hi {
            let c = e.calls[k];
            let weak = e.conf[k] < 0.5;
            pred.push(match (c, weak) {
                (3, false) => '.',
                (3, true) => ',',
                (f, false) => (b'1' + f) as char,
                (f, true) => (b'a' + f) as char,
            });
            let m = ann.frames[k];
            truth.push(if m == 0 {
                '.'
            } else {
                (b'1' + m.trailing_zeros() as u8) as char
            });
        }
        println!("```text");
        println!("position  {}", lo + 1);
        println!("called    {}", pred);
        println!("annotated {}", truth);
        println!("```");
    }
}

/// Whether the log-odds picks the right relative orientation of a pair. The
/// state space has no minus strand, so the way to handle a sequence that is
/// given reverse complemented is to score both ways and take the better.
fn cmd_orient(set: &str, refname: &str, others: &[String]) {
    let recs = load(set);
    let refseq = &recs
        .iter()
        .find(|(n, _)| n == refname)
        .unwrap_or_else(|| panic!("no record named {}", refname))
        .1;
    let mut p = train::naive_start(Default::default());
    let all: Vec<&[u8]> = recs.iter().map(|(_, s)| s.as_slice()).collect();
    p.pi = train::phase_init(&all, 0.5);
    p.t = [0.45, 0.28, 1.2, 0.4, 0.0];
    p.gamma_c = 0.004;
    p.eps_c = 0.9;
    p.pi[NUL] = train::fit_null(&all, 0.5);
    p.hky.phi = p.null_composition();

    println!("# Relative orientation from the log-odds");
    println!();
    println!("| pair | log-odds, as given | log-odds, reverse complemented | difference | orientation called |");
    println!("|---|---|---|---|---|");
    let ex = SeqEmit::new(refseq, &p);
    for o in others {
        let y = &recs
            .iter()
            .find(|(n, _)| n == o)
            .unwrap_or_else(|| panic!("no record named {}", o))
            .1;
        let yr = aligner::alphabet::revcomp(y);
        let mut sc = [0.0f64; 2];
        for (k, cand) in [y.as_slice(), yr.as_slice()].iter().enumerate() {
            let ey = SeqEmit::new(cand, &p);
            let env = Envelope::full(refseq.len(), cand.len());
            let stride = choose_stride(refseq.len(), env.max_width(), 1024);
            sc[k] = Dp::new(&p, &ex, &ey, env).ln_odds(stride);
        }
        println!(
            "| {} vs {} | {:.0} | {:.0} | {:+.0} | {} |",
            refname,
            o,
            sc[0],
            sc[1],
            sc[0] - sc[1],
            if sc[0] > sc[1] { "as given" } else { "reverse complemented" }
        );
    }
}


/// Gap runs of one pairwise alignment, in reference coordinates.
///
/// A deletion run is a maximal run of reference positions with no partner in
/// the other sequence; an insertion run is the other sequence's bases that
/// fall between two consecutive aligned reference positions. Runs at either
/// end of the reference are truncation rather than indel and are left out.
/// "In frame" means the run's length is a multiple of three.
struct GapStats {
    name: String,
    runs: usize,
    in_cds: usize,
    in_cds_frame: usize,
    model_coding: usize,
    model_coding_frame: usize,
    lengths: Vec<usize>,
}

fn gap_runs(
    lx: usize,
    pred: &[(u32, u32)],
    ann: &[u8],
    calls: &[u8],
    name: &str,
) -> GapStats {
    let mut g = GapStats {
        name: name.to_string(),
        runs: 0,
        in_cds: 0,
        in_cds_frame: 0,
        model_coding: 0,
        model_coding_frame: 0,
        lengths: Vec::new(),
    };
    let ann_cds = |p: usize| p < ann.len() && ann[p] != 0;
    let mod_cod = |p: usize| p < calls.len() && calls[p] < 3;

    let mut aligned = vec![false; lx];
    for &(i, _) in pred {
        aligned[i as usize] = true;
    }
    // Deletion runs.
    let mut k = 0usize;
    while k < lx {
        if aligned[k] {
            k += 1;
            continue;
        }
        let a = k;
        while k < lx && !aligned[k] {
            k += 1;
        }
        let b = k - 1;
        if a == 0 || b == lx - 1 {
            continue;
        }
        let len = b - a + 1;
        g.runs += 1;
        g.lengths.push(len);
        if (a..=b).all(ann_cds) {
            g.in_cds += 1;
            if len % 3 == 0 {
                g.in_cds_frame += 1;
            }
        }
        if (a..=b).all(mod_cod) {
            g.model_coding += 1;
            if len % 3 == 0 {
                g.model_coding_frame += 1;
            }
        }
    }
    // Insertion runs, placed by the reference positions they sit between.
    for w in pred.windows(2) {
        let (i0, j0) = w[0];
        let (i1, j1) = w[1];
        let len = (j1 - j0 - 1) as usize;
        if len == 0 {
            continue;
        }
        g.runs += 1;
        g.lengths.push(len);
        if ann_cds(i0 as usize) && ann_cds(i1 as usize) {
            g.in_cds += 1;
            if len % 3 == 0 {
                g.in_cds_frame += 1;
            }
        }
        if mod_cod(i0 as usize) && mod_cod(i1 as usize) {
            g.model_coding += 1;
            if len % 3 == 0 {
                g.model_coding_frame += 1;
            }
        }
    }
    g
}

fn report_gaps(g: &[GapStats]) {
    println!();
    println!("Gap runs placed inside a coding sequence, and how many of them are a whole");
    println!("number of codons. \"Annotated CDS\" selects runs lying inside the reference's");
    println!("GenBank CDS; \"called coding\" selects runs the model itself places inside a");
    println!("gene, which is where the state space constrains them.");
    println!();
    println!("| pair | gap runs | median length | in annotated CDS | of those in frame | in a region called coding | of those in frame |");
    println!("|---|---|---|---|---|---|---|");
    let (mut tr, mut tc, mut tcf, mut tm, mut tmf) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut all_len: Vec<usize> = Vec::new();
    for e in g {
        let mut l = e.lengths.clone();
        l.sort_unstable();
        let med = if l.is_empty() { 0 } else { l[l.len() / 2] };
        println!(
            "| {} | {} | {} | {} | {:.3} | {} | {:.3} |",
            e.name,
            e.runs,
            med,
            e.in_cds,
            e.in_cds_frame as f64 / e.in_cds.max(1) as f64,
            e.model_coding,
            e.model_coding_frame as f64 / e.model_coding.max(1) as f64
        );
        tr += e.runs;
        tc += e.in_cds;
        tcf += e.in_cds_frame;
        tm += e.model_coding;
        tmf += e.model_coding_frame;
        all_len.extend_from_slice(&e.lengths);
    }
    all_len.sort_unstable();
    let med = if all_len.is_empty() { 0 } else { all_len[all_len.len() / 2] };
    let short = all_len.iter().filter(|&&v| v <= 3).count();
    println!(
        "| **pooled** | **{}** | **{}** | **{}** | **{:.3}** | **{}** | **{:.3}** |",
        tr,
        med,
        tc,
        tcf as f64 / tc.max(1) as f64,
        tm,
        tmf as f64 / tm.max(1) as f64
    );
    println!();
    println!(
        "{:.1}% of all gap runs are three bases or shorter, so a rate near one in three \
         is what chance gives for runs whose placement is unconstrained.",
        100.0 * short as f64 / all_len.len().max(1) as f64
    );
}

fn cmd_states() {
    println!("# The state space");
    println!();
    println!("| index | region | codon position of x | codon position of y | frame offset | alignment state |");
    println!("|---|---|---|---|---|---|");
    for s in 0..states::NSTATE {
        let r = states::region_of(s);
        let a = states::align_of(s);
        println!(
            "| {} | {} | {} | {} | {} | {} |",
            s,
            if r == states::INTERGENIC { "intergenic".to_string() } else { format!("coding {}", r) },
            states::frame_x(r).map(|v| (v + 1).to_string()).unwrap_or_else(|| "-".into()),
            states::frame_y(r).map(|v| (v + 1).to_string()).unwrap_or_else(|| "-".into()),
            states::delta(r).map(|v| v.to_string()).unwrap_or_else(|| "-".into()),
            ["M", "X", "Y"][a]
        );
    }
    for (label, psi) in [("psi = 0 (indels a multiple of three)", 0.0), ("psi = 0.25 (frameshifts allowed)", 0.25)] {
        let mut p = Params::default();
        p.psi = psi;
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
        println!();
        println!(
            "{}: {} of {} states reachable, {} transitions.",
            label,
            reach.iter().filter(|&&v| v).count(),
            states::NSTATE,
            tr.edges.len()
        );
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("help");
    let num = |k: usize, d: usize| -> usize {
        args.get(k).and_then(|v| v.parse().ok()).unwrap_or(d)
    };
    match cmd {
        "validate" => cmd_validate(),
        "frameshift" => cmd_frameshift(num(2, 1500), num(3, 4)),
        "ablate" => cmd_ablate(num(2, 1200), num(3, 2), args.iter().any(|a| a == "--genes")),
        "states" => cmd_states(),
        "orient" => {
            let set = args.get(2).expect("set.fa");
            let refname = args.get(3).expect("reference name");
            cmd_orient(set, refname, &args[4..].to_vec())
        }
        "annot" => cmd_annot(args.get(2).expect("ann.gbk")),
        "accuracy" => cmd_accuracy(num(2, 3000), num(3, 3), args.iter().any(|a| a == "--genes")),
        "train" => cmd_train(num(2, 3000), num(3, 3), num(4, 12), args.iter().any(|a| a == "--frameshift")),
        "bench" => {
            let bpos = args.iter().position(|a| a == "--budget");
            let budget = bpos
                .and_then(|k| args.get(k + 1))
                .and_then(|v| v.parse().ok())
                .unwrap_or(64usize);
            let sizes: Vec<usize> = args[2..]
                .iter()
                .enumerate()
                .filter(|(k, _)| bpos.map_or(true, |b| k + 2 != b + 1))
                .filter_map(|(_, v)| v.parse().ok())
                .collect();
            let sizes = if sizes.is_empty() { vec![1000, 2000, 4000] } else { sizes };
            cmd_bench(&sizes, budget, args.iter().any(|a| a == "--frameshift"))
        }
        "band" => cmd_band(num(2, 4000), &[32, 64, 128, 256, 512]),
        "real" => {
            let set = args.get(2).expect("set.fa");
            let gbk = args.get(3).expect("ann.gbk");
            let refname = args.get(4).expect("reference name");
            let iters: usize = args.get(5).and_then(|v| v.parse().ok()).unwrap_or(4);
            let others: Vec<String> = args[6..].to_vec();
            cmd_real(set, gbk, refname, &others, iters)
        }
        _ => {
            eprintln!("subcommands: validate states accuracy ablate frameshift train bench band real orient annot");
        }
    }
    let _ = AMBIG;
}
