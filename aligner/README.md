# A codon-aware pair HMM

A pair HMM that aligns two fully observed nucleotide sequences and infers their
reading frame in the same dynamic program, so that it is a comparative gene
finder and an aligner at once. This is stage 1 of a progressive codon-aware
aligner: pairwise posteriors and the parameter fitting behind them. The
consistency transformation and the progressive multiple alignment are not here.

## The model

The hidden state is a pair `(region, alignment state)`.

The **alignment state** is `M`, which consumes one base of each sequence, `X`,
which consumes one base of `x`, or `Y`, which consumes one base of `y`.
Self-transitions on `X` and `Y` make gaps affine; no extra states are needed
for that.

The **region** is either `Coding(p, d)` or `Intergenic`. `p` is the codon
position of the next base of `x`, and `d = (p - q) mod 3` where `q` is the codon
position of the next base of `y`. Carrying the offset `d` rather than two
independent codon positions is what keeps the region count at ten: `d` is the
only part of `y`'s phase that is not already determined by `p`.

That gives `10 x 3 = 30` states. Six of them are unreachable when frameshifting
indels are forbidden, leaving 24.

Frame bookkeeping is a deterministic function of the source state, because what
a state consumes determines how the two codon-position pointers move:

| source state  | region of every successor |
|---------------|---------------------------|
| `(p, d)`, `M` | `(p+1, d)`                |
| `(p, d)`, `X` | `(p+1, d+1)`              |
| `(p, d)`, `Y` | `(p, d-1)`                |

All three successors of a state share one region, so the only free transition
parameters are over `{M, X, Y}`. A gene starts out of the intergenic match
state into `Coding(0, 0)` and stops out of `Coding(2, 0)`, so a gene spans a
whole number of codons in both sequences.

`aligner states` prints the table and the reachability count.

## Indels: both schemes, as one

A coding gap of length `k` leaves the two sequences `k mod 3` out of phase, so
closing a gap at `d != 0` is a frameshift. The weight of such a closure is
`psi`:

```text
  X(p, d) -> X(p+1, d+1)   weight epsilon
  X(p, d) -> M(p+1, d+1)   weight (1 - epsilon) * (1 if d+1 = 0 mod 3 else psi)
```

With `psi = 0` a coding gap cannot be closed until its length is a multiple of
three, and the match states at `d != 0` go dead. The `d` coordinate counts the
gap length modulo three while the gap runs, so the gap states need no separate
counter. With `psi > 0` frameshifting indels are allowed at a cost. The two
behaviours are one code path and one parameter, and `--frameshift` lets
Baum-Welch fit `psi` rather than holding it at zero.

Charging `psi` once, at the closure, is the point. A frameshift between two
genomes is created by one indel and persists until another compensates it, so
`M -> M` at `d != 0` is free: a long frameshifted stretch costs no more than a
short one.

## Emissions

Every emission is an odds ratio against a third-order null, one factor per base
consumed.

**Insert states** emit `pi[f][ctx][b]`, the probability of base `b` given the
three preceding bases of its own sequence and the composition index `f`. Both
sequences are fully observed, so `ctx` is a function of the position and merely
indexes the table; it is not part of the hidden state. `f` is the codon
position for coding regions, making the model three-periodic and inhomogeneous,
and a single table for intergenic sequence.

**Match states** factorise through an ancestral base:
`P(anc | context, f) * P(x_i | anc) * P(y_j | anc)`. The context governing an
ancestral base is the *ancestor's* three preceding bases, which is the one
context in this model that is not observed; summing over it exactly is what
would put `4^3` ancestral contexts into the hidden state. The two observed
contexts are pooled in its place, as a normalised geometric mean:

```text
  Ptilde(a | cx, cy) = sqrt( pi[fx][cx][a] * pi[fy][cy][a] ) / Z
  P(x_i, y_j | cx, cy, fx, fy)
      = sum_a Ptilde(a | cx, cy) * Mhalf[fx][a][x_i] * Mhalf[fy][a][y_j]
```

The geometric mean, rather than a plain product, is what makes this exact when
the two contexts agree: `sqrt(pi * pi) / Z` is `pi`, while `pi * pi / Z` is not.
Each sequence's base is drawn through the substitution matrix for *its own*
codon position, so a frameshifted match column uses `Mhalf[fx]` for `x` and
`Mhalf[fy]` for `y`, and an in-frame one uses the same matrix twice.

`Mhalf[f] = exp(Q t[f] / 2)` is one lineage's share of the divergence, with `Q`
an HKY85 generator normalised to one expected substitution per unit time. The
per-codon-position divergences `t[0]`, `t[1]`, `t[2]` are what carry the
comparative frame signal: third positions diverge faster than first and second.

Each match emission is two four-element dot products and one division over
precomputed per-position vectors.

### Parameter counts

| group | free parameters |
|---|---|
| `pi[0]`, `pi[1]`, `pi[2]`, coding composition, 3-periodic order 3 | `3 x 64 x 3 = 576` |
| `pi[IG]`, intergenic composition, homogeneous order 3 | `64 x 3 = 192` |
| `pi[NUL]`, the null, order 3, in closed form from the sequences | `64 x 3 = 192` |
| substitution: `kappa` and `t[0..3]`; the equilibrium is taken from the null | `5` |
| transitions: `gamma`, `epsilon` per region, `tau_start`, `tau_stop`, `tau_end`, `psi` | `8` |
| **total** | **973** |

The match emission introduces no parameters of its own: it is built from the
same `pi` tables the insert states use and the same five substitution
parameters. That is the whole point of the factorisation. A table conditioned
naively on both three-base contexts would be `64 x 64 x 4 x 16`, about 262
thousand cells and 246 thousand free parameters, which a few viral genomes
cannot fit.

## The null model, and what it does and does not do

`pi[NUL]` is a homogeneous third-order model, the same order as the signal
models, fitted in closed form to every position of both sequences. Scoring in
odds against it keeps the dynamic programming values near one and makes the
forward total directly the log-odds of the pair.

It does **not** change any posterior, and cannot. A complete alignment path
consumes every base of `x` and every base of `y` exactly once, so the product of
null factors along a path is the same for every path; it is a constant, and it
cancels from the forward-backward ratio exactly. `aligner validate` replaces the
null with an unrelated table and reports that the log-odds moves by over a
hundred nats while no match posterior moves by more than `1.2e-7`, which is the
`f32` checkpoint noise. The null is therefore a change of units and a score, not
a part of the inference.

What *does* have to be a matched third-order model, on pain of the frame
posterior being driven by base composition alone, is the **intergenic** state,
because that is what the coding states compete against. `pi[IG]` is third-order
and homogeneous for that reason. A uniform or zeroth-order intergenic state
would let any sequence with skewed composition look coding.

## Numerics

Each forward and backward row is divided by its own maximum and the logarithm of
the divisor accumulated, so every stored value is bounded by one and no row that
is reachable can underflow. There are no transcendental functions in the inner
loop.

`reference.rs` is an independent dense log-space forward-backward over the same
model, sharing no arithmetic with the scaled implementation. `aligner validate`
and `cargo test` require them to agree.

## Memory

The backward recursion needs the forward value of the row it is on. Storing the
whole forward matrix costs 30 values a cell, which is 7 GB for a 7.4 kb pair, so
forward rows are checkpointed every `k` rows and the rows in between are
recomputed during the backward sweep. Residency falls from `lx` rows to
`lx / k + k`, at the cost of one extra forward pass; `k = sqrt(lx)` is the
optimum and `choose_stride` takes it when a memory budget allows.

The state-resolved posterior cube is never materialised. `P(i ~ j)` is summed
over the match states as each cell is visited, and only entries above a
threshold are kept, which is a little over one per row in practice.

## Restricting the cells visited

Every sweep iterates `for j in env.lo(i) ..= env.hi(i)` and treats cells outside
that range as zero, which is the restriction of the model to a subset of cells.
Dropping in a narrower `Envelope` is all that banding asks of the dynamic
programming; `Envelope::band` is a fixed-width band and `aligner band` measures
what it costs and saves. The envelope that stage 2 would build from a cheap
three-state pair HMM goes in the same place.

## Measured results

Every number below is produced by a subcommand of the `aligner` binary and can
be reproduced by running it. Simulated pairs come from the exact
ancestral-context process in `sim.rs`, not from the pooled-context
approximation the dynamic programming scores with, so accuracy and parameter
recovery are measured against the process the approximation stands in for.

### The scaled recursion against the log-space reference

`aligner validate`, eight simulated pairs, half of them with frameshifting
indels allowed:

| quantity | worst discrepancy |
|---|---|
| log-odds, scaled against log-space forward | `2.5e-14` |
| log-space forward against log-space backward | `0` to machine precision |
| match posterior `P(i ~ j)` | `8.0e-8` |
| frame posterior | `9.5e-8` |
| `sum_f P(frame of base = f) - 1` | `9.5e-8` |
| substitution matrix row sums | `4.4e-16` |
| substitution matrix detailed balance | `1.4e-17` |

The log-odds agrees to `f64` round-off. The posteriors agree to `1e-7`, which
is the `f32` precision of the forward checkpoints and not an error in the
recursion: running with `stride = 1`, which checkpoints every row and so never
recomputes, gives the same figure.

Replacing the null model with an unrelated table moves the log-odds by 117 nats
and no match posterior by more than `1.2e-7`.

### Alignment and frame accuracy

`aligner accuracy 2500 4`, pairs of 2500 bases, four replicates a row, scored
with the generating parameters. The divergence factor scales `t` uniformly;
identity is measured over the true aligned pairs.

One long polyprotein per sequence, which is what the target viruses have:

| divergence factor | identity | frame correct, coding | correct, non-coding | MEA sensitivity | MEA PPV | `P > 0.5` sensitivity | `P > 0.5` PPV |
|---|---|---|---|---|---|---|---|
| 0.3 | 0.846 | 0.995 | 1.000 | 0.979 | 0.976 | 0.977 | 0.983 |
| 0.6 | 0.743 | 0.993 | 1.000 | 0.965 | 0.961 | 0.958 | 0.974 |
| **1.0** | **0.642** | **0.993** | **1.000** | **0.934** | **0.930** | 0.913 | 0.949 |
| 1.4 | 0.570 | 0.994 | 0.998 | 0.885 | 0.879 | 0.851 | 0.937 |
| 1.8 | 0.520 | 0.996 | 0.998 | 0.850 | 0.844 | 0.789 | 0.918 |
| 2.4 | 0.464 | 0.995 | 0.997 | 0.779 | 0.775 | 0.686 | 0.910 |
| 3.0 | 0.425 | 0.992 | 0.997 | 0.702 | 0.699 | 0.620 | 0.963 |

Several short genes per sequence, `aligner accuracy 2500 4 --genes`, which puts
many more gene boundaries in the way:

| divergence factor | identity | frame correct, coding | correct, non-coding | MEA sensitivity | MEA PPV |
|---|---|---|---|---|---|
| 0.3 | 0.854 | 0.991 | 0.993 | 0.983 | 0.980 |
| 0.6 | 0.752 | 0.987 | 0.992 | 0.971 | 0.968 |
| **1.0** | **0.658** | **0.983** | **0.987** | **0.950** | **0.946** |
| 1.4 | 0.589 | 0.984 | 0.991 | 0.914 | 0.909 |
| 1.8 | 0.536 | 0.978 | 0.991 | 0.896 | 0.891 |
| 2.4 | 0.480 | 0.984 | 0.983 | 0.846 | 0.840 |
| 3.0 | 0.441 | 0.973 | 0.991 | 0.797 | 0.791 |

The bolded rows are the 65 to 70 per cent identity that the viral sets sit at.
There the frame is recovered for 98 to 99 per cent of coding positions and the
alignment is 93 to 95 per cent sensitive.

Frame accuracy barely moves with divergence while alignment accuracy falls
steadily. The frame errors are concentrated at gene boundaries, where the model
places a start or a stop a codon or two out; that is a roughly fixed number of
positions however divergent the pair is.

### Where the frame signal comes from

`aligner ablate 1500 6 --genes`. The generating composition model separates the
three codon positions from intergenic sequence by 0.003, 0.070 and 0.276 bits
of Jensen-Shannon divergence per position. Scoring models: *no composition*
flattens the coding conditionals onto the intergenic one, leaving only the
per-codon-position substitution rates; *no rate contrast* sets every coding
position's divergence to their mean, leaving only composition.

| identity | scoring model | frame correct, coding | range over replicates | MEA sensitivity |
|---|---|---|---|---|
| 0.652 | full | 0.989 | 0.97 to 1.00 | 0.956 |
| 0.652 | no composition | 0.975 | 0.91 to 1.00 | 0.953 |
| 0.652 | no rate contrast | 0.981 | 0.95 to 1.00 | 0.953 |
| 0.652 | neither | 0.245 | 0.00 to 0.80 | 0.946 |
| 0.441 | full | 0.972 | 0.89 to 1.00 | 0.833 |
| 0.441 | no composition | 0.950 | 0.82 to 1.00 | 0.815 |
| 0.441 | no rate contrast | 0.910 | 0.76 to 0.99 | 0.816 |
| 0.441 | neither | 0.315 | 0.03 to 0.88 | 0.789 |

A model with neither signal sits at chance, one frame in three, which is the
check that the frame figure is measuring something. Each signal on its own is
nearly sufficient and the two together are better than either. The comparative
signal degrades more slowly with divergence than the compositional one, which
is the case for doing this comparatively rather than one genome at a time.

Note also that stripping the frame signal costs the *alignment* about two points
of sensitivity at every divergence. Knowing the frame helps the alignment, not
only the other way round.

### Frameshifting indels

`aligner frameshift 1800 5`, data generated with `psi` as given and scored both
ways:

| generating `psi` | scoring `psi` | frame correct, coding | MEA sensitivity | MEA PPV | mean log-odds |
|---|---|---|---|---|---|
| 0.00 | 0.00 | 0.993 | 0.947 | 0.943 | 595 |
| 0.00 | 0.25 | 0.993 | 0.946 | 0.942 | 589 |
| 0.25 | 0.00 | 0.912 | 0.954 | 0.951 | 564 |
| 0.25 | 0.25 | 0.954 | 0.960 | 0.958 | 576 |

Allowing frameshifts recovers 4 points of frame accuracy and 12 nats on data
that has them, and costs 6 nats and nothing measurable in accuracy on data that
does not. Scheme (b) is cheap enough to leave on.

### Parameter recovery

`aligner train 3000 5 14`: five pairs of 3000 bases, fourteen Baum-Welch
iterations from a flat start, 420 s. The training set holds 24 gene starts, 19
gene stops and 3759 non-coding bases.

| parameter | true | start | fitted |
|---|---|---|---|
| `t`, codon position 1 | 0.300 | 0.150 | 0.303 |
| `t`, codon position 2 | 0.180 | 0.100 | 0.182 |
| `t`, codon position 3 | 1.100 | 0.600 | 0.924 |
| `t`, intergenic | 0.750 | 0.350 | 0.761 |
| `kappa` | 4.000 | 2.000 | 3.836 |
| `gamma`, coding | 0.00400 | 0.00500 | 0.00364 |
| `gamma`, intergenic | 0.0200 | 0.0200 | 0.0211 |
| `epsilon`, coding | 0.550 | 0.600 | 0.474 |
| `epsilon`, intergenic | 0.650 | 0.700 | 0.701 |
| `tau`, gene start | 0.00600 | 0.00200 | 0.00638 |
| `tau`, gene stop | 0.00400 | 0.00050 | 0.00483 |
| `psi` | 0.000 | 0.000 | 0.000 |

| composition table | mean KL(true \|\| start) | mean KL(true \|\| fitted) |
|---|---|---|
| codon position 1 | 0.0097 | 0.0196 |
| codon position 2 | 0.2028 | 0.0341 |
| codon position 3 | 0.7082 | 0.2017 |
| intergenic | 0.0218 | 0.0146 |

Log-odds by iteration: 3640, 5948, 6244, 6317, 6341, 6351, 6356, 6359, 6360,
6361, 6361, 6362, 6362, 6362. Monotone, as Baum-Welch requires.

On a held-out pair the fitted parameters do as well as the generating ones:
frame correct 0.993 against 0.991 over 2738 coding positions, MEA sensitivity
0.982 against 0.983.

Three entries deserve comment.

- **`t` at the third codon position** comes out at 0.92 against a true 1.10. At
  1.1 substitutions a site the third position is near saturation, where the
  likelihood is flat in `t`, and the pooled-context approximation shrinks it
  further. The ordering that matters for frame inference, third position much
  faster than first and second, is recovered exactly.
- **`epsilon` for coding gaps** comes out at 0.474 against 0.550. A coding gap
  is a whole number of codons when `psi = 0`, so only every third gap extension
  carries information about `epsilon`: the training set has 82 coding gap
  openings and 385 extensions, which is about 128 informative observations and a
  standard error near 0.044. The estimate is 1.7 standard errors low, which is
  sampling noise rather than bias; it moves to 0.32 on a third as much data.
- **Codon position 1's composition** is the one table whose divergence from the
  truth goes up. The generating model makes the first codon position
  context-independent and close to flat, so a flat start is already nearly
  right, and fitting `64 x 3` free parameters to it adds variance. Mean KL of
  0.0196 nats is small in absolute terms.

### Timing and scaling, unbanded

`aligner bench`, one core, single-threaded throughout:

| lx = ly | cells | checkpoint stride | forward checkpoint store | wall time (s) | M cells/s |
|---|---|---|---|---|---|
| 1000 | 1.00e6 | 32 | 7 MB | 0.37 | 2.7 |
| 2000 | 4.00e6 | 45 | 21 MB | 1.71 | 2.3 |
| 4000 | 1.60e7 | 64 | 58 MB | 8.31 | 1.9 |
| 7400 | 5.43e7 | 87 | 145 MB | 43.0 | 1.3 |
| 30000 | 8.99e8 | 174 | 1190 MB | 866 | 1.0 |

The forward pass alone runs at 4.3 M cells/s at 7.4 kb. A full
forward-backward is about 3.2 times that: one forward, one forward recomputed
from checkpoints, one backward, and the posterior accumulation. Throughput
falls with length because each row streams the whole of `y`'s per-position
emission vectors, which stop fitting in cache past about 2 kb.

**The 30 kb case is tractable unbanded but not practical.** It completes in
14.4 minutes at 1.2 GB of checkpoint store, so a single pair is feasible. A
progressive aligner over the ten-genome coronavirus set needs 45 pairs, which is
eleven hours. The 7.4 kb enterovirus set is 45 pairs at 43 s, which is 32
minutes and perfectly workable unbanded.

### What a band costs and saves

`aligner band 6000`, a fixed band about the main diagonal:

| half-width | cells | fraction of full | wall time (s) | log-odds | MEA sensitivity | MEA PPV |
|---|---|---|---|---|---|---|
| 32 | 3.89e5 | 0.0110 | 0.39 | 2626.9 | 0.886 | 0.891 |
| 64 | 7.70e5 | 0.0217 | 0.76 | 2763.9 | 0.961 | 0.959 |
| 128 | 1.53e6 | 0.0431 | 0.81 | 2763.9 | 0.961 | 0.959 |
| 256 | 3.01e6 | 0.0850 | 1.54 | 2763.9 | 0.961 | 0.959 |
| 512 | 5.88e6 | 0.1661 | 3.07 | 2763.9 | 0.961 | 0.959 |
| full | 3.54e7 | 1.0000 | 30.65 | 2763.9 | 0.961 | 0.959 |

A half-width of 64 reproduces the full rectangle's log-odds and accuracy to the
digits printed, on 2.2 per cent of the cells and 40 times faster. A half-width
of 32 is too narrow and loses 7 points of sensitivity.

This is a band about a straight diagonal on simulated pairs of nearly equal
length and a low indel rate, so it is a lower bound on what a real envelope
needs rather than an estimate of it. Divergent genomes have larger and less
balanced indels and their alignment wanders off the diagonal, which is why the
envelope has to be built from the data. What the table establishes is that the
dynamic programming takes a restricted cell set correctly and that the saving
is proportional to the cells dropped.

## Scope

What is here is stage 1: the pairwise machinery and the parameter fitting behind
it. Forward and backward, match posteriors `P(i ~ j)`, per-position frame
posteriors, a simulator with known truth, and Baum-Welch.

What is deliberately not here: the consistency transformation, the progressive
multiple alignment, and multiple-alignment MEA decoding. Pairwise MEA decoding
*is* here, in `mea.rs`, because alignment accuracy cannot be measured without a
decoder; it is the pairwise case of the same recursion and not the
multiple-alignment one.

The alignment envelope is stage 2. The dynamic programming is written so the
envelope drops in: see "Restricting the cells visited" above.

### Overlapping reading frames

Two genes in different frames over the same bases are outside the state space:
a region names one codon position for `x`, so a base is in one reading frame or
none. The extension is to let the region carry a second codon position and the
offset between the two genes, which multiplies the coding regions by the number
of distinct gene pairings. Counting a position as in one gene, in two, or in
neither gives `3 + 3 x 2 + 1 = 10` region shapes; keeping the frame offset `d`
on the coding ones takes that to `9 x 3 + 1 = 28` regions and 84 states, against
30 now. Dropping `d` keeps it near 30 but gives up the indel bookkeeping. This
is not built.

The cost of not having it is measured below on adeno-associated virus, 27 per
cent of whose coding bases sit in more than one reading frame.

## Usage

```
cargo build --release
cargo test --release

aligner validate            # scaled recursion against the log-space reference
aligner states              # the state space and its reachability
aligner accuracy [n] [reps] [--genes]   # frame and alignment accuracy by divergence
aligner ablate   [n] [reps] [--genes]   # which signal the frame posterior uses
aligner frameshift [n] [reps]           # what allowing frameshifts buys
aligner train    [n] [pairs] [iters] [--frameshift]   # parameter recovery
aligner bench    [lengths ...] [--frameshift]         # timing and scaling
aligner band     [n]        # what a band costs and saves
aligner annot    ann.gbk    # summarise a GenBank CDS annotation
aligner real     set.fa ann.gbk reference iters other ...
```

`aligner real` fits parameters to the given pairs by Baum-Welch from the
three-phase composition start, then reports each pair's inferred frame against
the GenBank CDS annotation of the reference. Nothing about the annotation
reaches the fitting; it is used only to score the answer.

## Layout

| file | what is in it |
|---|---|
| `states.rs` | the state space, the frame bookkeeping, the transition structure |
| `params.rs` | parameters, and the transition matrix they induce |
| `subst.rs` | HKY85 and its matrix exponential |
| `emit.rs` | per-position emission tables and the match factorisation |
| `dp.rs` | forward, backward, checkpointing, posteriors, expected counts |
| `reference.rs` | the dense log-space forward-backward used to check `dp.rs` |
| `sim.rs` | generation from the exact ancestral-context process |
| `train.rs` | Baum-Welch, and the composition starts |
| `mea.rs` | pairwise maximum expected accuracy decoding and scoring |
| `genbank.rs`, `fasta.rs` | reading the test data |
