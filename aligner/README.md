# A codon-aware pair HMM

A pair HMM that aligns two fully observed nucleotide sequences and infers their
reading frame in the same dynamic program, so that it is a comparative gene
finder and an aligner at once. This is stage 1 of a progressive codon-aware
aligner: pairwise posteriors and the parameter fitting behind them. The
consistency transformation and the progressive multiple alignment are not here.

This is not `nextclade-align/`, the aligner the JBrowse plugin uses. That one
scores a fixed alignment with frame-aware gap penalties, which make an indel in
coding sequence *prefer* a codon boundary; this one carries the reading frame in
its state space, so with frameshifts forbidden an indel inside a gene *is* a
whole number of codons on every path of the model. Nothing else in the
repository depends on this crate.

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

## Indels and frameshifts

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
| transitions: `gamma` and `epsilon` per region, `tau_start`, `tau_stop`, `tau_end`, `psi` | `8` |
| **total** | **973** |

Of the 973, `pi[NUL]` is estimated in closed form rather than by EM, `tau_end`
is held fixed because one pair provides one observation of it, and `psi` is held
at zero unless `--frameshift` is given, which leaves 779 that Baum-Welch moves.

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
null with an unrelated table and reports that the log-odds moves by 117 nats
while the match posteriors move by `1.2e-7`, which is the `f32` checkpoint
noise, and by exactly zero with `f64` checkpoints. The null is a change of units
and a score, not a part of the inference.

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
whole forward matrix costs 30 values a cell: 7 GB for a 7.4 kb pair and 108 GB
for a 30 kb pair, so for anything at genome scale it is the forward matrix
itself, not the posterior, that decides whether the thing runs. Forward rows are
therefore checkpointed every `k` rows and the rows between checkpoints are
recomputed during the backward sweep, which is Grice, Hughey and Speck's scheme
and the same one `doc/memory.md` describes for this repository's checkpointed
Inside fill. Residency falls from `lx` rows to `lx / k + k`, at the cost of one
extra forward pass, and `k = sqrt(lx)` minimises it.

`choose_stride` takes `k = sqrt(lx)` unless the budget is large enough to hold
every row, in which case it takes `k = 1` and recomputes nothing. The second
operating point is the analogue of `xrate -wi`, and like that switch it is worth
having mostly to check that the answer does not depend on it. Measured at 4000 x 4000 with one binary, `k = 1` costs 1832 MB and 9.0 to 10.0
s against `k = 64` at 58 MB and 11.1 to 13.5 s: about a quarter of the time for
twenty-one times the memory. A quarter rather than the third that one of three
passes would suggest, because the four thousand per-row allocations eat into it;
holding the checkpoints in one contiguous block would recover the rest and has
not been done, since the pairs where `k = 1` fits in memory at all are the small
ones that are already fast. `sqrt(lx)` is the default for that reason.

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

| quantity | `Store = f32` | `Store = f64` |
|---|---|---|
| log-odds, scaled against log-space forward | `2.5e-14` | `2.5e-14` |
| log-space forward against log-space backward | `0` to machine precision | same |
| match posterior `P(i ~ j)` | `8.0e-8` | `3.0e-8` |
| frame posterior | `9.5e-8` | `3.0e-8` |
| `sum_f P(frame of base = f) - 1` | `9.5e-8` | `3.9e-8` |
| null model replaced: change in match posteriors | `1.2e-7` | **exactly `0`** |
| substitution matrix row sums | `4.4e-16` | same |
| substitution matrix detailed balance | `1.4e-17` | same |

The log-odds agrees to `f64` round-off either way: the forward total is computed
in `f64` and never touches a checkpoint.

The two posterior columns separate two different things. `Store` is the type of
the forward checkpoints, one line at the top of `dp.rs`; the residual `3.0e-8`
that remains with `Store = f64` is the `f32` of the *output* arrays, which hold
the sparse posterior list and the frame tracks, and the extra `5e-8` under
`Store = f32` is the checkpoints themselves. Neither matters for a posterior
that is thresholded at `0.01`, and `f32` checkpoints halve the residency, so
`f32` is the default.

The null-model row is the sharp version of the claim that the null cancels: with
`f64` checkpoints, substituting an unrelated null table changes the log-odds by
117 nats and every match posterior by exactly zero, bit for bit.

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

`aligner bench --budget 64`, one core, single-threaded throughout, with
`k = sqrt(lx)` checkpointing. Wall times are the range over the repeats
measured; this machine varies by about 20 per cent between runs, so the ratios
between rows are firmer than the absolute seconds.

| lx = ly | cells | checkpoint stride | forward checkpoint store | wall time (s) | M cells/s |
|---|---|---|---|---|---|
| 1000 | 1.00e6 | 32 | 7 MB | 0.49 to 0.73 | 1.4 to 2.0 |
| 2000 | 4.00e6 | 45 | 21 MB | 2.43 to 2.55 | 1.6 to 1.7 |
| 4000 | 1.60e7 | 64 | 58 MB | 11.8 to 13.3 | 1.2 to 1.4 |
| 7400 | 5.48e7 | 87 | 147 MB | 50.3 to 50.9 | 1.1 |
| 30000 | 9.00e8 | 174 | 1191 MB | 866 to 897 | 1.0 |

The forward pass alone runs at 3.7 to 5.0 M cells/s; at 30 kb it is 246 s of the
897. A full forward-backward is about 3.3 times a forward pass: one forward, one
forward recomputed from checkpoints, one backward, and the posterior
accumulation. Throughput falls with length because each row streams the whole of
`y`'s per-position emission vectors, which stop fitting in cache past about
2 kb.

The sparse posterior output stays small: 1.15 entries a row above `0.01` at
30 kb, 34383 entries in all, which is why the state-resolved cube never has to
exist.

**The 30 kb case is tractable unbanded but not practical.** It completes in about
15 minutes at 1.2 GB of checkpoint store, so one pair is feasible. A progressive
aligner over a ten-genome betacoronavirus set needs 45 pairs, which is eleven
hours single-threaded. The 7.4 kb enterovirus set is 45 pairs at 50 s, which is
38 minutes and perfectly workable unbanded. Scaling from 7400 to 30000 is a
factor of 16.4 in cells and 17.6 in time, so the quadratic term dominates and
nothing worse than quadratic is hiding in it.

### What a band costs and saves

`aligner band 6000`, a fixed band about the main diagonal:

| half-width | cells | fraction of full | wall time (s) | log-odds | MEA sensitivity | MEA PPV |
|---|---|---|---|---|---|---|
| 32 | 3.89e5 | 0.0110 | 0.30 | 2626.9 | 0.886 | 0.891 |
| 64 | 7.70e5 | 0.0217 | 0.47 | 2763.9 | 0.961 | 0.959 |
| 128 | 1.53e6 | 0.0431 | 0.77 | 2763.9 | 0.961 | 0.959 |
| 256 | 3.01e6 | 0.0850 | 1.41 | 2763.9 | 0.961 | 0.959 |
| 512 | 5.88e6 | 0.1661 | 3.43 | 2763.9 | 0.961 | 0.959 |
| full | 3.54e7 | 1.0000 | 31.95 | 2763.9 | 0.961 | 0.959 |

A half-width of 64 reproduces the full rectangle's log-odds and accuracy to the
digits printed, on 2.2 per cent of the cells and 68 times faster. The speed-up
exceeds the cell ratio because a narrow band also keeps the emission vectors in
cache. A half-width of 32 is too narrow and loses 7 points of sensitivity.

This is a band about a straight diagonal on simulated pairs of nearly equal
length and a low indel rate, so it is a lower bound on what a real envelope
needs rather than an estimate of it. Divergent genomes have larger and less
balanced indels and their alignment wanders off the diagonal, which is why the
envelope has to be built from the data. What the table establishes is that the
dynamic programming takes a restricted cell set correctly and that the saving is
at least proportional to the cells dropped.

### Real data

`aligner real` fits parameters to the given pairs by Baum-Welch, starting from
the three-phase composition of the sequences themselves, then scores the
inferred frame against the reference's GenBank CDS annotation. Nothing about
the annotation reaches the fitting: it is used only to mark the answer.

**Enterovirus**, `data/viral/sets/enterovirus.fa` against poliovirus 1
(NC_002058, one forward CDS at 743..7372 covering 89 per cent of the genome).
Three pairs, nine iterations, 1388 s; log-odds 4949 to 6725, with the last three
iterations adding 6.7, 1.9 and 0.5 nats. Fitted divergence: codon positions
0.425, 0.270, 1.213, intergenic 0.330, `kappa` 1.81, coding gap open 0.0033 and
extend 0.935.

| pair | identity | log-odds | reference aligned | CDS positions | frame correct | non-CDS positions | called non-coding |
|---|---|---|---|---|---|---|---|
| vs coxsackievirus-B3 | 0.635 | 2682 | 0.935 | 6630 | 0.999 | 810 | 0.985 |
| vs enterovirus-A | 0.607 | 2308 | 0.926 | 6630 | 0.995 | 810 | 0.996 |
| vs rhinovirus-89 | 0.582 | 1736 | 0.886 | 6630 | 0.999 | 810 | 0.830 |

| pair | called coding from | to | annotated from | to | coding recall | coding precision | mean confidence |
|---|---|---|---|---|---|---|---|
| coxsackievirus-B3 | 731 | 7363 | 743 | 7372 | 0.999 | 0.998 | 0.998 |
| enterovirus-A | 740 | 7342 | 743 | 7372 | 0.995 | 1.000 | 0.999 |
| rhinovirus-89 | 605 | 7363 | 743 | 7372 | 0.999 | 0.980 | 0.999 |

```text
position  728
called    ...123123123123123123123123123123123123123123
annotated ...............123123123123123123123123123123
```

The polyprotein's reading frame is recovered for 99.5 to 99.9 per cent of its
6630 coding positions, the start is placed within 12 bases of the annotated one
and the stop within 9, and the mean posterior behind each frame call is 0.998.
The absolute phase is right, not merely the periodicity. That is worth a caveat:
rotating the three coding composition tables and shifting the gene boundary by
one base is a competing optimum of the same likelihood, so the absolute labelling
is fixed only by where the gene boundary falls, which is why the "up to a
constant offset" column exists. On this data the two agree.

**Dependoparvovirus**, against AAV-2 (NC_001401, nine forward CDS features; 27
per cent of its coding bases lie in more than one reading frame). Three pairs,
nine iterations, 539 s; log-odds 6337 to 8500.

| pair | identity | log-odds | reference aligned | CDS positions | frame correct | non-CDS positions | called non-coding |
|---|---|---|---|---|---|---|---|
| vs aav-7 | 0.823 | 3582 | 0.976 | 4074 | 0.919 | 605 | 0.729 |
| vs aav-8 | 0.821 | 3318 | 0.915 | 4074 | 0.981 | 605 | 0.876 |
| vs bovine-aav | 0.711 | 1622 | 0.807 | 4074 | 0.963 | 605 | 1.000 |

| pair | called coding from | to | annotated from | to | coding recall | coding precision | mean confidence |
|---|---|---|---|---|---|---|---|
| aav-7 | 76 | 4557 | 321 | 4410 | 0.993 | 0.961 | 0.886 |
| aav-8 | 72 | 4407 | 321 | 4410 | 0.991 | 0.982 | 0.975 |
| bovine-aav | 327 | 4407 | 321 | 4410 | 0.963 | 1.000 | 0.986 |

AAV is the harder case and shows where the single-frame state space runs out.
Frame accuracy is 0.92 to 0.98 against enterovirus's 0.999, mean confidence
falls to 0.886 on the aav-7 pair, and around the first annotated start the model
declines to commit to a frame at all:

```text
position  306
called    aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa
annotated ...............123123123123123123123123123123
```

Lower case there means every call carries less than half the posterior. Two
genes in different frames over the same bases cannot both be represented, so the
posterior spreads rather than choosing, which is the honest behaviour and the
measured cost of leaving overlapping reading frames out.

### Relative orientation

The state space has no minus strand, so a sequence given reverse complemented is
handled by scoring both ways and taking the better. `aligner orient`, on
dependoparvovirus with untrained parameters:

| pair | log-odds as given | log-odds reverse complemented | difference |
|---|---|---|---|
| aav-2 vs aav-7 | 2741 | 0 | +2741 |
| aav-2 vs bovine-aav | 1182 | -110 | +1292 |
| aav-2 vs avian-aav | 1212 | -128 | +1340 |

The margin is over a thousand nats in every case, so orientation is not a close
call. Note also that the wrong orientation scores near zero rather than strongly
negative: with no homology to find, the best the model can do is call everything
an insertion, whose odds against the null are about one. The log-odds is
calibrated so that "unrelated" is zero.

### Indels in frame

This is what the hidden frame state is for. A gap run is a maximal run of
reference positions with no partner, or the other sequence's bases falling
between two consecutive aligned reference positions; "in frame" means its length
is a multiple of three. Runs at either end of the reference are truncation and
are left out.

| set | gap runs | median length | runs in annotated CDS | of those in frame |
|---|---|---|---|---|
| enterovirus | 157 | 6 | 92 | **1.000** |
| dependoparvovirus | 156 | 5 | 95 | **0.863** |

Restricted to runs the model itself places inside a gene, which is where the
state space constrains them, the figures are 93 runs at 1.000 and 87 at 0.943.

For comparison, `data/viral/alignments/README.md` measures the same quantity on
the precomputed Nextclade alignments of these sets, where frame awareness is a
gap penalty rather than a state: supplying the CDS annotation moves in-frame
in-CDS gap runs from 26.2 to 31.8 per cent on enterovirus and from 32.1 to 35.7
per cent on dependoparvovirus, against a chance rate near one in three because
roughly 36 to 42 per cent of gap runs are three bases or shorter.

| set | penalty-based, no annotation | penalty-based, with annotation | this model |
|---|---|---|---|
| enterovirus | 26.2% | 31.8% | **100.0%** |
| dependoparvovirus | 32.1% | 35.7% | **86.3%** |

Two things qualify this.

**The guarantee is on paths, not on the decoded alignment.** With `psi = 0` no
path of the model closes a coding gap off phase, so every in-gene gap run is a
whole number of codons by construction; `cargo test` asserts that on the
generating process. Maximum expected accuracy decoding does not follow a path —
it maximises a sum of marginals — so it can still place an out-of-frame gap. The
94.3 per cent on dependoparvovirus, against the 100 per cent a path would give,
is the size of that effect. Viterbi decoding would close the gap and is not
implemented.

**The two selections differ.** The 1.000 and 0.863 are against the *annotated*
CDS; a run the model places in a region it calls non-coding is unconstrained and
still counted there. On dependoparvovirus the model's coding calls and the
annotation disagree enough for that to cost 14 points, which is the same
overlapping-reading-frame problem as above rather than a separate one.

## Relation to DoubleScan

The closest published precedent is Meyer and Durbin, "Comparative ab initio
prediction of gene structures using pair HMMs", *Bioinformatics* 18(10):1309-18,
2002 (PMID 12376375), implemented as DOUBLESCAN. That is a pair HMM over two
un-annotated homologous DNA sequences which predicts both gene structures and
the alignment at once, which is the architecture here. Only the abstract is
reachable from this container; the full text is not open access, so what follows
compares guarantees and scope rather than internals.

Three differences matter.

**No introns.** DOUBLESCAN models eukaryotic gene structure, including introns
and the exon-fusion and exon-splitting events that distinguish two orthologues'
exon boundaries. Viral genomes have no introns, so this model has none, and the
coding region is one run of codon positions rather than a set of exons.

**Frame is positional, not an exon label.** DOUBLESCAN's state space carries
exon, intron and intergenic together with phase. Here the region coordinate is
`(codon position of x, offset to y)`, and the offset is what the indel
constraint is built out of: a coding gap cannot close until the offset returns
to zero, so an in-gene indel is a whole number of codons by construction rather
than by a penalty that prefers one. That is the property the measurements above
and below are about.

**Decoding and memory.** DOUBLESCAN reports two algorithms: Viterbi in a linear
memory implementation, and a heuristic called the stepping stone whose memory
*and* time are both linear in sequence length. This crate does neither. Stage 1
is unbanded, quadratic in time, and linear-ish in memory by checkpointing, which
is the Grice-Hughey-Speck scheme that `doc/memory.md` already uses for this
repository's Inside fill. Nothing here is a reinvention of the stepping stone.

For stage 2 the choice between a posterior-thresholded envelope and a
stepping-stone-style corridor is open, and the `Envelope` abstraction hosts
either: both reduce to a per-row range of `j`. A posterior envelope from a cheap
three-state pair HMM has the advantage that its width is set by a probability
threshold, so the approximation it makes is the one being measured; a corridor
chained through anchors has the advantage of linear time without a first pass.
This crate commits to neither and measures what any restriction buys.

**Divergence.** DOUBLESCAN was validated on 80 pairs of orthologous mouse and
human sequences. Mouse-human orthologous coding exons sit near 85 per cent
nucleotide identity. The corpus here is 63 to 83 per cent identity across a
viral genus, 63 to 68 per cent for the enterovirus set, so this is a more
diverged test than that one and the two accuracy figures are not comparable
without saying so.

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

The cost of not having it is measured above on adeno-associated virus, 27 per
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
aligner bench    [lengths ...] [--budget MB] [--frameshift]   # timing and scaling
aligner band     [n]        # what a band costs and saves
aligner orient   set.fa reference other ...   # relative orientation from the score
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
