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
three, which is scheme (a) of the brief: the `d` coordinate is doing the work
the brief assigns to a length-mod-3 counter on the gap states, and the match
states at `d != 0` go dead. With `psi > 0` frameshifting indels are allowed at a
cost, which is scheme (b). Both are the same code path; `psi` is a parameter
and `--frameshift` lets Baum-Welch fit it.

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

**Match states** are the hard case, and the brief's factorisation needs one
correction. The brief gives the match emission as
`P(anc | ctx, f) * P(x_i | anc) * P(y_j | anc)` and argues that `ctx` is a
function of position because both sequences are observed. The second half of
that is true of the insert states but not of this one: the context that governs
an *ancestral* base is the *ancestor's* three preceding bases, and the ancestor
is not observed. Summing over it exactly is what would put `4^3` ancestral
contexts into the hidden state.

What is implemented instead pools the two observed contexts as a normalised
geometric mean:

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
null factors along a path is the same for every path; it is a constant that
cancels from the forward-backward ratio exactly. `aligner validate` replaces
the null with an unrelated table and reports that the log-odds moves by over a
hundred nats while no match posterior moves by more than `1.2e-7`, which is the
`f32` checkpoint noise. The brief's concern that "posteriors are meaningless
without it" lands instead on the **intergenic** state: that is the state the
coding states compete against, and it is a matched third-order model for exactly
the reason the brief gives. If it were uniform or zeroth-order, a frame
posterior could be driven by base composition alone.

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
