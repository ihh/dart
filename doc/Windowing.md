# Windowing long alignments

The [JBrowse plugin](../jbrowse/packages/plugin-xrate/README.md) runs `xrate`
on long alignments by cutting them into overlapping *windows*: window *k*
covers columns [*kS*, *kS* + *W*) with step *S* = *W* − *O*, and the middle
part of each window, its *core*, is the part whose results are kept
(`jbrowse/packages/plugin-xrate/src/core/windows.ts`, and the
["Windows" section](../jbrowse/DESIGN.md#windows) of the plugin's design
notes). Every core column therefore has at least *O*/2 columns of context on
each side, and cores tile the alignment.

This is an approximation. A window's core sees only part of the alignment, so
a posterior probability or an annotation computed in a window can differ from
the one the whole alignment would have given. This page works out when it
cannot, or when the difference is below a stated tolerance:

- [Where the error comes from](#where-the-error-comes-from) in a phylo-HMM,
  and the overlap that a tolerance implies;
- [why phylo-SCFGs are different](#banded-phylo-scfgs), and what `xrate`'s
  band (`-l`) does and does not guarantee;
- [the measurements](#measurements), on simulated alignments, of how fast the
  boundary effect really dies away;
- [a classification](#which-situations-are-safe) of this repository's
  grammars;
- [what the plugin should do](#what-plugin-xrate-should-do) with all this;
- and [what is proved, measured or guessed](#proved-measured-conjectured).

The short answer is that window-safety can be decided from the grammar, and
[`tests/tools/window-overlap.pl`](../tests/tools/window-overlap.pl) decides it.
A grammar whose every production emits one column, or one fixed group of
columns, needs an overlap of 2 ln(1/ε)/ln(1/λ₂), where λ₂ is the second
eigenvalue of its column-to-column transition matrix; with one emitting state
that is zero, and no overlap is needed at all. A grammar with base pairs needs
`xrate`'s band `-l` *L*, and then an overlap of a few times *L* — provably at
least *L*, and 2*L* to 4*L* by measurement. Without a band it cannot be
windowed safely at all. The one place the plugin gets this wrong today is that
it uses an overlap of exactly *L* for its structure analyses, where
[the measurements](#banded-pfold) say that individual base-pair probabilities
can then be wrong by up to 0.56.

Throughout, *d* is the distance in columns from a column to the nearer edge of
its window, so that *d* ≥ *O*/2 for a core column, and ε is the tolerance
asked of a posterior probability.

## Where the error comes from

### One boundary at a time

Take a phylo-HMM: a grammar whose every emitting state emits one column, so
that the hidden state *y*(1) … *y*(*N*) is a Markov chain with
transition matrix *T* and start distribution π, and column *i* contributes the
likelihood *e*(*i*, *k*) = P(column *i* | *y*(*i*) = *k*),
which Felsenstein pruning computes from state *k*'s chain and the tree. The
quantity the plugin shows is the posterior

&nbsp;&nbsp;P(*y*(*i*) = *k* | the whole alignment) ∝
*F*(*i*, *k*) *B*(*i*, *k*),

with *F* the forward and *B* the backward message. Write
*f*(*i*) for the normalized forward message,
*f*(*i*, *k*) = P(*y*(*i*) = *k* | columns 1 … *i*); it obeys

&nbsp;&nbsp;*f*(*i*) ∝ (*f*(*i*−1) *T*) ∘ *e*(*i*),

a matrix multiplication, a componentwise multiplication and a normalization.

Running the grammar on the window [*a*, *b*) instead changes exactly two
things: the forward recursion is started at column *a* from π rather than from
the true *f*(*a*), and the backward recursion is started at column
*b* − 1 from the grammar's end rule rather than from the true
*B*(*b*−1). **The whole of the windowing error is the difference
between two messages that start differently at the window edge and are then
propagated through the same columns.** Nothing else about the window matters —
in particular the length model (`pEnd`, `pCont`) contributes a factor that is
the same for every state at every column, so it cancels in the normalization.
That is the same reason [the analysis grammars'](grammars.md#analysis-grammars)
posteriors do not depend on `pEnd`.

So the question is how fast two differently-started messages converge.

### The two rates

Measure distance between messages in the Hilbert projective metric,

&nbsp;&nbsp;*d*(*u*, *v*) = ln max over *k*, *l* of *u*(*k*)*v*(*l*) / *u*(*l*)*v*(*k*).

Two facts about it fit the recursion above exactly. Componentwise
multiplication by a positive vector — the emission step — is an *isometry*: it
does not change the Hilbert distance at all, so no amount of emission likelihood
makes two messages converge in this metric. Multiplication by a positive
matrix is a contraction, by Birkhoff's theorem, with coefficient

&nbsp;&nbsp;τ(*T*) = (1 − √φ) / (1 + √φ),&nbsp;&nbsp;
φ = min over *k*, *l*, *k*′, *l*′ of
*T*(*k*,*l*)*T*(*k*′,*l*′) / *T*(*k*′,*l*)*T*(*k*,*l*′),

which is 1, meaning no contraction is guaranteed, if *T* has a zero entry.
Since total variation distance is bounded by a constant times
the Hilbert distance, this gives the bound that holds **whatever the alignment
says**:

&nbsp;&nbsp;| P in the window − P in the whole alignment |
≤ *C* τ(*T*)^*d*,&nbsp;&nbsp;
*d*(ε) = ln(*C*/ε) / ln(1/τ(*T*)),

with *C* fixed by the messages at the window edge and not by *d*.

The second rate is the familiar mixing rate. If the columns between the edge
and *i* say nothing about the state — if *e*(*i*) is the same for every
state — then the normalization makes the recursion simply
*f*(*i*) = *f*(*i*−1)*T*, and the difference δ between the two messages is a
signed vector of total mass zero carried by
*T*^*d*. Mass-zero vectors are exactly the invariant subspace
complementary to the stationary distribution, so

&nbsp;&nbsp;| δ at column *i* | ≤ *C* |λ₂(*T*)|^*d*,
&nbsp;&nbsp;*d*(ε) = ln(*C*/ε) / ln(1/|λ₂|),

with λ₂ the second-largest eigenvalue modulus. Birkhoff's
coefficient always dominates the spectral gap, τ(*T*) ≥ |λ₂(*T*)|,
so the two are a bracket: λ₂^*d* is the exact rate for
uninformative columns and a lower bound on the worst case,
τ^*d* is an upper bound on it for any data at all.

Where real data falls between them is an empirical question, and
[the measurements](#measurements) answer it: in every case measured here the
error decayed *faster* than λ₂^*d*, by between 1.4× and
5× in the exponent.

### The transition matrix of the analysis grammars

All three phylo-HMMs in [`grammars/analyses/`](../grammars/analyses/) —
conservation-acceleration.eg, lineage-acceleration.eg and dnds-classes.eg —
use the same idiom: after each column the state is kept with probability
`stay`, or redrawn from the state frequencies *q* with probability
`jump` = 1 − `stay`. That is

&nbsp;&nbsp;*T* = `stay`·*I* + `jump`·**1** *q*ᵀ,

a rank-one perturbation of the identity, whose eigenvalues can be read off:

| | |
|---|---|
| λ₁ = 1 | left eigenvector *q*, since *q*·**1** = 1 |
| λ₂ = … = λ_K = `stay` | multiplicity *K* − 1 |

So for these grammars **the mixing rate is exactly `stay`**, whatever the
state frequencies and however many states there are, and

&nbsp;&nbsp;*d*(ε) = ln(1/ε) / ln(1/`stay`) ≈ ln(1/ε) / `jump`.

Two things follow that are worth stating separately.

- *q* is both the start distribution (`START → S`*k* has
  probability `pCont`·*q*(*k*)) and the stationary distribution
  (*qT* = `stay`·*q* + `jump`·*q* = *q*). The chain is therefore stationary,
  and a window starts its forward recursion from the correct *marginal*
  distribution of the state at its first column. A window is not biased; it
  has only lost the information in the columns outside it.
- Birkhoff's coefficient for this family works out at
  √φ = `jump`·√*q*(*k*)*q*(*l*) /
  √((`stay` + `jump` *q*(*k*))(`stay` + `jump` *q*(*l*))) for the
  two smallest frequencies, so
  τ ≈ 1 − 2·`jump`·*q*min/`stay`. The proved bound is thus worse
  than the spectral rate by roughly a factor 1/(2*q*min) — ten-fold
  for conservation-acceleration's rarest class — and says nothing at all
  (τ = 1) if any class frequency is trained to zero, which
  [EM does do](grammars.md#analysis-grammars) on short alignments.

[`tests/tools/window-overlap.pl`](../tests/tools/window-overlap.pl) computes
both numbers from a grammar file: it expands the macros with `xrate -x`,
classifies the grammar, reduces its productions to a transition matrix over
emitting states, and reports λ₂, τ and the overlap each implies.

```
$ tests/tools/window-overlap.pl --epsilon 0.01 grammars/analyses/conservation-acceleration.eg
states that emit: 5 (S1 S2 S3 S4 S5)
bifurcations from: none
pair emissions: no
regular (single-column emissions): windows are safe with enough overlap
second eigenvalue of the transition matrix: 0.980000
Birkhoff contraction coefficient: 0.997963
for a tolerance of 0.01 on a column's posterior:
  context needed each side: 228 columns (mixing rate), 2259 columns (worst case)
  plugin overlap (twice that, since a core column has overlap/2 of context):
    456 columns (mixing rate), 4518 columns (worst case)
```

The overlap is twice the context because the plugin puts each core boundary in
the middle of an overlap, so a core column is guaranteed only *O*/2 columns on
its weaker side.

## Banded phylo-SCFGs

A structure grammar is different in kind: a base pair can join two columns
however far apart, so a window can cut a pair in half, and no amount of
overlap helps. In practice `xrate` is run with `-l` *L*, which is what makes
its time and memory grow linearly with length rather than as the cube
([Performance](../jbrowse/DESIGN.md#performance)), and the plugin always
passes it. The band changes the picture completely, and it is worth being
precise about what it does.

### What the band does to the dynamic programme

`ECFG_envelope` (`src/ecfg/ecfgenv.h`) admits exactly these subsequences of a
sequence of *S* columns:

- every (*start*, *len*) with *len* ≤ *L*;
- every prefix (0, *len*);
- every suffix (*start*, *S* − *start*).

The bifurcation rules follow suit: a suffix splits into a left child of at most
*L* columns and a shorter suffix, and a prefix into a prefix and a right child
of at most *L* columns (`get_bif_in`). Three consequences:

1. **Every parse is a left-to-right chain of segments of at most *L* columns**,
   and all nesting happens inside a segment. The band turns a phylo-SCFG into
   something much closer to a hidden semi-Markov model whose emissions are
   whole structures.
2. **No pair spans more than about *L* columns.** A pair emission at (*i*, *j*)
   needs the inner subsequence (*i*+1, *j*−*i*−1) to be in the envelope too,
   and that one is neither a prefix nor a suffix, so *j* − *i* − 1 ≤ *L*. The
   long prefixes and suffixes in the envelope cannot be used as stems: they
   exist to carry the left-to-right chain, not to pair. (`xrate` refuses an
   input fold string that implies a longer pair: *"Fold envelope contains a
   basepair between columns 336 and 452, which implies a subseq of length 116,
   but maximum allowed subseq length is 100"*.)
3. For a grammar `xrate` recognizes as regular, `-l` is ignored and the
   envelope is built with an effective band of 0 — prefixes and suffixes only,
   which is the ordinary HMM recursion (`ECFG_auto_envelope`).

### What overlap ≥ *L* buys, and what it does not

*Inside* values are exact. The inside value of a state at a short subsequence
(*i*, *j*) depends only on subsequences inside [*i*, *j*], and those are all
short, so whether they are in the envelope is decided by their length alone,
the same in the window as in the whole alignment. If [*i*, *j*] lies inside the
window, its inside value is therefore identical. Overlap ≥ *L* is exactly what
makes every pair whose midpoint is in the core lie inside the window (the
plugin's `ownsSpan`), so with that overlap every structure the core is
responsible for is both representable and computed with the right inside
value. This is the argument the plugin already relies on, and it is sound.

*Outside* values are not. Because every parse is a chain of segments, the
outside value of a short subsequence (*i*, *j*) factorizes as

&nbsp;&nbsp;outside(*i*, *j*) = the sum over *p* ≤ *i*, *j* ≤ *q*, *q*−*p*+1 ≤ *L* of
α(*p*) · *c*(*p*, *q*; *i*, *j*) · β(*q*),

where α(*p*) is the total weight of all parses of the columns before
*p* as a chain of segments, β(*q*) the same for the columns after *q*,
and *c* the weight of the enclosing segment. (That is for a grammar with a
single top-level nonterminal, which Pfold, rfam and XDecoder all have; with
several, α and β are vectors and the extra bookkeeping is the phylo-HMM
argument above.) Splitting the total likelihood at any column *c* of the core
gives *Z* = the sum over *p* ≤ *c* ≤ *q* of α(*p*) *w*(*p*, *q*)
β(*q*) over the same range of *p* and *q*. So:

> **A window's core is exact as soon as its α and β agree with the whole
> alignment's up to one constant factor each, over the *L* consecutive
> positions that matter.** The constants cancel between the posterior's
> numerator and its denominator.

The window's α obeys the same renewal recursion

&nbsp;&nbsp;α(*p*) = the sum over *m* = 1 … *L* of α(*p*−*m*)·*w*(*p*−*m*, *p*−1)

as the whole alignment's does, once *p* is at least *L* past the window's edge;
the two differ only in the *L* values they start from. Two non-negative
solutions of one non-negative linear recursion have a ratio that converges
geometrically, so the error
*decays* beyond *L* but is not zero at *L*. The one case where it is exactly
zero is *L* = 1, where the recursion is a single term and the ratio is constant
from the first column.

In short: **overlap ≥ *L* is necessary and makes the inside exact; it does not
make the posteriors exact, and how much more is needed has to be measured.**
We have no closed form for the extra rate, which is the main gap in this
analysis.

With no band at all (`-l` omitted, or *L* ≥ the alignment length) the envelope
is complete, a pair can join the first column to the last, and no overlap
short of the whole alignment is safe. Unbanded phylo-SCFGs cannot be windowed.

## Measurements

### How they were made

[`tests/tools/window-error.pl`](../tests/tools/window-error.pl) measures the
difference directly. In `--mode edge` it cuts the alignment at several points
and runs the prefix and the suffix of each cut on their own, so that each run
has exactly one artificial boundary, and reports how much the results *d*
columns inside the piece differ from the whole-alignment results. In
`--mode windows` it reproduces the plugin's scheme end to end — the same
`planWindows`, the same per-column and per-pair ownership rules — and compares
the merged result with the whole-alignment one.

The alignments are simulated with `xrate --simulate` from the grammar being
measured, on the 12-taxon tree [`tests/data/tree12.nh`](../tests/data/tree12.nh)
(total branch length 1.75), the way
[`tests/tools/validate-analysis.pl`](../tests/tools/validate-analysis.pl) does;
the annotation then uses the grammars as they ship, without training. Every
number below was measured on this machine: 4 cores, no GPU, native build, one
core per `xrate` process.

### xrate's own numerical floor

Before anything can be measured, one artefact has to be subtracted. `xrate`
normalizes its posterior probabilities by a total likelihood computed in
integer log-probability units, and the rounding depends on how many columns
were summed. Two runs over different numbers of columns therefore differ by a
**constant factor in every posterior at every column**. On the
conservation-acceleration runs below that factor was between 0.984 and 1.010,
and it was constant to six decimal places over 18,000 columns:

| Run | median (piece / whole) | ratio at *d* = 1,000 | at 3,000 | at 17,990 |
|---|---|---|---|---|
| suffix from column 2,000 | 1.009870 | 1.009871 | 1.009866 | 1.009870 |
| suffix from column 8,000 | 0.984335 | 0.984336 | 0.984333 | 0.984335 |
| suffix from column 17,000 | 0.992511 | 0.992507 | 0.992515 | 0.992511 |

This is the same effect as the note in
[the grammar catalogue](grammars.md#analysis-grammars) that the wiggle values
are "accurate to about 0.1%", except that it reaches 1.6% here. Two things
follow. For the measurements, `window-error.pl --rescale` divides each piece's
posteriors by the median of their ratio to the whole-alignment run, which
removes the constant and leaves the part that varies along the alignment;
without it nothing below about 0.02 can be seen at all. For the
plugin, it means that **merged wiggle tracks can have steps of up to a percent
or so at core boundaries that have nothing to do with windowing**, because
neighbouring windows have different column counts. That is a presentation
problem in its own right (see [below](#what-plugin-xrate-should-do)).

After rescaling the floor is about 3e-4 on the mean error and
1e-5 on individual columns, set by the six significant figures
`xrate` writes wiggle values with.

### Phylo-HMMs: does the error decay at the predicted rate?

To test the formula rather than one grammar, conservation-acceleration.eg was
run in two modified forms in which the columns say *little* about the state —
class rates 0.5, 0.7, 1, 1.4, 2 instead of 0.1, 0.3, 1, 3, 10, on the 4-taxon
tree [`tests/data/tree4.nh`](../tests/data/tree4.nh) — so that the forward
message is carried mostly by the transition matrix, which is the regime the
spectral rate describes. 6,000 columns, five cut points, both sides of each.

| `stay` | predicted λ₂ | predicted decay length | measured rate per column | measured decay length |
|---|---|---|---|---|
| 0.98 | 0.98 | 49.5 columns | 0.962 – 0.973 | 26 – 36 columns |
| 0.90 | 0.90 | 9.5 columns | 0.857 – 0.894 | 6.5 – 8.9 columns |

(the ranges are over the three wiggle tracks `Conserved`, `Accelerated` and
`MeanRate`; the rate is the slope of a least-squares line through
log(mean error) against *d*, fitted over the range where the error is at least
ten times the floor.)

The decay is geometric, its length scales with 1/ln(1/`stay`) as predicted,
and it is 1.4 to 1.5 times *faster* than λ₂^*d* —
informative columns reset the message, and even weakly informative ones help.

With the grammars as they ship the columns are far more informative and the
effect is much stronger.

### Phylo-HMMs: the analysis grammars as they ship

The three analysis grammars were run whole and then cut, with the cuts spread
evenly along the alignment and both the prefix and the suffix of each cut run
on its own, so that each piece has exactly one artificial boundary. The table
gives the *reach* of the boundary effect: the largest distance *d* at which any
column, at any of the cuts, still differed from the whole-alignment result by
more than the tolerance. It is a maximum over a finite sample of boundaries,
not a bound.

Each grammar was run as it ships, without training, on an alignment
simulated from it with the parameters
[`validate-analysis.pl`](../tests/tools/validate-analysis.pl) uses (so
`stay` = 0.97 in the simulation against the grammars' 0.98 and 0.95).

| Grammar | Alignment | Boundaries | `stay` | λ₂ per column | Predicted context for ε = 0.01 | Measured reach, ε = 0.01 | ε = 0.001 |
|---|---|---|---|---|---|---|---|
| conservation-acceleration.eg | 20,000 columns, 12 taxa | 38 | 0.98 | 0.98 | 228 | **37** | 40 |
| lineage-acceleration.eg | 10,000 columns, 12 taxa, 24 states | 18 | 0.98 | 0.98 | 228 | **33** | 81 |
| dnds-classes.eg | 6,000 columns (2,000 codons), 12 taxa | 18 | 0.95 per codon | 0.983 | 269 | below the floor | below the floor |

The most likely class — the `#=GC` annotation row, which is what the CYK parse
gives and what the plugin draws as coloured segments — agrees with the
whole-alignment run even sooner:

| Grammar | Row | *d* = 0–11 | 12–19 | 20–29 | 30–49 | 50 and beyond |
|---|---|---|---|---|---|---|
| conservation-acceleration.eg | `RATE` | 6.6–13% | 5.3% | 3.4% | 0.8% | **none** |
| lineage-acceleration.eg | `CLASS` | 6.9–56% | 2.1% | none | none | **none** |
| dnds-classes.eg | `OMEGA` | 11–17% | 11% | 13% | 1.7% | **none** |

(the percentage of the columns at that distance whose label differs; 1,900 to
7,600 columns per cell in the right-hand columns.)

Three things to take from this.

- **The measured reach is five to seven times shorter than
  λ₂^*d* predicts.** With these grammars' class rates and
  a 12-taxon tree a column says a great deal about its class, and the error
  does not decay smoothly. Per cut, the error stays near its initial size for
  10 to 40 columns and then falls by four or five orders of magnitude within a
  few columns — a cliff, not a geometric decay. (At cut 8,000 of
  conservation-acceleration, for instance, the mean error over `Conserved` is
  0.71 at *d* = 0, 0.25 at *d* = 30, 1.1e-4 at *d* = 40 and
  below the floor beyond.) The natural reading is that the boundary garbles
  only the segment of constant hidden state that straddles it, and that the
  first column the data places firmly in another class resets the message.
- If that reading is right, the reach should be set by the **length of a
  segment**, 1/(`jump`(1 − *q*(*k*))) columns, which for the simulation's
  `stay` = 0.97 is 35 columns for the rarest class and 83 for the commonest.
  The measured 33 to 40 sits at the rare-class end, which is where the
  `Conserved` and `Accelerated` tracks have their mass. The segment length is
  also, reassuringly, of the same order as 1/ln(1/`stay`), since a segment of
  the slowest-changing state is what the mixing rate is about.
- For dnds-classes the windowing error falls below `xrate`'s own numerical
  error before it can be measured: beyond *d* ≈ 50 the differences in
  `MeanOmega` and `Positive` are of the same size as the column-to-column
  numerical noise in a single run, about 1% and up to 8% of a value. The
  annotation row is unaffected and agrees exactly beyond *d* = 49.

It is worth being blunt about how big `xrate`'s own error is, because it is
what limits any tolerance the plugin could promise. In single whole-alignment
runs with no windowing at all, these grammars write *probabilities greater
than one*:

| Grammar | Alignment | Track | Largest value written | Columns above 1 |
|---|---|---|---|---|
| conservation-acceleration.eg | 20,000 columns | `Conserved` | 1.0259 | 1,956 of 20,000 |
| conservation-acceleration.eg | 20,000 columns | `Accelerated` | 1.0290 | 2,562 of 20,000 |
| lineage-acceleration.eg | 10,000 columns | `Conserved` (one state) | 1.0638 | 439 of 10,000 |
| lineage-acceleration.eg | 10,000 columns | `Accelerated` | 1.1473 | 1,120 of 10,000 |
| dnds-classes.eg | 6,000 columns | `Positive` | 1.0039 | 480 of 6,000 |

The same grammar on 3,000 columns of the same alignment writes nothing above
1.00000, so the error grows with the number of columns, as accumulated
rounding would. The grammar catalogue's "accurate to about 0.1%" is optimistic
for long alignments. **Asking for a windowing tolerance tighter than a per
cent or so is asking for less than `xrate` currently delivers.**

**End to end, the way the plugin does it.** The 20,000-column alignment cut
into 2,000-column windows and merged by the plugin's rules, against the
single run:

| Overlap | Windows | Largest difference in a wiggle value | Columns over 0.01 (of 20,000) | Columns of `#=GC RATE` that differ |
|---|---|---|---|---|
| 0 | 10 | 1.28 (`MeanRate`), 0.71 (`Conserved`) | 190 | 46 (0.23%) |
| 50 | 11 | 0.0089 | 0 | 0 |
| 100 | 11 | 0.0001 | 0 | 0 |
| 200 | 11 | 0.0001 | 0 | 0 |
| 500 | 13 | 0.0001 | 0 | 0 |

An overlap of 100 columns — 50 on each side of a core boundary — is already at
the numerical floor, against the 456 columns the mixing rate asks for. Even
overlap 0 is not catastrophic: 190 columns in 20,000 are off by more than
0.01, and the most likely class differs for 46 of them. But those 46 are all
at core boundaries, so they would appear as a visible seam every 2,000
columns.

### Banded Pfold

Pfold was run on a 4,015-column RNA alignment simulated from pfold.eg itself
on the 12-taxon tree. Its own structure has pairs spanning up to 4,013
columns, though 71% of them span at most 100, so the band is a real constraint
but not an absurd one. The simulated annotation row was stripped before
running, because `xrate` reads an existing `#=GC` structure row as a
constraint on the parse. Base-pair posterior probabilities come from
`-pp -mpp 0.001`, summed over the pair state `pfoldF` as
`core/structure.ts` does.

**One boundary at a time.** The reach of the boundary effect in the base-pair
probabilities, at three bands, with the same four cut points (eight
boundaries) each:

| `-l` *L* | ε = 0.1 | ε = 0.03 | ε = 0.01 | ε = 0.003 |
|---|---|---|---|---|
| 50 | 11 (0.2 *L*) | 23 (0.5 *L*) | 50 (1.0 *L*) | 68 (1.4 *L*) |
| 100 | 94 (0.9 *L*) | 144 (1.4 *L*) | 213 (2.1 *L*) | 303 (3.0 *L*) |
| 200 | 179 (0.9 *L*) | 253 (1.3 *L*) | 419 (2.1 *L*) | 569 (2.8 *L*) |

(an independent run with *L* = 100 and six cut points gave 98, 123, 205 and
274, so the sampling noise on these is of order 10%.)

The reach scales with *L*, as the argument above says it should, and beyond
*L* it falls by about a factor of ten per *L* columns. The working rule for
*L* ≥ 100 is

&nbsp;&nbsp;context needed ≈ *L* · (0.9 + 0.7 log10(0.1/ε)),

so about 2*L* for ε = 0.01 and 3*L* for ε = 0.003 — which, since a core column
is guaranteed only half the overlap as context, means a plugin **overlap of
about 2*L* for ε = 0.1 and 4*L* for ε = 0.01**. A band of 50 comes out better
than proportionately, presumably because a short band leaves less structure
for the model to be unsure about.

**End to end, the way the plugin does it.** The same alignment cut into
1,000-column windows, each run with `-l 100`, and the base pairs and the
structure row merged by the plugin's own ownership rules:

| Overlap | Windows | Largest difference in a pair's probability | Pairs over 0.01 (of ~5,080) | Columns of `#=GC PFOLD` that differ |
|---|---|---|---|---|
| 100 = *L* (what the plugin uses now) | 5 | **0.557** | 68 | 17 of 4,015 (0.42%) |
| 200 = 2*L* | 5 | 0.0095 | 0 | **0** |
| 400 = 4*L* | 7 | 0.0040 | 0 | 0 |
| 700 = 7*L* | 12 | 0.0014 | 0 | 0 |

The end-to-end figures are more forgiving than the single-boundary ones
because there are only four interior boundaries in five windows, against eight
in the cut test, so the maximum is over far fewer exposed columns. Take the
single-boundary numbers as the conservative ones.

The headline is the first row. **With the overlap the plugin uses today, a
core column has *L*/2 = 50 columns of context, and individual base pairs come
out with probabilities wrong by up to 0.56** — the predicted structure of a
hairpin near a core boundary can be quite different. Doubling the overlap to
2*L* removes every difference above 0.01 in this alignment and makes the
drawn structure identical to the single-run one.

### XDecoder

[XDecoder.eg](../grammars/XDecoder.eg) is the grammar the plugin's
genome-scale analysis uses, so it is the one where the cost of a large overlap
hurts most. It is also, as it turns out, the safest. Run on 2,000 columns of
the same simulated alignment with `-l 100` and cut at 500, 1,000 and 1,500,
every one of its three annotation rows — `RdFrame`, `SS_cons` and
`SubRate` — came out **identical to the whole-alignment run at every column of
every piece**, and all 121 base-pair posteriors agreed to within
7e-10.

There is a reason, in the grammar rather than in the data. The non-structural
submodel redraws the reading frame and the rate class independently at every
column (`ns_next → nsY` with probability `continueClass`/3 for each of the
three frames); the production that used to advance the frame by modular
arithmetic is commented out, at lines 227 and 228. So the non-structural part of
XDecoder carries no state from one column to the next at all — it is in class
A of [the classification below](#which-situations-are-safe) except for its
structural submodel, whose reach the band bounds. The structures it found here
are short, confident hairpins (spans of 5 to 20 columns, posteriors above
0.99), which a boundary 60 or more columns away does not perturb measurably.

Two caveats. No pair in this alignment fell within 60 columns of a boundary,
so the measurement says nothing about *d* < 60. And the alignment was
simulated from pfold.eg, not from XDecoder.eg: on real genomic alignments,
where the structural and non-structural submodels compete, the long-range
dependence through `inter_ns_s` could matter more. The mechanism — no
persistent frame state — is a property of the grammar and does not depend on
the data.

## Which situations are safe

A grammar falls into one of five classes, and
[`window-overlap.pl`](../tests/tools/window-overlap.pl) puts it there by
inspection: whether any production emits more than one column, whether any
emits a column on each side of the nonterminal it continues from (a pair
emission), whether any production has two nonterminals on its right-hand side
(a bifurcation), and the eigenvalues of the resulting transition matrix.

| Class | Condition | Overlap needed | Grammars in this repository |
|---|---|---|---|
| **A. Exact at any overlap** | one emitting state, emitting the same fixed group of columns every time: the groups are independent given the tree | 0, but a codon model needs its window boundaries in frame (see below) | all the point-substitution models — [jukescantor.eg](../grammars/jukescantor.eg), [hky85.eg](../grammars/hky85.eg), [rev.eg](../grammars/rev.eg), [kimura2.eg](../grammars/kimura2.eg), [fels81.eg](../grammars/fels81.eg), [2rate_hky85.eg](../grammars/2rate_hky85.eg), [nullrna.eg](../grammars/nullrna.eg), [nullprot.eg](../grammars/nullprot.eg), [binary-dna.eg](../grammars/binary-dna.eg), [sqrt.eg](../grammars/sqrt.eg), [ecm-tokenized.eg](../grammars/ecm-tokenized.eg), [ancestral_gc.eg](../grammars/ancestral_gc.eg) — and the single-class codon models [nielsen-yang.eg](../grammars/nielsen-yang.eg), [sn.eg](../grammars/sn.eg), [akaksgc.eg](../grammars/akaksgc.eg), [ancestral_gc3.eg](../grammars/ancestral_gc3.eg), [ancestral_codon_bias.eg](../grammars/ancestral_codon_bias.eg), [neutral-hky85.eg](../grammars/analyses/neutral-hky85.eg), [dnds-m0.eg](../grammars/analyses/dnds-m0.eg) |
| **B. Safe with overlap 2 ln(1/ε)/ln(1/λ₂)** | every production emits one column (or a fixed group of columns); several states | λ₂ from the grammar; see the table below | [conservation-acceleration.eg](../grammars/analyses/conservation-acceleration.eg), [lineage-acceleration.eg](../grammars/analyses/lineage-acceleration.eg), [dnds-classes.eg](../grammars/analyses/dnds-classes.eg), [conservation_phylohmm.eg](../grammars/conservation_phylohmm.eg), [rescaled_branch_phylohmm.eg](../grammars/rescaled_branch_phylohmm.eg), [autodiscgamma.eg](../grammars/autodiscgamma.eg), [prot3.eg](../grammars/prot3.eg), [prot3gap.eg](../grammars/prot3gap.eg), [prot4.eg](../grammars/prot4.eg), [ny_phylohmm.eg](../grammars/ny_phylohmm.eg), [overprinter.eg](../grammars/overprinter.eg), [codon.eg](../grammars/codon.eg) |
| **C. Not analysed here** | one emitting state, but consecutive emissions share a column, so the model is context-dependent and does not reduce to a transition matrix over hidden states | unknown; probably small, since the dependence runs through columns that are observed | [dinuc.eg](../grammars/dinuc.eg), [cpg-dinuc-r4p16.eg](../grammars/cpg-dinuc-r4p16.eg), [cpg-gapped-dinuc-r8p25.eg](../grammars/cpg-gapped-dinuc-r8p25.eg) |
| **D. Banded phylo-SCFG: overlap ≥ 2*L*** | pair emissions or bifurcations, run with `-l` *L* | 2*L* for ε = 0.1, 4*L* for ε = 0.01, never less than *L* | [pfold.eg](../grammars/pfold.eg), [rfam.eg](../grammars/rfam.eg), [pfold-mix80.eg](../grammars/pfold-mix80.eg), [pfold-mix80-param.eg](../grammars/pfold-mix80-param.eg), [XDecoder.eg](../grammars/XDecoder.eg), [rnadecoder.eg](../grammars/rnadecoder.eg), [ncRnaDualStrand.eg](../grammars/ncRnaDualStrand.eg), [loopstem.eg](../grammars/loopstem.eg), [simgenome.eg](../grammars/simgenome.eg) and its variants |
| **E. Cannot be windowed** | an unbanded phylo-SCFG (any of class D without `-l`), or a grammar whose states are tied to the column index | — | the class D grammars run without `-l`; [site_specific.eg](../grammars/site_specific.eg) and [site_specific_protein.eg](../grammars/site_specific_protein.eg), which have one nonterminal per column of a fixed-length alignment, so that a window shifts every column's model |

Class D is the interesting one, because a grammar can sit in it and still
behave like class A. XDecoder.eg does: it has pair emissions, so the band
bounds its structural dependence, but outside a structure it carries no state
from column to column, and [the measurements](#xdecoder) found no window
effect at all. A finer classification would separate "has pair emissions" from
"has a persistent state besides the pairing", and `window-overlap.pl` could
report the second by checking whether the grammar's non-pairing part reduces
to a single state. It does not do so today.

The class B grammars, with the overlap their mixing rate implies at ε = 0.01
and ε = 0.001 (`window-overlap.pl --epsilon`):

| Grammar | States | λ₂ | per column | Overlap for ε = 0.01 | for ε = 0.001 | Birkhoff τ |
|---|---|---|---|---|---|---|
| conservation-acceleration.eg | 5 | 0.98 | 0.98 | 456 | 684 | 0.99796 |
| lineage-acceleration.eg | *B* + 2 | 0.98 | 0.98 | 456 | 684 | 0.99932 |
| dnds-classes.eg | 6 | 0.95 per codon | 0.98305 | 539 | 808 | 0.99261 |
| conservation_phylohmm.eg | 10 | 0.88889 | 0.88889 | 78 | 117 | 0.97561 |
| rescaled_branch_phylohmm.eg | 7 | 0.88333 | 0.88333 | 74 | 111 | 0.96364 |
| autodiscgamma.eg | 4 | 0.86667 | 0.86667 | 64 | 97 | 0.92857 |
| overprinter.eg | 16 | 0.78071 per codon | 0.92080 | 112 | 167 | 1 (zero entries) |
| prot3.eg, prot3gap.eg | 3 | 0.81470 | 0.81470 | 45 | 67 | 0.98968 |
| codon.eg | 3 | 0.5 per codon | 0.79370 | 40 | 60 | 1 (zero entries) |
| ny_phylohmm.eg | 10 | 0.44444 per codon | 0.76314 | 34 | 51 | 0.8 |
| prot4.eg | 4 | 0.42857 | 0.42857 | 11 | 16 | 0.6 |

The λ₂ column is the grammar's starting value; for the three
analysis grammars `stay` is trained, so the plugin should take it from the
trained grammar and not from the template (see below). The numbers for
lineage-acceleration.eg are for the 4-taxon tree
[`tests/data/tree.nh`](../tests/data/tree.nh): λ₂ does not depend
on the number of branches but τ does, and on a 12-taxon tree it is closer
still to 1. Where τ is 1 the transition matrix has a zero entry and *nothing
at all is proved* about that grammar — only the spectral estimate and the
measurements apply. Note how much more conservative τ is everywhere: between
1.6× (prot4.eg, 18 columns against 11) and 10×
(conservation-acceleration.eg, 4,518 against 456) in the implied
overlap.

## What plugin-xrate should do

The plugin cuts windows in
[`core/windows.ts`](../jbrowse/packages/plugin-xrate/src/core/windows.ts) and
runs them in
[`core/run.ts`](../jbrowse/packages/plugin-xrate/src/core/run.ts); the only
callers today are the two structure analyses, through
[`analyses/windowedStructure.ts`](../jbrowse/packages/plugin-xrate/src/analyses/windowedStructure.ts),
which sets `overlap = min(maxSpan, window − 1)`. These are the changes the
analysis above argues for, smallest first.

### 1. Make the overlap of a banded SCFG at least twice the band

One line, in `windowedStructure.ts`:

```ts
const overlap = Math.min(2 * options.maxSpan, Math.max(0, options.window - 1))
```

and a window of at least 2 *L* + 1 columns rather than *L* + 1, so that the
`Math.min` does not silently undo it (`rnaStructure.ts` and `xdecoder.ts`
already clamp `window` with `Math.max(params.window, maxSpan + 1)`). With
Pfold's defaults, *L* = 200 and window 1,000, the overlap would become 400 and
the step 600, which is 1.7 times the work of a single run.

That is the change the measurements most clearly support: at the present
overlap of *L*, individual base-pair probabilities in a Pfold run come out
wrong by up to 0.56. XDecoder is a separate case — [it measured exact at
overlap *L*](#xdecoder), for a reason in the grammar rather than in the data —
so if the extra 1.7× on the genome-scale analysis is unwelcome, leaving
XDecoder's overlap at *L* is defensible. It should be a deliberate exception
with a comment, not the default for every structure grammar.

The cost is worth writing down. With window *W* and overlap *O* the work is
*W*/(*W* − *O*) times the work of a single run of the same length, and the
memory per worker is about 0.25 MB per column at *L* = 120
([Performance](../jbrowse/DESIGN.md#performance)), so a 400 MB budget buys
*W* ≈ 1,600 columns. At that width an overlap of 2 *L* = 400 costs 1.33× and
4 *L* = 800 costs 2×. Halving *L* instead halves the band's own cost *and* the
overlap it needs, so when a user is short of time the first thing to reduce is
`-l`, not the overlap.

### 2. Work the overlap out from the grammar and a tolerance

`AnalysisRun.windows` takes `size` and `overlap`. It should take a tolerance
instead, or as well, and work the overlap out:

- **for a regular grammar**, 2·ln(1/ε)/ln(1/λ₂), with
  λ₂ the second eigenvalue of the column-to-column transition
  matrix;
- **for a grammar with pair emissions or bifurcations**, *k*·*L* with *k* = 2
  at ε = 0.1 and *k* = 4 at ε = 0.01, from the measurements above, and never
  less than *L*;
- **for a grammar with pair emissions and no `-l`**, refuse to window: either
  add a band or run the alignment in one piece.

The first of those overshoots: on the measurements it asks for five to seven
times more overlap than the grammars as they ship actually need. That is the
right direction to err in, and it costs little, because no regular grammar is
windowed today and an HMM window can be made large cheaply — 20,000 columns of
conservation-acceleration.eg take about 20 seconds natively. A plugin that
windows a phylo-HMM at all should use windows of several thousand columns, at
which width even the conservative overlap is a small fraction of the work.

λ₂ can be had without any change to `xrate`. The plugin already
holds the grammar's text, and `xrate -g G -x expanded.eg -noa` expands the
macros in milliseconds with no alignment, which is what
[`window-overlap.pl`](../tests/tools/window-overlap.pl) does; a TypeScript
port is an S-expression reader, an arithmetic evaluator for the `(prob …)`
functions (numbers, parameter names, `+ * / ^`, juxtaposition for
multiplication — see [the grammar format](grammar-format.md#functions)), the
elimination of the non-emitting nonterminals, and a power iteration on
mass-zero row vectors. That is of the order of 150 lines in a new
`core/mixing.ts`, and it is the same code that decides the class the grammar
falls in.

For the analysis grammars there is a shortcut that needs none of that: the
transition matrix is `stay`·*I* + `jump`·**1** *q*ᵀ, so
λ₂ *is* `stay`, and `stay` is a named parameter of the trained
grammar the plugin gets back as `files['trained.eg']`. An analysis that trains
before it annotates can read the fitted `stay` out of that file and size the
windows of the annotation pass from it.

It should, because the overlap is very sensitive to `stay` near 1: the same
tolerance of 0.01 needs 456 columns at `stay` = 0.98, 916 at 0.99 and 9,206 at
0.999. Training conservation-acceleration.eg on 3,000 columns simulated with
`stay` = 0.97 recovered 0.9787, so EM is accurate here and the fitted value can
land on either side of the template's 0.98; on real alignments, where
conserved and accelerated regions are longer than this simulation's, it is
likely to land above it. Reading the trained value costs nothing and removes
the guess.

### 3. Say in the summary whether the run was window-safe

`SummaryItem[]` already carries "Windows" and "Longest base pair allowed".
Three more items would make the approximation visible instead of implicit:

| Label | Value | Detail |
|---|---|---|
| `Windows` | 1 | *exact: the whole alignment was run in one piece* |
| `Windows` | 12 | *2,000 columns, overlapping by 400; each column has at least 200 columns of context* |
| `Window tolerance` | `0.01` | *from the grammar's mixing rate 0.98; posteriors should be within 0.01 of a single-window run* |
| `Window tolerance` | `0.01` | *overlap is 4 × the longest base pair allowed; measured on simulated alignments, not proved* |

The wording matters: for a regular grammar the figure follows from the
grammar; for a banded SCFG it is an empirical rule from this page, and the
summary should say so. When only one window is needed the summary should say
the result is exact, because it is.

### 4. Two things that are wrong for reasons other than mixing

**Codon grammars need windows cut in frame.** `planWindows` steps by
*W* − *O*, and `sliceColumns` cuts at whatever column that lands on. A codon
grammar — dnds-classes.eg, dnds-m0.eg, ny_phylohmm.eg, codon.eg,
overprinter.eg — reads the alignment three columns at a time from its first
column, so a window whose start is not a multiple of three is not an
approximation but simply the wrong reading frame. If a dN/dS analysis is
added to the plugin, `planWindows` needs a stride (3 for codon grammars) and
must round every `start`, `end` and core boundary to it. This is worth doing
before the analysis is written rather than after.

**Merged posterior tracks can have steps that are not windowing error.** As
[measured above](#xrates-own-numerical-floor), two `xrate` runs over different
numbers of columns give posteriors that differ by a constant factor, up to
1.6% between windows of the lengths used here and up to 6.7% against a
10,000-column single run. Neighbouring windows overlap by *O* ≥ 100 columns,
so the plugin can measure that factor directly — the median of the ratio of
the two windows' values over their shared columns — and rescale each window to
its left neighbour before merging, which removes the step exactly, since the
factor really is constant along a run (constant to six decimal places over
18,000 columns in every case measured). `mergeValues` is the place for it.

Note the direction: it is the *longer* run that is wrong, since the error grows
with the number of columns, so windows should be rescaled to each other, not to
anything taken as a reference. On this evidence a windowed run's posteriors are
if anything better normalized than a single run's over the same alignment. The
alternative, normalizing each column's posteriors to sum to 1, needs a wiggle
track that sums every state with weight 1; the plugin controls the grammar
templates, so it could add one, but that was not verified here.

The proper fix is in `xrate` rather than the plugin: the posteriors should be
normalized so that the states at a column sum to one, which would also stop
`xrate` writing probabilities of 1.15. That is a change to the
inside-outside code and is not made here.

## Proved, measured, conjectured

**Proved.**

- The whole of the windowing error of a phylo-HMM is the difference between
  two messages that start differently at the window edge and are propagated
  through the same columns; the length model contributes nothing.
- Emission likelihoods are isometries of the Hilbert projective metric, so the
  only contraction comes from the transition matrix, and by Birkhoff's theorem
  the error is at most *C* τ(*T*)^*d* for any data whatever.
- If the columns between the edge and the column of interest carry no
  information about the state, the error is exactly
  δ*T*^*d* and decays as |λ₂|^*d*; and
  τ(*T*) ≥ |λ₂(*T*)| always.
- For the `stay`/`jump` transition matrix of the analysis grammars,
  λ₂ = `stay` exactly, with multiplicity *K* − 1, and the start
  distribution equals the stationary distribution, so a window is unbiased.
- Under `-l` *L*, every parse is a left-to-right chain of segments of at most
  *L* columns, no pair spans more than *L* + 2 columns, and the inside value
  of any short subsequence inside a window is exactly the whole alignment's.
  An overlap of at least *L* is therefore both necessary and sufficient for
  every structure a core is responsible for to fit inside its window.
- A window's core is exact as soon as the prefix and suffix partition
  functions agree with the whole alignment's up to one constant factor each
  over the *L* positions that matter, because those factors cancel; and for
  *L* = 1 they agree from the first column.
- A grammar with one emitting state, emitting the same fixed group of columns
  every time, gives results that depend on no other column, so any overlap,
  including none, is exact — provided the window boundaries are in frame.

**Measured** (on simulated alignments, on this machine, with the grammars as
they ship, one `xrate` process per core on a 4-core machine).

- The decay is geometric where the columns are weakly informative, with a
  decay length that scales as 1/ln(1/`stay`) but is 1.4 to 1.5 times shorter
  than λ₂^*d* predicts.
- With the analysis grammars' own class rates and a 12-taxon tree the decay is
  not geometric at all but a cliff at the end of the hidden state's segment,
  and the reach is 33 to 40 columns, five to seven times shorter than the
  λ₂ estimate. The `#=GC` annotation rows agree exactly beyond
  *d* = 49 in all three grammars.
- For banded Pfold, the reach of the boundary effect on base-pair
  probabilities scales with *L* and is about 2 *L* at ε = 0.01; end to end,
  the plugin's present overlap of *L* leaves pairs wrong by up to 0.56 and
  0.42% of columns bracketed differently, and 2 *L* removes every difference
  above 0.01.
- XDecoder, run with `-l 100` on 2,000 columns and cut in three places, gave
  annotation rows identical to the whole-alignment run at every column and
  base-pair posteriors identical to within 7e-10 — no measurable
  window effect at all, which its grammar explains: outside a structure it
  carries no state from column to column.
- `xrate`'s posteriors carry a normalization error of up to several per cent
  that grows with the number of columns and is a constant factor along a run.

**Conjectured, or simply not settled.**

- *The rate at which a banded SCFG's boundary effect decays beyond L.* The
  argument above says it is geometric and names what sets it — the ratio of
  two solutions of the same renewal recursion — but gives no closed form, and
  nothing here connects it to a quantity computable from the grammar the way
  λ₂ is. The rule 2 *L* at ε = 0.01 is three points on one
  alignment with one grammar.
- *Whether the mixing rate can be relied on as a bound.* It cannot: the proved
  bound is τ^*d*, which implies 1.6× to 10× more overlap, and
  is vacuous (τ = 1) for several of the repository's grammars. Real
  data was never slower than λ₂^*d* in any run here, but
  data that is adversarial in the Birkhoff sense — columns that repeatedly
  push the message to the edge of the simplex — would be, and alignments with
  long gapped regions, where many columns are nearly uninformative, are the
  obvious place to look for it. Not measured.
- *Real alignments.* Everything here is simulated from the model being
  measured. Model misspecification is exactly the situation in which the
  posterior is least decisive and the message least often reset, so the reach
  on real genomic alignments is probably longer than measured here, somewhere
  between the measurement and the λ₂ estimate. Not measured.
- *The backward direction.* Prefix and suffix cuts were measured together and
  reported pooled. The grammars here are reversible enough that the two
  behaved alike, but that was not checked separately, and a grammar with an
  asymmetric transition matrix need not.
- *Training in windows.* Only annotation was measured. If a grammar is trained
  on windows (the plugin's `-t` pass), the expected counts are sums over
  columns and the boundary effect enters every one of them; the error in a
  trained parameter should be of order (reach/window length) × the error per
  column, which is small, but it was not measured, and the plugin currently
  trains on the whole alignment anyway.
- *Gaps.* A column of all gaps contributes nothing, so a long gapped stretch
  is a stretch of uninformative columns, where the decay should fall back to
  λ₂^*d*. The simulated alignments have no gaps at all.
  This is the most likely way for the measured reaches to be optimistic.

## Reproducing the measurements

All of it runs from the top of the repository with the native build.

```sh
make -j8

# the mixing rate and the overlap it implies, for any grammar
tests/tools/window-overlap.pl --epsilon 0.01 grammars/analyses/*.eg
tests/tools/window-overlap.pl --epsilon 0.01 --maxspan 100 grammars/pfold.eg

# a 20,000-column alignment from conservation-acceleration.eg, with the
# parameters validate-analysis.pl uses, and its annotation row removed
perl -pe 's/\(&define STAY [\d.]+\)/(&define STAY 0.97)/' \
  grammars/analyses/conservation-acceleration.eg > /tmp/true.eg
bin/xrate -g /tmp/true.eg -sim tests/data/tree12.nh -rndseed 1 \
  -simmin 20000 -simmax 20000 | grep -v '^#=GC' > /tmp/sim.stk

# how far the boundary effect reaches
tests/tools/window-error.pl --rescale --out /tmp/edge --mode edge --maxdist
600 \
  --cuts 1000,2000,3000,4000,5000 \
  grammars/analyses/conservation-acceleration.eg /tmp/sim.stk

# the plugin's scheme end to end, at several overlaps
tests/tools/window-error.pl --rescale --out /tmp/win --mode windows \
  --size 2000 --overlap 0 --overlap 50 --overlap 100 \
  grammars/analyses/conservation-acceleration.eg /tmp/sim.stk
```

For a structure grammar, pass the band and the pair state, and ignore the
pairs that sit at `xrate`'s reporting threshold:

```sh
bin/xrate -g grammars/pfold.eg -sim tests/data/tree12.nh -rndseed 3 \
  -simmin 4000 -simmax 4200 | grep -v '^#=GC' > /tmp/rna.stk
tests/tools/window-error.pl --rescale --minpair 0.0011 --out /tmp/pf --mode
windows \
  --size 1000 --overlap 100 --overlap 200 --overlap 400 \
  --args '-l 100 -pp -mpp 0.001' --pairs pfoldF grammars/pfold.eg /tmp/rna.stk
```

Two traps. `xrate` reads an existing `#=GC` structure or annotation row in the
input as a constraint on the parse, so the simulator's own annotation has to
be stripped or every posterior collapses onto it. And without `--rescale`
nothing below about 0.02 can be seen, because of
[the constant factor](#xrates-own-numerical-floor) between runs of different
lengths.

Run times on this machine (4 cores, no GPU, native build, one core per
process; another agent's runs were sharing the machine for part of this, so
treat them as approximate): conservation-acceleration.eg takes about 20 s for
20,000 columns of 12 sequences, Pfold with `-l 100` about 40 s for 4,015
columns of 12 sequences, and a whole `--mode edge` sweep of ten cut points a
few minutes.
