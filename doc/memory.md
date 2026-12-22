# Memory in the SCFG dynamic programming

`xrate` annotating an alignment with a phylo-SCFG fills three dynamic
programming matrices over *subsequences* of the alignment: CYK, whose
traceback is the annotation; Inside; and Outside, whose product with Inside
gives the posterior probability of every nonterminal over every subsequence —
the `-pp` annotations, the wiggle tracks, the `-c` confidence values and the
GFF posteriors. Each matrix is one `double` per subsequence per grammar state,
and left to itself the number of subsequences is quadratic in the length of
the alignment. The [band](#the-band) makes it linear; this page is about what
is left after that, and about the three things that cut it further:

- [the band](#the-band), and what it leaves to pay for;
- [a streaming Outside fill](#streaming-outside), which holds a window of the
  matrix and works the posteriors out as the window passes;
- [a checkpointed Inside fill](#checkpointed-inside), which holds a window and
  a checkpoint every so often and refills each block as the Outside fill
  passes back over it;
- [a checkpointed CYK fill](#checkpointed-cyk), which does the same, with a
  traceback reordered to suit;
- [what it costs in time](#what-it-costs-in-time), and
  [what it buys](#the-measurements);
- [why the results do not change](#why-the-results-do-not-change), which is
  the point of the whole exercise.

All three are on by default and each can be turned off:
`--whole-outside` (`-wo`), `--whole-inside` (`-wi`) and `--whole-cyk` (`-wc`)
restore the behaviour of earlier versions, which is useful for exactly one
thing: checking that the results are the same either way.

```sh
xrate -g grammars/XDecoder.eg -l 120 -c alignment.stk              # windowed (the default)
xrate -g grammars/XDecoder.eg -l 120 -c -wo -wi -wc alignment.stk  # hold every matrix whole
```

## The band

`-l L` (`--maxsubseqlen`) tells `xrate` not to consider a subsequence longer
than *L* columns, except for the *prefixes* `(0,len)` and the *suffixes*
`(S-len,len)` of the whole alignment, which it must keep whatever *L* is,
because the parse has to reach the root `(0,S)` somehow
(`ECFG_envelope`, `src/ecfg/ecfgenv.h`). An alignment of *S* columns then has

    (L+1)(2S - L + 2)/2  +  2(S - L) - 1

subsequences rather than *(S+1)(S+2)/2*: linear in *S* instead of quadratic.
`ECFG_auto_envelope` also narrows the band to a known secondary structure
where the alignment has one (`#=GC SS_cons`).

This is the difference between running at all and not: at ten thousand columns
of [XDecoder](grammars.md#genes-and-coding-regions) — 53 states — the whole
triangle would be 21 GB a matrix, and the band brings it to 482 MB. The band
costs accuracy at the edges, which is a separate question, taken up in
[Windowing](Windowing.md).

What the band leaves is 121 subsequences per alignment column (for *L* = 120)
times 53 states times 8 bytes: **48 KB per column, per matrix**. CYK is built
and freed, then Inside and Outside are built together, so the peak is about
two matrices plus the emission table's further 8.3 KB per column. At ten
thousand columns that was 1.15 GB, which is more than a browser tab will
give you.

## Streaming Outside

The Outside recursion at a subsequence reads cells of subsequences that
*contain* it, so it is filled from the root down, in order of descending end
position. Nothing below the current end position is read again — with one
exception, below — so there is no reason to keep it. `ECFG_outside_matrix`
holds `max_subseq_len + 1` end positions in a ring of rows and overwrites the
oldest as it goes.

The exception is the prefixes and suffixes. A suffix `(s,S-s)` is read
throughout the fill, by every subsequence above it, and there are only
*2(S-L)-1* of them, so they keep a row each for the whole fill
(`ECFG_matrix::row_of`). The arithmetic is unchanged: a cell's own
accumulation order is exactly what it was, so the values are bit-identical,
not merely close.

The work is in the consumers. A posterior probability has to be read while the
row is still there, so everything that reads one is restated as an
`ECFG_posterior_consumer` and called as each subsequence completes:

| consumer | what it does | option |
|---|---|---|
| `ECFG_wiggle_accumulator` | accumulates the wiggle tracks column by column | `-wig` |
| `ECFG_postprob_annotator` | collects the per-subsequence posterior GFF records | `-pp` |
| `ECFG_traced_posteriors` | remembers the posteriors of the cells on the CYK parse | `-c`, `-gff` |

The last of those is there because `-c` and the GFF annotations are written
out after the fill, from the CYK traceback, and by then the rows are gone; so
the posteriors of the cells the traceback visits — and their Inside
log-likelihoods, which the GFF records also carry — are set aside as the fill
passes them. Everything else either does not read these matrices at all
(`reconstruct_MAP` and the hidden-class annotations work from `fill_up` and
the column matrix) or reads only the traceback.

Two consumers write to the same output and their terms must be added in the
same order as before, or the last bits of the sums would differ. Both sort
their records by subsequence index and component before emitting them, which
restores the whole-matrix order.

Training counts are accumulated inside the Outside fill, where they need the
Inside matrix whole; so `-t` keeps every matrix whole and none of this applies
to it.

## Checkpointed Inside

The Inside recursion runs the other way, from the leaves up, in order of
ascending end position, and the Outside fill reads it as it descends. One of
them has to be able to go back.

Grice, Hughey and Speck's answer for sequence alignment was to keep
checkpoints: fill forwards, keep every *k*th row, throw the rest away, and
recompute a block at a time on the way back. With *N* rows and checkpoints
*k = sqrt(N)* apart the matrix costs *2 sqrt(N)* rows and each row is filled
twice. Adapting that to the band needs three things:

**A checkpoint is a run of end positions, not one.** The recursion at end
position *e* reads end positions in *[e - L - m, e]*, where *m* is the longest
emission in the grammar, so restarting it needs that whole run: `reach`
consecutive end positions, every `block = sqrt(S * reach)` of them, and a
window of `block + 2*reach + 1`.

**The suffixes read the band wherever they are.** The envelope splits a suffix
`(s,S-s)` into `(s,mid-s)` and `(mid,S-mid)`, so it reads the band around its
own start — anywhere in the alignment — which no window can follow. But the
states it reads there are the left-hand children of the grammar's
bifurcations, and there are only a handful of those: six of XDecoder's
fifty-three. So the band's rows are copied at those states into a *spine* that
is kept whole, and the suffixes are filled in a pass of their own once the
band is done, reading the spine; pinning the top few end positions covers the
rest of what they read. The spine costs six states where the matrix costs
fifty-three, which is the trade that makes this worth doing.

**The two recursions walk a group of subsequences in opposite directions.**
`ECFG_envelope::get_subseqs_ending_at` lists the subsequences that end at a
position in order of ascending start, which is descending length; Inside and
CYK need the shorter ones first and read the group backwards, Outside the
longer ones first and reads it forwards.

`ECFG_EM_matrix::ensure_ends(lo,hi)` is what the Outside fill calls to say
which end positions it is about to read; it recomputes blocks from their
checkpoints until the window holds them.

## Checkpointed CYK

Once the Outside matrix streams and the Inside matrix is checkpointed, CYK is
what a run of `xrate -c` spends its memory on — it is the matrix annotation
actually needs. It has the same recursion as Inside (maximizing where Inside
sums) so it checkpoints the same way; what it also has is a traceback, and a
traceback reads the matrix in parse-tree order, which is not an order a window
can follow.

It nearly is, though. Every cell of the parse tree ends no later than its
parent: a bifurcation splits `(i,j)` into `(i,mid)` and `(mid,j)`, and every
other rule shortens the subsequence from one end or the other. So taking the
cells in order of descending end position still reaches a parent before its
children, and the window can walk backwards behind the traceback exactly as it
does behind the Outside fill. `ECFG_CYK_matrix::traceback` swaps its stack for
a priority queue on the end position when the matrix is checkpointed, and
pushes *every* successor onto it — following one in place would take the
window below an end position still in the queue, and every such cell would
then have to be refilled a second time. The parse tree is the same tree either
way; only the order its cells are visited in changes, and the traceback
returns a map, so even that does not show in the result.

## What it costs in time

Refilling a block means doing its arithmetic twice, so the fill costs about
twice what it did — but the fill is not where the time goes. Most of a run of
`xrate` is Felsenstein pruning, and that is cached in
`Emit_loglike_matrix`, which is indexed by subsequence rather than by window
row and so survives the window moving. The refill reads the emissions instead
of recomputing them, and the extra cost is the arithmetic alone: **five or six
per cent**.

That is worth stating carefully, because it was not free. `Emit_loglike_matrix`
caches a state's emission under the alignment position it emits at, for states
whose emission depends only on that position. A state that emits a *pair* of
columns has no single position to hang it on, so its cache is by subsequence,
and all the table remembers is which subsequence it filled last — enough for a
fill that visits each subsequence once, useless for a refill. Until the refill
was told not to prune (`fill_up_flag`, cleared for the duration of
`fill_ends`), a ten-thousand-column CYK fill went from 60 seconds to 101.

## The measurements

Nine simulated sequences, XDecoder, `-l 120`, on four cores with no GPU; peak
resident set and wall clock, each stage added to the one above it. `annot` is
the default annotation, with the grammar's wiggle tracks; `cyk` is the same
grammar with the tracks removed, so it fills CYK and nothing else.

### Native

Each column adds its stage to the one on its left. Peak resident set (MB) and
wall clock (s).

| columns | run | whole | + streaming Outside | + checkpointed Inside | + checkpointed CYK |
|---|---|---|---|---|---|
| 2 000 | `cyk` | 159.2 / 10.8 | 159.0 / 9.6 | 159.1 / 10.0 | **141.3** / 10.1 |
| 2 000 | `annot` | 258.9 / 20.7 | 170.1 / 18.0 | 159.1 / 20.1 | **152.1** / 18.0 |
| 2 000 | `-c` | 267.6 / 19.8 | 178.5 / 19.8 | 160.7 / 19.7 | **172.8** / 18.9 |
| 2 000 | `-pp` | 342.6 / 26.7 | 253.7 / 21.9 | 236.0 / 25.8 | **258.7** / 24.7 |
| 10 000 | `cyk` | 633.9 / 56.6 | 633.7 / 56.2 | 633.6 / 53.1 | **329.4** / 50.9 |
| 10 000 | `annot` | 1150.8 / 105.1 | 670.5 / 97.2 | 633.7 / 104.6 | **366.2** / 109.6 |
| 10 000 | `-c` | 1319.8 / 106.6 | 848.6 / 92.3 | 633.8 / 98.0 | **544.1** / 104.9 |
| 10 000 | `-pp` | 1622.1 / 139.6 | 1141.5 / 132.9 | 837.0 / 120.8 | **837.0** / 121.6 |

Three things in that table are worth reading twice.

**The stages are not independent.** Streaming the Outside matrix at ten
thousand columns takes `annot` from 1151 to 671 MB, but checkpointing the
Inside matrix then saves only 37 MB more — because by that point the peak has
moved to the CYK phase, which is 634 MB on its own. Checkpointing CYK moves
the peak back to the Inside and Outside fills and the whole thing drops to
366 MB. The order the stages were built in is not the order their savings
appear.

**At two thousand columns the last stage can cost a little.** `-c` and `-pp`
go *up* by 12 and 23 MB when CYK is checkpointed. Peak resident set is a
high-water mark and the allocator does not hand the CYK phase's arenas back in
a shape the Inside and Outside fills can reuse; the CYK phase's own peak does
fall (159 to 141 MB). At this length none of it matters, and at ten thousand
columns the effect is swamped.

**`-pp` has a floor of its own.** The posterior GFF records are held until the
end whatever the matrices do, and at ten thousand columns they are most of
what is left.

### WebAssembly

Node.js 22, the same alignments and grammar, whole versus all three:

| columns | run | whole | all three | 
|---|---|---|---|
| 2 000 | `cyk` | 216.5 / 16.3 | **199.2** / 12.5 |
| 2 000 | `annot` | 313.8 / 21.7 | **210.2** / 23.0 |
| 2 000 | `-c` | 330.5 / 19.9 | **214.6** / 21.6 |
| 10 000 | `cyk` | 704.0 / 70.2 | **397.3** / 63.5 |
| 10 000 | `annot` | 1203.1 / 113.6 | **408.5** / 109.5 |
| 10 000 | `-c` | 1281.0 / 105.8 | **500.9** / 111.3 |

The figures are the Node process's peak resident set, which includes the
WebAssembly heap and about 50 MB of Node itself. WebAssembly never returns
heap to the system, so the high-water effect noted above is permanent there,
which is an argument for keeping the peak low rather than the average.

### Longer than that

Thirty thousand columns, all three on (the whole-matrix path was not run:
extrapolating the table above puts it at 3.4 GB, which this machine would
have to swap for):

| columns | run | native | WebAssembly |
|---|---|---|---|
| 30 000 | `annot` | 813.2 / 241.5 | 848.8 / 318.0 |
| 30 000 | `-c` | 1303.8 / 249.0 | — |

The growth is slightly *sub*-linear — 0.027 MB a column between two and ten
thousand, 0.022 between ten and thirty — because the window and the
checkpoints together go as the square root of the length, so their share of
the per-column cost falls as the alignment grows. That is the shape
checkpointing is supposed to have.

### What fits in a browser

Taking 2 GB as a tab's budget, and reading the slope off the last two points:

| | before | after |
|---|---|---|
| annotation (`annot`) | ~17 000 columns | ~80 000 columns |
| with `-c` | ~16 000 columns | ~50 000 columns |

Past about thirty thousand columns the limit stops being memory and starts
being patience: thirty thousand columns of XDecoder is four minutes native and
five and a half under WebAssembly on four cores, and the time is linear in the
length with nothing here to improve it.

The emission table is 8.3 KB a column and is not touched by any of this, so it
sets the floor: at ten thousand columns it is 89 MB of the remaining peak.

## Why the results do not change

Every one of these is meant to be exact, and "exact" here means the output
files are byte-for-byte what they were, not that the numbers are close. Three
things make that true rather than merely likely:

- **No sum is reassociated.** A cell is accumulated in the same order over the
  same terms; only where it lives changes. Reading a cell that the matrix no
  longer holds is a bug in the fill order, so `ECFG_matrix::cell_at` throws
  rather than returning something plausible.
- **The consumers re-sort.** Where a streamed consumer could present terms in
  a different order from the whole-matrix loop, it sorts them back.
- **Both paths are kept and compared.** `-wo`, `-wi` and `-wc` are in the
  regression tests, and the suites are run both ways and diffed:

```sh
tests/run-tests.pl --xrate "bin/xrate -wo -wi -wc" regression xrange simulation
tests/run-tests.pl --xrate "bin/xrate -so -ci -cc" regression xrange simulation
```

Outside the `analyses` suite — whose own Perl sums a hash in a randomized
order and so differs from itself between runs — the two agree on every output
file but the embedded timestamps.

## Where the limits are now

Checkpointing only engages when it would actually save something:
`ECFG_EM_matrix::checkpoint_plan` compares the window, the pinned rows and the
checkpoints against the whole matrix and declines if the whole matrix is
smaller, which it is for a short alignment or a wide band. Nothing here changes
the band itself, the emission table, or the memory a *training* run uses.
