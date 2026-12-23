# Precomputed alignments

One Stockholm file per comparative set, each row in the coordinates of the
set's reference. These are what the analyses and the paper's figures run on:
the browser can align a region itself, but a figure has to be reproducible
from pinned inputs, so the alignments are committed rather than rebuilt.

Built by `tests/tools/align-viral-sets.sh`, which aligns each set in
`../sets/` to its first member with the aligner in `../../../third_party/nextclade-align/`.
Re-running gives the same bytes: the aligner is deterministic and the sets are
pinned.

| set | rows | columns | reference | identity to it | gaps |
| --- | --- | --- | --- | --- | --- |
| `betacoronavirus` | 10 | 29,903 | NC_045512.2 | 64.7–80.6% | 1.1–12.6% |
| `dependoparvovirus` | 8 | 4,679 | NC_001401.2 | 69.4–83.0% | 0.8–13.9% |
| `enterovirus` | 9 | 7,440 | NC_002058.3 | 63.4–68.5% | 5.2–10.2% |
| `filovirus` | 10 | 18,959 | NC_002549.1 | 65.6–73.0% | 6.0–17.9% |
| `lentivirus` | 4 | 9,181 | NC_001802.1 | 67.9–68.0% | 9.7–10.6% |

Identity is counted over the columns where both the row and the reference have
a residue; gaps are the fraction of the row that is gap. There is no tree in
these files: xrate builds a neighbour-joining tree from the alignment and
fits the branch lengths by EM.

## How they are made

Each set's reference is its first member, which is also the genome committed in
`..` and the one the analyses report coordinates against. The reference's CDS
annotation, from `../annotations/`, makes the gap penalties frame-aware, so a
gap inside a coding sequence costs less at a codon boundary than out of frame.

## What the annotation does

Measured by aligning each set twice, with the annotation and without:

| set | residues that differ | in CDS | outside | gap runs in CDS | of those, in frame |
| --- | --- | --- | --- | --- | --- |
| `betacoronavirus` | 13.1% | 13.3% | 4.7% | 5,451 → 3,908 | 29.0% → 33.4% |
| `dependoparvovirus` | 5.2% | 5.9% | 0.1% | 333 → 238 | 32.1% → 35.7% |
| `enterovirus` | 8.9% | 9.9% | 0.0% | 961 → 628 | 26.2% → 31.8% |
| `filovirus` | 8.7% | 9.4% | 6.2% | 2,081 → 1,469 | 25.7% → 29.7% |
| `lentivirus` | 11.6% | 12.3% | 0.8% | 542 → 394 | 26.2% → 32.5% |

So the two alignments are mostly the same: 5-13% of residue positions move,
and in the three sets that are almost entirely coding the movement is
confined to the coding sequence, which is the only place the penalties
differ. The betacoronavirus and filovirus sets move outside their CDSes too,
because a gap that shifts inside a gene shifts everything after it until the
next gap takes up the slack.

The substantive effect is consolidation rather than frame. Across all five
sets the annotation turns 11,295 gap runs into 8,542 and raises the median
gap from 3 bases to 4: the same indels, placed as fewer and longer gaps
instead of many scattered ones.

**It is a preference, not a constraint.** Half of all gap runs are three
bases or shorter, so a third of them falling in frame is about what chance
gives; the annotation moves that from 27.5% to 31.0%. At 65-80% identity most
indels the aligner places inside a gene are still out of frame, and anything
reading these alignments as frame-correct coding alignments -- a dN/dS
analysis above all -- has to allow for that.

Seed coverage is set to 0.001, against the aligner's own default of 0.33. The
default is for variation within a lineage; across a genus seed matches cover
0.5–3% of a query, and at 0.33 nearly every sequence here is rejected.
Identity does not fall as the threshold does: a sequence admitted at 0.001
aligns at the same identity it would have had at 0.33.

## What is missing, and where to be careful

`rhinovirus-C` is not in `enterovirus.stock`. No two 40-mers of it match
poliovirus 1 exactly, so the seeding finds nothing to chain and the aligner
declines rather than guess. It is the one sequence of the 42 that is left out.

In `betacoronavirus.stock`, `hcov-oc43`, `mhv-a59` and `bovine-cov` reached the
band boundary at the aligner's retry limit, so their alignments may be
inaccurate near that boundary. They are the three most divergent members of the
set and they are the ones to check before reading anything structural into a
region where they carry the signal.
