# Precomputed alignments

One Stockholm file per comparative set, each row in the coordinates of the
set's reference. These are what the analyses and the paper's figures run on:
the browser can align a region itself, but a figure has to be reproducible
from pinned inputs, so the alignments are committed rather than rebuilt.

Built by `tests/tools/align-viral-sets.sh`, which aligns each set in
`../sets/` to its first member with the aligner in `../../../nextclade-align/`.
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
That is not a small correction: supplying the annotation changes every
non-reference row in every set.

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
