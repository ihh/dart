# nextclade-align

Nextclade's banded, codon-aware pairwise aligner, as a standalone crate.

It anchors on exact k-mer matches found through an FM-index, chains them,
and fills an affine-gap band around the chain. Gap-open penalties depend on
where a reference position falls: inside a coding sequence and in frame,
inside one and out of frame, or outside all of them, so indels in genes
prefer codon boundaries. Alignment is to a single reference, and insertions
relative to it are reported separately rather than placed in it, so every
aligned sequence comes back in reference coordinates.

## Provenance

The code under `src/align/` and `src/alphabet/`, and four files of
`src/utils/`, is taken from
[nextstrain/nextclade](https://github.com/nextstrain/nextclade) 3.30.0
(commit `cb9a242`, 2026-12-17). It is MIT licensed, Copyright (c) 2020
Nextstrain developers; `LICENSE` is Nextclade's own, carried with the code.
Dependency versions in `Cargo.toml` are pinned to the same exact versions as
that release's workspace.

Keeping those files byte-identical to upstream is deliberate: it means a
later Nextclade release can be diffed against them directly. Seventeen of the
twenty-one are. The four that differ, and the whole of the difference:

| file | change |
|---|---|
| `align/insertions_strip.rs` | `get_aa_insertions` and its `Translation` import removed |
| `align/align.rs` | `use std::str::FromStr;` added to the test module |
| `align/gap_open.rs` | test helper `create_test_genome_annotation` rebuilt on this crate's `Cds`; it took `(begin, end, strand)` tuples before and after |
| `align/params.rs` | the dataset-and-CLI merging test removed, with its two imports |

Only the first touches code that runs; the rest are test-module changes.

## What is here and what is not

Upstream, the aligner is a module inside the `nextclade` crate, whose
transitive closure reaches the GFF3 reader, the feature graph, the
phylogenetic tree, the QC rules and the dataset machinery -- 122 files and
about 24 000 lines. The aligner itself reads very little of that. Outside
`align/` and `alphabet/` it needs only:

| upstream | here |
|---|---|
| `gene::gene::GeneStrand`, `gene::gene_map::GeneMap` | `src/gene/`, written for this crate |
| `translate::complement::reverse_complement_in_place` | copied |
| `utils::any`, `utils::error`, `utils::num_human`, the `o!` macro | copied |

`src/gene/` is the one substantive replacement. Upstream's `GeneMap` carries
mature proteins, circular-genome landmarks, splice wrapping, phase, frame and
GFF attributes, built through a feature graph.
`get_gap_open_close_scores_codon_aware` reads none of it: it walks
`iter_cdses()` and takes each segment's range and strand. `src/gene/mod.rs`
provides that in 144 lines, with submodules re-exporting the types at the
paths the copied files import them from, plus a GFF3 reader that takes `CDS`
rows and groups them into segments by `Name`, `ID` or `Parent`.

Two things upstream has are deliberately absent. `get_aa_insertions` is
post-alignment reporting and was the only caller of the translation
machinery, so dropping it drops that whole dependency. The test that
exercises how a dataset's `pathogen.json` and the CLI are merged into
`NextcladeInputParams` tests orchestration this crate does not carry; the
tests of the aligner's own parameter validation are kept.

## Verification

`src/bin/align.rs` is a thin driver that reads a reference FASTA and a query
FASTA and writes the queries aligned to the reference, which is what
`nextclade run --input-ref ... --output-fasta ...` writes.

Against Nextclade 3.30.0 itself, over the five comparative sets in
`../data/viral/sets/` -- 42 sequences, one reference per clade -- at
`--min-seed-cover` 0.33, 0.01 and 0.001, all fifteen runs agree on which
sequences align and on every aligned base.

```sh
cargo test --release     # 155 tests, Nextclade's own
cargo build --release
./target/release/align ../data/viral/hiv-1-hxb2.fa ../data/viral/sets/lentivirus.fa 0.01
```

`--min-seed-cover` matters more than its name suggests. Its default of 0.33
is set for variation within a lineage; across a genus seeds cover 0.5-3% of
the query, so the default rejects most of it. Lowering the threshold admits
those sequences without degrading the alignments it then produces.

## Using it

```rust
use nextclade_align::align::align::align_nuc;
use nextclade_align::align::gap_open::get_gap_open_close_scores_codon_aware;
use nextclade_align::align::insertions_strip::insertions_strip;
use nextclade_align::align::params::AlignPairwiseParams;
use nextclade_align::align::seed_match::CodonSpacedIndex;
use nextclade_align::alphabet::nuc::to_nuc_seq;
use nextclade_align::gene::GeneMap;

let params = AlignPairwiseParams::default();
let ref_seq = to_nuc_seq("ACGT...")?;
let gene_map = GeneMap::from_gff3_str(gff3_text)?;   // or GeneMap::new() to align codon-blind
let gap_open_close = get_gap_open_close_scores_codon_aware(&ref_seq, &gene_map, &params);
let seed_index = CodonSpacedIndex::from_sequence(&ref_seq);

let out = align_nuc(0, "query", &qry_seq, &ref_seq, &seed_index, &gap_open_close, &params)?;
let aligned = insertions_strip(&out.qry_seq, &out.ref_seq);
```

With an empty `GeneMap` the gap penalties are uniform and alignment is
codon-blind, which is what `nextclade run` does when given only a reference.
