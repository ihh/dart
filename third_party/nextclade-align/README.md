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
| `align/params.rs` | the dataset-and-CLI merging test removed, with its two imports and the two `pathogen.json` constants it used |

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
provides that, with submodules re-exporting the types at the paths the copied
files import them from, plus a GFF3 reader that takes `CDS` rows and groups
them into segments.

Rows that share an `ID` are segments of one CDS, which is how GFF3 writes a
feature with several locations: a spliced CDS, or a ribosomal slippage.
`Parent`, then `Name`, stand in where there is no `ID`. `Name` comes last
because GFF3 does not require it to be unique, and two CDSes of one gene --
ebolavirus writes GP, sGP and ssGP under one gene name and one locus tag, and
SARS-CoV-2 writes ORF1a inside ORF1ab -- share it. The penalty code carries a
running codon offset across a CDS's segments, so grouping those together
would run one CDS's reading frame on into the next.

Two things upstream has are deliberately absent. `get_aa_insertions` is
post-alignment reporting and was the only caller of the translation
machinery, so dropping it drops that whole dependency. The test that
exercises how a dataset's `pathogen.json` and the CLI are merged into
`NextcladeInputParams` tests orchestration this crate does not carry; the
tests of the aligner's own parameter validation are kept.

## The command line

`src/bin/align.rs` aligns a query FASTA to a reference FASTA and writes the
result as aligned FASTA or as Stockholm, with the reference as the first row,
so the output is a multiple alignment anchored on it and ready for xrate.

```sh
make aligner            # or: cargo build --release
./target/release/align REFERENCE.fa QUERIES.fa \
  --gff ANNOTATION.gff3 --min-seed-cover 0.001 \
  --format stockholm --out OUT.stock
```

A sequence the aligner will not align is named on standard error with the
reason and left out, rather than losing the rest of the set.
`tests/tools/align-viral-sets.sh` in the repository root drives this over the
comparative sets and writes `../data/viral/alignments/`.

`--min-seed-cover` matters more than its name suggests. Its default of 0.33
is set for variation within a lineage; across a genus seeds cover 0.5-3% of
the query, so the default rejects most of it. Lowering the threshold admits
those sequences without degrading the alignments it then produces.

## WebAssembly

`make aligner-wasm` builds the `wasm` feature for `wasm32-unknown-unknown` and
runs `wasm-bindgen` over it, writing `pkg/`: a 360 KB `.wasm` and its
JavaScript bindings. `pnpm copy-xrate` in `jbrowse/packages/plugin-xrate`
copies those into the plugin, which loads them from a URL at run time as it
loads xrate's own wasm, and registers them as an `AlignmentSource`.

`src/wasm.rs` exposes one entry point, which takes the two FASTAs and a JSON
options object and returns the alignment as JSON:

```js
import init, { align_fasta } from './nextclade-align.js'
await init('./nextclade-align_bg.wasm')
const { names, rows, rejected, warnings } =
  JSON.parse(align_fasta(refFasta, queryFasta, JSON.stringify({ minSeedCover: 0.001, gff3 })))
```

## Verification

```sh
cargo test --release     # 163 tests: Nextclade's own, and this crate's GFF3 reader
```

Against Nextclade 3.30.0 itself, over the five comparative sets in
`../data/viral/sets/` -- 42 sequences, one reference per clade -- at
`--min-seed-cover` 0.33, 0.01 and 0.001, all fifteen runs agree on which
sequences align and on every aligned base. The WebAssembly build agrees with
the native one on the same fifteen.

## Using it from Rust

`pipeline::align_set` is the whole of what the command line and the
WebAssembly binding do: it aligns a set of records to one reference and
returns them in reference coordinates, with a rejected sequence recorded
rather than aborting the run. Below it, the aligner's own API:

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
