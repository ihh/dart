# Phylo-grammar analyses in JBrowse: design

This document specifies a family of JBrowse plugins that run xrate
analyses in the browser and show their results as genome tracks. The end
goal is **XDecoder in the browser**: finding RNA secondary structure within
protein-coding regions of viral genome alignments, with the predicted
structures, reading frames and substitution rates displayed in JBrowse. On
the way there, the same machinery gives a set of simpler analyses:

| Analysis | Question it answers | Model |
| --- | --- | --- |
| RNA structure viewer | What does this structure look like? | none: visualization only |
| Conserved and accelerated regions | Which regions evolve slower or faster than neutral? | phylo-HMM with rate classes |
| Lineage-specific acceleration | On which branch did a region speed up? | phylo-HMM with per-branch rate states |
| dN/dS | Is this gene under purifying or positive selection, and where? | codon models |
| RNA structure prediction | Is there a conserved structure here? | Pfold phylo-SCFG |
| XDecoder | Is there conserved structure *within* this coding region? | RNA-Decoder phylo-SCFG |

Further easy wins are listed in [Other analyses](#other-analyses).

**Target.** JBrowse 5, which the plugins are built and tested against
(`scripts/jbrowse-web.mjs` fetches the build they run in). The three RNA
visualization plugins are written to be separable from xrate altogether (see
`UPSTREAMING.md`), which also makes them the easiest part to move into
jbrowse-components.

**Test corpus.** Viral genomes, chosen so that each has a documented
structure inside a coding region to validate against:

| Virus | Reference | Structure in a coding region |
| --- | --- | --- |
| Poliovirus 1 (Mahoney) | `NC_002058` | the *cis*-acting replication element (CRE) in 2C |
| SARS-CoV-2 | `NC_045512.2` | the −1 frameshift element spanning ORF1a/ORF1b (Rfam RF00507) |
| HIV-1 (HXB2) | `NC_001802` / `K03455` | the Rev response element in *env* (RF00036); the *gag-pol* frameshift site |
| Ebolavirus (Zaire) | `NC_002549` | the GP editing site |
| Adeno-associated virus 2 | `NC_001401` | overlapping Rep/Cap reading frames; structure in the ITRs (outside coding, a negative control) |

Sequence sets for each come from NCBI Virus, or from a Nextclade dataset
where one exists (SARS-CoV-2). These are starting points, not a curated
benchmark; there is no published set of RNA-Decoder predictions to compare
against, so validation rests on the structures above plus the agreement
checks in [Validation](#validation).

- [What exists](#what-exists)
- [Architecture](#architecture)
- [The RNA structure plugin](#the-rna-structure-plugin)
- [The analyses](#the-analyses)
- [XDecoder](#xdecoder)
- [Performance](#performance)
- [Milestones](#milestones)
- [Decisions and open questions](#decisions-and-open-questions)

## What exists

- **xrate as WebAssembly** (`make wasm`), byte-for-byte the same results as
  the native program, about 1.5 times slower
  ([doc/WebAssembly.md](../doc/WebAssembly.md)).
- **`XrateRunner` and `XrateClient`** (`web/`): run xrate in a Web Worker
  with an in-memory filesystem, a fresh instance per run (about 0.1 s to
  start), with progress and cancellation.
- **`jbrowse-plugin-xrate`** (this directory): runs any grammar on a
  Stockholm alignment and adds its annotation (annotation rows, GFF, wiggle)
  to a linear genome view, mapping alignment columns to genome coordinates
  through a reference row, and is tested end to end in JBrowse Web.
- **Analyses**: RNA structure (Pfold), XDecoder, conserved and accelerated
  regions, lineage-specific acceleration, and dN/dS (both the global-ω model
  and the ω classes), each with a test that recovers a known answer from an
  alignment simulated from its own grammar, and an end-to-end check in
  JBrowse Web.
- **Grammars** for the analyses below, in `grammars/analyses/` (templates
  whose `&define`s an analysis fills in), validated by simulating
  alignments from them and scoring what they recover
  ([doc/grammars.md](../doc/grammars.md#analysis-grammars)); the older
  grammars are in `grammars/`, with known defects noted where they matter.

## Architecture

### Packages

`jbrowse/` is a pnpm workspace (`pnpm build` and `pnpm test` at its root
run every package's):

| Package | Contents |
| --- | --- |
| `packages/plugin-xrate` | the xrate plugin: any grammar, any options, plus the built-in analyses below, each a lazily loaded module with its own menu item and view. Its `src/core/` holds what the analyses share: running xrate (wrapping `web/xrate-runner.js` and `xrate-client.js`), alignments, coordinate mapping, windowing, conversion of xrate output to features, and the `Analysis` interface |
| `packages/plugin-rna-structure` | the visualization-only RNA structure viewer; does not depend on xrate |
| `packages/plugin-rna-arcs` | base pairs as arcs (`BasePairAdapter`, drawn by JBrowse's `LinearMarkDisplay` as `link` marks, which stand on the centres of the paired bases and never cross a nested pair); does not depend on xrate |
| `packages/plugin-rna-dotplot` | base-pair probabilities as a Hi-C-style triangle (`BasePairProbabilityAdapter` for JBrowse's Hi-C track); does not depend on xrate |

The shared code is a directory of `plugin-xrate`, not a package of its own,
because nothing else uses it: the two plugins meet only in the features
they exchange (a feature with a `structure` attribute, written by an xrate
analysis, is drawn by the RNA structure plugin), so neither imports the
other.

The analyses are modules of `plugin-xrate`, not separate plugins, because
each plugin bundle would otherwise carry its own copy of the 1.5 MB
WebAssembly program, and a browser caches copies at different URLs
separately. Modules are code-split, so an analysis costs nothing until it is
used, and a deployment can choose which ones appear (a plugin configuration
slot, `analyses`, listing the ids to show). If separately installable
plugins are wanted after all, each module can be built as its own entry
point that loads the WebAssembly from a shared, configured URL
(`xrateBaseUrl`); nothing below depends on the choice.

### The `Analysis` interface

Each analysis declares its parameters, which the shared view turns into a
form, and does its work in a `run` function, which calls xrate through an
`AnalysisRun` (in `src/core/run.ts`) and returns tracks and a summary:

```ts
interface Analysis {
  id: string                       // 'rna-structure', 'xdecoder', 'conservation', ...
  name: string
  description: string              // shown in the view
  alphabet: 'dna' | 'rna' | 'protein' | 'any'
  params: ParamSpec[]              // numbers, integers, booleans, choices, a grammar; with defaults and limits
  validate?(input: AnalysisInput, params: Params): string[]   // e.g. "not in frame"
  run(run: AnalysisRun, input: AnalysisInput, params: Params): Promise<AnalysisResult>
}

interface AnalysisInput { alignment: Alignment; reference: Reference }  // where the alignment is in the genome

class AnalysisRun {
  xrate(spec: RunSpec): Promise<RunOutput>         // one job: grammar, options, -wig/-gff, -t
  withTree(alignment): Promise<Alignment>          // estimates a tree if there is none
  windows(alignment, size, overlap, spec, { reference, onWindow }): Promise<...>  // see Windows
  partial(result: AnalysisResult): void            // results so far, while windows run
  commands: CommandRecord[]                        // the equivalent native command lines
}

interface AnalysisResult {
  tracks: ResultTrack[]   // features, per-column values, or base pairs (arcs or probabilities)
  summary: SummaryItem[]  // a table in the view
  commands: CommandRecord[]
  files: Record<string, string>   // inputs offered for download (grammars, the alignment with its tree)
}
```

The run function was a deliberate choice over a purely declarative
description (grammar, options, outputs): analyses differ in more than their
grammar and options (training, then annotating; likelihood-ratio tests;
reverse-complementing; turning codon positions into frames), and code says
this more plainly than a description language would. What all analyses
share (running jobs, windows, coordinate mapping, conversion of results to
tracks) lives in `src/core/`.

The view built for an analysis has an alignment source, the parameter form,
a Run button with progress and Stop, and, as results arrive, tracks in the
genome view and a summary panel.

### Alignment sources

Every analysis needs a column alignment of the region shown, with a row
for the reference genome, and a tree with branch lengths. Today the xrate
plugin gets them only from the user:

- the **xrate track** (`XrateAdapter`) reads a Stockholm alignment from a
  URL (`alignmentLocation`) or from its configuration (`alignment`); the
  tree is the alignment's `#=GF NH` line, or is estimated if the track's
  `args` include `-nj`. `referenceRow`, `refName`, `start` and `reverse`
  (or row names of the form `NAME/START-END`) map the reference row to the
  genome;
- the **analysis view** takes a pasted or opened Stockholm or aligned FASTA
  file, and the same reference settings; if the alignment has no tree,
  `run.withTree` estimates one with xrate (`-nj -obl`: neighbor-joining,
  then branch lengths by EM), once, and reuses it for every window.

The core (`src/core/`) keeps the mapping from alignment columns to
reference coordinates (columns where the reference has a gap map to no
position) and handles the reverse strand. Gaps are missing data to xrate's
substitution models, so an alignment anchored on the reference, with the
insertions relative to the reference left out, loses nothing that an
annotation of reference positions uses.

#### Other plugins that hold alignments and trees

- **[jbrowse-plugin-msaview](https://github.com/GMOD/jbrowse-plugin-msaview)**
  shows protein alignments and trees in their own view, linked to a
  transcript in the genome view (a column lights up its codon). From a
  gene, it finds homologs (NCBI orthologs, PANTHER, UniRef clusters, or a
  phmmer or BLAST search at the EBI) and aligns them, at the EBI (Clustal
  Omega, MUSCLE, Kalign or MAFFT, which also return a guide tree) or in the
  browser (each sequence aligned pairwise to the query with BLOSUM62, and
  the pairs merged on the query); it also opens FASTA, Stockholm or Clustal
  files and Newick trees, and shows values per column (`columnTracks`).
  Other plugins can launch it through an extension point.
- **[jbrowse-plugin-mafviewer](https://github.com/GMOD/jbrowse-plugin-mafviewer)**
  shows whole-genome alignments (`BigMafAdapter`, `MafTabixAdapter`,
  `BgzipTaffyAdapter`) as tracks in reference coordinates, with a Newick
  tree (`nhLocation`) drawn beside the rows. Its `MafGetSequences` RPC
  method returns a region as one aligned row per species, in the order of
  the adapter's `samples`; the reference's own row is not among them,
  because the adapters keep it as the feature's `seq`.

msaview is built around proteins; mafviewer around alignments made
elsewhere. Neither builds a nucleotide alignment, and a protein alignment
is the wrong thing for a viral genome or for dN/dS, which need nucleotide
alignments whose gaps fall in whole codons inside genes.

#### Sources

`core/alignmentSource.ts` is the extension point. Given the region, the
reference sequence and the gene annotations the view holds, a source returns a
reference-anchored alignment, optionally a tree, and its provenance, which is
the cache key and the track description. A source may decline a request it
cannot answer, so one that needs an annotation or knows only one organism is
simply not offered. Stockholm and Newick are the interchange formats, so any
tool, in the browser or remote, can be a source.

The near-term path and the research path are separate, deliberately. The
analyses run on Nextclade's aligner (3), which is extracted as
`third_party/nextclade-align/`, registered as a source, and used to precompute
`data/viral/alignments/`. VIRULIGN (4) is the published codon-correct
comparator any new aligner has to beat. The pair HMM of (2) is a research
project on its own clock, and nothing that has to ship depends on it.

In order of value for the effort:

1. **Files** (as today), plus **mafviewer tracks**: a region of a MAF,
   BigMaf or TAF track through `MafGetSequences`, with the track's tree.
   Whole-genome alignments (UCSC's, Cactus) then work with every analysis,
   with no aligning in the browser. Built; see [Whole-genome alignment
   tracks](#whole-genome-alignment-tracks).
2. **A protein aligner of our own, codons threaded back.** There is no
   aligner anywhere in the JBrowse ecosystem to repurpose: JBrowse reads and
   draws alignments, and does not compute them. In `react-msaview` 13.5.0
   (checked by unpacking it) `BLOSUM62` is imported by exactly two modules,
   `similarityColors.ts`, which shades a residue by its average similarity
   to the rest of its column, and `neighborJoining.ts`, which builds a tree
   **from an alignment it is given**. There is no dynamic programming in the
   package at all — no traceback, no gap-open or gap-extend penalty, no
   alignment entry point.

   What msaview does give is worth having, and it is the other half of what
   xrate needs: `msa-parsers` reads Stockholm, which is xrate's own format,
   so output can go straight back to the viewer; `neighborJoining.ts`
   supplies the `#=GF NH` tree that every grammar needs, which is one of the
   jobs the design otherwise wanted FastTree for; and the viewer draws an
   alignment beside that tree, which is the natural display for all of
   these analyses.

   So the aligner itself has to come from somewhere. Writing a compact
   progressive protein aligner — profile alignment with affine gaps over
   BLOSUM62, the codons threaded back as PAL2NAL does — is a few hundred
   lines, has no toolchain and no CDN behind it, and on viral proteins of a
   few thousand residues runs in milliseconds. Against the measured
   divergence of the test corpus (see `data/viral/sets/README.md`: a median
   11-mer Jaccard near 0.01, about 65–70% nucleotide identity) protein-level
   alignment is not a convenience but a requirement, because a nucleotide
   aligner has too little signal at that range. It says nothing about the
   non-coding parts, which still have to be aligned as nucleotides
   separately, and that is where the structural features of three of the
   five test cases live.
3. **Nextclade's aligner, extracted.** *This is what the analyses use.* A
   banded affine alignment to the reference whose gap-open penalty is lower
   at codon boundaries inside genes and higher out of frame, with gaps pushed
   outside genes, so indels in coding sequence prefer codon boundaries;
   insertions are left out and reported, so the result is
   reference-anchored. Nextclade is **MIT**,
   so nothing about the licence constrains us.

   It lives in `third_party/nextclade-align/`, a standalone crate: `src/align/` and
   `src/alphabet/` taken from Nextclade 3.30.0 and kept byte-identical so a
   later release can be diffed against them, with a 260-line `src/gene/`
   written here in place of upstream's feature graph, since the penalty code
   reads only each CDS segment's range and strand. `make aligner-wasm` builds
   it for the browser, where the plugin loads it as it loads xrate's own
   wasm; `make aligner` builds the command line that precomputes
   `data/viral/alignments/`. Both agree with the Nextclade binary on every
   aligned base. `third_party/nextclade-align/README.md` has the provenance and the
   verification.

   A curated dataset is not needed: a reference FASTA alone aligns, and a
   GFF3 annotation on top of it makes the penalties frame-aware. Supplying
   the annotation moves 5–13% of residue positions, almost all of them inside
   coding sequence, and consolidates the indels there: over the five sets it
   turns 11 295 gap runs into 8 542 and raises the median gap from 3 bases to
   4. It shifts the fraction of gap runs that fall in frame from 27.5% to
   31.0%, which against a gap-length distribution where half the runs are
   three bases or shorter is a preference rather than a constraint;
   `data/viral/alignments/README.md` has the per-set figures. Where a
   Nextclade dataset does exist for the virus, its reference tree also gives
   a placement for each sequence.

   Measured on the five comparative sets, one reference per clade and no
   dataset — only `--input-ref`, so no annotation:

   | set | aligned | identity | gap fraction |
   |---|---|---|---|
   | `betacoronavirus` | 10 of 10 | 68.5-81.2% | 0.0-14.0% |
   | `dependoparvovirus` | 8 of 8 | 71.7-83.4% | 0.0-15.0% |
   | `enterovirus` | 9 of 10 | 65.9-71.7% | 0.0-9.7% |
   | `filovirus` | 10 of 10 | 68.4-73.8% | 0.0-19.2% |
   | `lentivirus` | 4 of 4 | 70.4-71.1% | 5.5-13.4% |

   The committed alignments, which do carry the annotation, are tabulated in
   `data/viral/alignments/README.md`.

   **`--min-seed-cover` has to be lowered.** Its default of 0.33 is set for
   variation within a lineage; across a genus the seeds cover 0.5-3% of the
   query, so the default rejects almost everything. At 0.01 the sets align
   36 of 42, and at 0.001 all but `rhinovirus-C`, whose seeds cover 0.56% of
   poliovirus. Identity does not fall as the threshold does — `hcov-oc43`
   aligns at 69.2% once admitted — so the threshold gates whether a sequence
   is attempted, not whether the result is sound. The plugin's source
   defaults to 0.01 and the precompute runs at 0.001.

   Extracting the aligner rather than shipping the crate is what keeps this
   small. `packages/nextclade/src/align/` is about 4 200 lines, and the
   naive transitive closure of its imports is 122 files and 24 000 lines,
   reaching the feature graph, the tree, the QC rules and the dataset
   machinery; the items it actually uses are seven. The extracted crate
   builds to a 360 KB wasm module against the CLI's 15 MB. The CLI also reads
   its dataset-server URL at compile time through `dotenvy_macro::dotenv!`,
   so it needs a `.env` (the repository ships `.env.example`) to build at all
   — a packaging detail of the CLI that the aligner module does not share.
4. **VIRULIGN, compiled.** [VIRULIGN](https://doi.org/10.1093/bioinformatics/btz128)
   is a C++ codon-correct aligner written for viruses, and it is the
   closest in spirit to what these analyses want. **The build is easy and
   the licence is the problem.** The build: plain CMake (`cmake ../
   -DCMAKE_BUILD_TYPE=Release; make`), about ten source files plus three
   vendored subdirectories (`libseq`, `mxml`, `mxml-utils`), and no
   third-party library named anywhere in the build files — no Boost, no Wt,
   no OpenMP, no threads. The only Emscripten questions are whether the
   vendored code uses anything unsupported and that it reads its XML
   orientation and annotation files at runtime, which means mounting them
   in the virtual file system. That is a small job. The licence: VIRULIGN
   is **GPL-2.0**, JBrowse is Apache-2.0, and the two are incompatible, so
   VIRULIGN cannot be linked into an Apache-2.0 plugin bundle. What keeps
   it usable is running it as what it is — a separate command-line program,
   invoked over a shared virtual file system, as under Aioli below — rather
   than linking it in. dart's own dual licence (`GPL-2.0-only OR
   Apache-2.0`) means xrate can be the Apache-2.0 side of that boundary.
   This ordering is also why it is third: the work is not the port, it is
   getting the packaging right.

   The build is verified here: plain CMake, no patches, no missing
   dependencies. So is its reach. Run against the shipped HXB2 *pol*
   reference, VIRULIGN aligns **two of the four** sequences of
   `data/viral/sets/lentivirus.fa`; HIV-2 (NC_001722) and SIV (NC_001549)
   are rejected with `Frameshift error`, and the sequence is dropped from
   the output rather than aligned imperfectly. Raising `--maxFrameShifts`
   from its default of 3 to 10 or 30 changes nothing, so this is the
   algorithm and not a setting. That is the measurement that justifies (2):
   a reference-anchored codon aligner rejects what it cannot read in frame,
   where a model that infers the frame treats a frameshift as something to
   report.
5. **Trees**: neighbor-joining by xrate is quick but crude, and FastTree
   gives approximately-maximum-likelihood trees for far more sequences.
   Built; see [Trees](#trees).
6. **Genes, by way of msaview**: msaview displays an alignment and builds a
   neighbor-joining tree from it, so it both consumes xrate's own format and
   supplies the `#=GF NH` tree a grammar needs. Built, in both directions;
   see [The alignment itself, through
   msaview](#the-alignment-itself-through-msaview).

#### Whole-genome alignment tracks

`XrateAnalysisView/mafAlignment.ts` takes a region of a mafviewer track and
gives back an alignment, which goes into the view's alignment field as
Stockholm, exactly where a pasted or opened file goes. Nothing is aligned:
the track holds an alignment in the reference's coordinates already, which
is the shape the analyses want. The view offers "From alignment track…"
whenever the session has such a track, and takes the region from the
restricted region if one is set and from the visible one otherwise.

mafviewer need not be installed. Its adapter types and RPC methods are named
as strings and looked for in the session, so without it `mafTracks` answers
with nothing and the button does not appear. The plugin does not depend on
it.

What the RPC is asked for matters in two places.

- `showAllLetters: true`. The default writes a `.` wherever a species
  matches the reference, which is how the track is drawn and is not a
  sequence: xrate would read those columns as gaps.
- `includeInsertions: false`. Every column is then one base of the
  reference, so a column is a genome position and the result tracks need no
  mapping beyond the one they already do. Insertions relative to the
  reference are dropped, which is the cost.

The reference's own row is not in the RPC's answer, because the adapters
keep it as the feature's `seq`; it is fetched from the assembly with
`CoreGetSequence` and put first, named `refName/start-end` so the view reads
the reference position off it as it does for a file. A species the region
has no alignment for comes back as a row of gaps, which tells the analyses
nothing and leaves a tree a branch it cannot place, so those rows are
dropped and the summary says which. Species names are made into names
Stockholm can carry: whitespace becomes `_`, duplicates are numbered, and a
name shaped like coordinates gets a `_` so it is not read as a reference
position.

The track's tree is used only when its leaves are exactly the rows that are
here (`treeFitsRows`): `nhLocation` names the tree of the whole alignment,
and a region some species are absent from needs one estimated instead. The
adapter's default `nhLocation` is the placeholder `/path/to/my.nh`, which is
not a file, so it is not taken for one.

#### Trees

Every analysis needs a tree, and `core/run.ts` estimates one when the
alignment has none. `core/treeSource.ts` is the extension point: a source
offers a **topology** for an alignment, and declines the ones it cannot
improve on. xrate then fits the branch lengths (`-obl`).

The branch lengths are the point of that split. A source's own come from its
own model, not from the grammar the analysis is about to run, and using them
as they stand is worse than doing nothing. On `data/xrate/Purine.stock` (37
sequences, 104 columns), scored with `grammars/rev.eg`:

| Tree | Inside score |
| --- | --- |
| xrate `-nj -obl`, which is what runs without a source | −5067.43 bits |
| FastTree topology, xrate `-obl` branch lengths | **−4690.81 bits** |
| FastTree topology and FastTree branch lengths | −7546.03 bits |

So the topology is worth 376.6 bits here, and it is only collected if the
lengths are refitted. The run summary names the source and says that the
lengths are xrate's.

**FastTree** (`tree/fastTreeSource.ts`, `third_party/fasttree/`) is
FastTree 2.2.1 as one self-contained C file, built to WebAssembly by `make
fasttree-wasm` (241 kB). It declines an alignment of fewer than four
sequences, which have no topology to find. The rows go to it under
placeholder names, and the real names go back into the Newick afterwards: a
name out of a Stockholm file may hold characters Newick gives a meaning to,
and a tree xrate cannot read is worse than no tree. It is run with
`-nosupport`, since support values are node labels that xrate's Newick
reader has no use for.

It is **not part of the default build**, and that is a licensing decision,
not a packaging one: FastTree is GPL-2.0-or-later with no permissive
alternative, and xrate is dual-licensed GPL-2.0-only **or** Apache-2.0, so a
build of the two together can only be conveyed under the GPL. So the source
reports itself unavailable when the artefact is absent and the analyses fall
back to xrate's own tree; `scripts/copy-xrate.mjs` copies it only if it is
there, and says what including it means. See `third_party/fasttree/README.md`
and the root `LICENSE`.

#### The alignment itself, through msaview

Every analysis reads alignment columns and reports on the genome, through
the reference row. That loses the columns the reference has a gap in: they
have a result and no genome position. [react-msaview](https://github.com/GMOD/react-msaview) draws the alignment
itself, so it is where those columns can be seen, and `msa/` goes both ways.

**Results out.** `msa/columnTracks.ts` turns an `AnalysisResult` into
react-msaview `columnTracks`, whose marks are the result tracks' own kinds:
`values` becomes a `bar`, `features` a `features` track, and base pairs
`link` arcs. The coordinates are alignment columns, 1-based and inclusive,
which is what xrate worked in; so `valuesTrack` and `basePairsTrack` keep
the per-column data beside the mapped data (`columnValues`, `columnPairs`),
and a features track needs nothing new, since each feature already records
the columns it was found in. A probability track is capped at the strongest
`MOST_ARCS` arcs, and says so rather than quietly dropping the rest.

`msa/msaView.ts` sends them, to a view that is open (`setColumnTracks`) or
to a new one, through the `LaunchView-MsaView` extension point. Nothing
about a column track says which alignment it is for, so sending to an open
view first checks that it is showing the one the analysis ran on: the same
number of columns, and at least one row name in common.
`extensionPointCallbackCount` is how the button knows msaview is installed:
nothing here imports it, and the members used are the ones its model
documents for other plugins, read structurally, so the plugin compiles and
the buttons stay hidden without it.

One trap is worth recording, because getting it wrong is silent. A launch
spec's `query` row sets `relativeTo`, which is what makes the ruler and
tooltips read the reference row's numbering — and it is also the row of
every column track that names none, so an unqualified track's column
numbers would be read as residues of that row. A spec naming a `query`
therefore writes `row: null` on each track, which is how a track opts back
out to alignment columns. `rowCoordinates` does not help: it renumbers what
the ruler and tooltips show, while layer positions stay residues of the row.

**Alignment in.** An open MSA view is an alignment source: `rowSequences`
is the rows it displays and `treeNewick` the tree it draws, which is the
neighbor-joining tree it built itself when no tree file was given. So a
gene's homologs, aligned and shown there, become an xrate analysis without
a file passing through the disk. The reference row is read from
`NAME/START-END` coordinates in a row name where there are any.

#### biowasm and Aioli

[biowasm](https://github.com/biowasm/biowasm) has already compiled most of
what these sources need: FastTree (2.1.11, 2.2.0), Kalign (3.3.1, 4.0.0),
MAFFT (7.520), minimap2 (2.22, 2.31), MUSCLE (3.8.1551, 5.1.0), trimAl,
tn93, HyPhy (2.5.57), Nextclade (3.30.0), and `cawlign` (0.1.0), which is
itself a codon-aware aligner to a reference and so is worth trying beside
Nextclade. IQ-TREE is not among them. HyPhy is useful for a second reason: it gives an
independent dN/dS implementation to compare xrate's ω against — though the
established comparator is **PAML**, not HyPhy. Heger, Ponting and Holmes
([2009](https://doi.org/10.1093/molbev/msp080)) implemented a Goldman–Yang
codon model in xrate (it is `grammars/nielsen-yang.eg`, through the Scheme
library's `xrate-NY-grammar`) and reported that xrate's parameter estimates
agree with PAML's. So a published baseline already exists for the codon
models, and reproducing it matters more than adding a new comparison; HyPhy
is a second opinion rather than the reference.

Aioli is the loader. One web worker hosts every module; a PROXYFS virtual
file system is shared across them, so one tool's output is the next tool's
input, and local files are mounted through WORKERFS without being read into
memory. What it asks of a module is modest — Emscripten `-s MODULARIZE=1`,
and a program driven as a command line (`CLI.exec("fasttree -nt in.fa")`).

How restrictive is that for us? Not very, and not where it first appears:

- **xrate already is a command-line program that reads and writes files**,
  which is exactly Aioli's shape, so nothing about the model or the
  grammars resists it.
- **The single worker is the real constraint**: every tool in it runs one
  at a time, so a long xrate window would block the aligner behind it. The
  worker pool in [Running, caching and cancelling](#running-caching-and-cancelling)
  exists precisely to overlap those.
- **Our own module does not fit Aioli's conventions**: the xrate build uses
  JSPI, and the WebGPU path in `doc/WebGPU.md` assumes our own module
  setup. Aioli loads a MODULARIZE'd module and calls it synchronously.

So the plan is two modules, not one: **xrate keeps its own module and its
own worker**, and biowasm's tools run under Aioli in theirs, the two
exchanging Stockholm and FASTA text. That costs a copy of a few kilobytes
per window, which is nothing beside the DP. Publishing an xrate recipe to
biowasm (a `biowasm.json` entry plus `tools/xrate/compile.sh`, built with
their Emscripten version in their Docker image) is worth doing later for
citability and for other people's pipelines — it is not a dependency of any
of this, and it would mean giving up JSPI.

The windows, priorities and saved results (below) apply to the alignment
and tree steps as to xrate's runs: their results are keyed by a hash of
their inputs.

### From xrate output to tracks

| Output kind | Track |
| --- | --- |
| `segments` | `FeatureTrack`: one feature per run of identical labels in an annotation row (for example `#=GC CONSERVATION`), named and colored by label |
| `quantitative` | `QuantitativeTrack` (`LinearWiggleDisplay`): a wiggle file, or an annotation row mapped to numbers |
| `structure` | the predicted base pairs as arcs (a `FeatureTrack` of `link` marks, shaded by probability, holding its pairs in plugin-rna-arcs' `BasePairAdapter` where that plugin is installed and as features otherwise); every base pair above a probability threshold as a Hi-C-style triangle (a `HicTrack` with plugin-rna-dotplot's `BasePairProbabilityAdapter`); and a `FeatureTrack` of structured regions, each with attributes `structure` (dot-bracket) and `sequence`, which the RNA structure plugin draws. Both adapters take the same inline data: `refName`, and `pairs` as `[i, j]` or `[i, j, p]` (0-based genome positions, *i* < *j*). |
| `summary` | a label-and-value list in the view: scores, fitted parameters, test statistics |
| `tables` | tables beside the summary, for results that belong next to each other rather than along the genome: the rounds of a training run, and the parameters it moved |

Tracks hold their features inline (a `FromConfigAdapter` in the track's
configuration), so a saved session reopens without running xrate again.
Each track's metadata records what produced it: the analysis and its
parameters, the grammar's text or its name and checksum, xrate's version,
and the alignment's checksum, and the summary panel shows the equivalent
`xrate` command lines, so that any result can be reproduced with the native
program.

### Windows

Phylo-SCFGs take time proportional to the cube of the alignment length,
unless the span of structures is limited with xrate's `-l` option, which
makes time and memory grow linearly (see [Performance](#performance)). Even
then, a genome-length alignment needs more memory than a browser gives one
worker. So long alignments are cut into overlapping windows, run in
parallel workers (`navigator.hardwareConcurrency - 1` of them), and the
results are merged:

- window *k* covers columns [*kS*, *kS* + *W*) with step *S* = *W* − *O*,
  and its *core* is the middle part, [*kS* + *O*/2, *kS* + *W* − *O*/2);
- per-column outputs (annotation rows, wiggles) are taken from the window
  whose core contains the column;
- a structured region, or a base pair, is kept from the window whose core
  contains its midpoint, and only if it lies entirely inside that window;
  the overlap *O* must be at least the maximum structure span (`-l`).

HMM analyses don't need windows, except to spread long alignments over
several workers (the same scheme, with a small overlap).

**The overlap is not a parameter**: it follows from the grammar and a
tolerance ε, which is. `core/mixing.ts` reads a macro-expanded grammar,
classifies it by the five classes of
[doc/Windowing.md](../doc/Windowing.md#which-situations-are-safe) (what its
productions emit, whether any emits a column on each side of the nonterminal
it continues from, whether any has two nonterminals on its right), and for a
regular grammar finds λ₂, the second eigenvalue of its column-to-column
transition matrix, by power iteration on mass-zero row vectors. Then

| Class | Overlap | What the summary says |
| --- | --- | --- |
| one emitting state (every point-substitution model, `dnds-m0.eg`) | 0 | *exact* |
| several states, one column each (`conservation-acceleration.eg`, `lineage-acceleration.eg`, `dnds-classes.eg`) | 2 ln(1/ε)/ln(1/λ₂) | the mixing rate it came from |
| pair emissions or bifurcations, with a band *L* (`pfold.eg`, `XDecoder.eg`) | 2 *L* at ε = 0.1, 4 *L* at ε = 0.01 | that the rule is measured, not proved |
| pair emissions and no band, or states tied to the column index (`site_specific*.eg`) | — | the run is refused |

An analysis that trains before it annotates gets λ₂ for nothing: `xrate -t`
writes the grammar fully expanded with its fitted parameters, so the mixing
rate the plugin uses is the fitted one rather than the template's. This
matters, because the overlap is very sensitive to `stay` near 1 — ε = 0.01
needs 456 columns at `stay` = 0.98, 916 at 0.99 and 9,206 at 0.999 — which
is why a fixed default would be either wrong or wasteful. For all three
analysis grammars the transition matrix is `stay`·*I* + `jump`·**1** *q*ᵀ, so
λ₂ *is* `stay`; the plugin computes it anyway, and falls back to the named
parameter if the productions cannot be reduced to a matrix.

λ₂ is a safe bound and not a tight one: the measurements in
doc/Windowing.md found the error decaying 5 to 7 times faster, because with
informative columns the decay is a cliff at the end of the hidden state's
segment rather than geometric. The summary says so, and no tolerance finer
than about 1% is offered, because xrate normalizes its posteriors only
approximately (it writes some above 1).

**Windows of a codon grammar must fall in frame.** A codon grammar reads its
window three columns at a time from the window's first column, so a boundary
off frame is not an approximation but the wrong reading frame for every
codon in the window. `planWindows` therefore takes a *stride*, which
`core/mixing.ts` sets from the columns one of the grammar's productions
emits, and rounds every start, end and core boundary to it.

Windows in view run first. Given where the alignment is in the genome,
`AnalysisRun.windows` gives each window's job a priority, its distance in
bases from the regions shown in the session's linear genome views (0 if it
overlaps one). The worker pool's queue asks for the priorities each time a
worker comes free, so scrolling the view while an analysis runs changes
which windows run next. Results are shown as windows finish: the analysis
merges the windows done so far (the same ownership rules, with the columns
of unfinished windows left empty) and the view updates its tracks' inline
data in place, at most every 1.5 seconds.

### Running, caching and cancelling

Runs go through one pool of workers per page, shared by all analysis
views. Each window is a job; progress counts jobs done, and how many came
from saved results.

xrate is deterministic, so a job's result is saved in IndexedDB, keyed by a
SHA-256 hash of the build of xrate (hashed at build time), the command line
and every input file (the alignment or window, which carries its tree, and
the grammar). Rerunning an analysis, reopening the page, or changing a
parameter that leaves some jobs unchanged reuses their results. Only
successful runs are saved; the least recently used are dropped beyond
256 MB; the view has a checkbox to turn reuse off and a button to clear the
saved results. A job can opt out (`cache: false`) if it is not
deterministic. Where the Web Crypto API is missing (a page served over plain
HTTP from another computer), jobs run uncached.

Stop terminates the workers (as `XrateClient` does), and the jobs still
waiting are dropped.

Grammars can contain Scheme, which runs inside the worker, with no access to
the page or the network. Even so, a session that names a grammar URL runs
that grammar's code; the view shows the grammar's source before the first
run of a grammar that did not come with the plugin.

### Training, and running on a region

Annotation runs a fixed model; training fits one. Both are available for any
grammar, not only the ones an analysis ships, because what makes a grammar
worth training is rarely known in advance.

**The training analysis** (`src/analyses/training.ts`) takes any grammar —
one from the library, a file the user opens, or text typed into the view —
and runs `xrate -g G -t trained.eg -tlog training-log.eg`. It reports a
table of EM rounds, each with its log-likelihood in bits and the fractional
improvement, and a table of the parameters training moved, from their
starting values to the trained grammar's. Both the trained grammar and the
log of every round are offered for download.

The rounds table marks what xrate warns about rather than hiding it: a round
where the log-likelihood fell, which EM should never do, and a round whose
rate-matrix counts came out negative and were clamped, which biases that
round's estimates upwards. A run that ends on either has not converged, and
the view says so in its summary.

Two facts about what xrate writes shape the tables. `-tlog` holds one
grammar per round, the first being the grammar the run started from, so
round *i*'s log-likelihood and round *i*'s grammar line up. The trained
grammar is not the last of them: xrate takes one further maximisation step
after the last round's expectation step and writes that, so the trained
column comes from `trained.eg` and not from the log.

**Training a grammar with base-pairing rules is bounded by a column limit.**
Such a grammar costs O(L²) memory and O(L³) time to train, and the banding
that makes *annotation* of a long alignment tractable (`-l`) does not rescue
training: a window's expected counts are not the alignment's, and EM sums
them over the whole alignment every round. The analysis therefore refuses a
base-pairing grammar on more than 500 columns, naming the limit and asking
for a region; the shipped XDecoder analysis trains only its base-pair
probabilities, on a sample of windows.

**Running on a region.** Any analysis view can be restricted to a stretch of
the genome: with its own "Restrict to the visible region" button, from the
rubber-band menu, or from a feature's context menu, using the feature's
extent. The menus come from `src/menus.ts`, which adds them with JBrowse's
`addViewMenuItems` and `addDisplayMenuItems`: the genome view's
`rubberBandLaunchMenuItems`, and the `contextMenuItems` of
`LinearBasicDisplay`, the one display that draws the gene tracks an analysis
starts from. A feature's extent is its `wholeSpan`, the gene's own, since the
transcripts drawn for it cover less when `transcripts.mode` collapses them.
The selection itself is read with the view's `getSelectedRegions`, which turns
the two offsets into regions and splits a selection that spans more than one
displayed region. A region carries the assembly it was read on, so the view
runs on that one rather than on the session's first. A region either opens a
view already restricted to it or is sent to a view that is open.

A restriction is applied before the analysis runs, by cutting the alignment
down to the columns the region covers and moving the reference's start to
the first residue that survives (`restrictToRegion` in
`src/core/alignment.ts`). The analysis then sees a shorter alignment and
proceeds exactly as it would on a whole one, windowing, caching and
cancelling included, rather than there being a second path through the code.
Columns where the reference has a gap are kept when they lie between two of
its residues, because they are part of the alignment of that stretch.

**The grammar library** is `grammars/`, served from the plugin's
`dist/grammars/` and fetched one grammar at a time: the library is 1.6 MB
and a session uses one grammar of it. Which grammars are in it is decided by
running xrate over `grammars/`, not by a hand-kept list —
`tests/tools/grammar-library.py` keeps those that load and expand against an
alignment and that declare a grammar block, which leaves out the alphabet
files and chain fragments, and records the result in `grammars/library.json`
for the plugin's build step to read. The view works out each grammar's class
and parameters from its text, with the same code the windowing path uses.

### Two options the analyses lean on

Both are general rather than XDecoder-specific, and a run that names neither
is unaffected by them.

**Constraining an annotation row.** xrate reads a grammar's annotation from
the `#=GC` row of the same name whenever the input alignment carries one: a
state may emit a column only where the state's label for that row matches the
row's character there, and `.` matches any state. So a row can pin some
columns and leave the rest free, which is what lets a reading frame taken from
a CDS track reach XDecoder's `RdFrame` without a grammar written for it. The
filter is on (state, column) pairs, which is where the per-column emission
cache already lives, so it costs nothing to evaluate.

`--constrain [ROW=]TAG` says where the row comes from. `ROW=TAG` takes it from
`#=GR ROW TAG`, one sequence's own annotation, which makes the run identical to
one whose input carried that annotation as `#=GC TAG`; a bare tag checks only
that the row is there, so a constraint that was asked for and not supplied
stops the run rather than passing unnoticed.

**Loading a subset of parameters.** `--params FILE` reads any grammar file and
copies into the loaded grammar, **by name**, the value of every parameter that
exists in both, leaving the rest alone; `--freeze-params` keeps those out of
subsequent training. Because xrate writes the grammars it fits in the format it
reads, the output of one run is the parameter source for the next, with no new
file format and no new syntax, and a grammar can be seeded from a related one —
a fitted `jukescantor.eg` feeding a bigger model's equilibrium frequencies,
say.

The conservation analyses reach a neutral model fitted elsewhere without it:
their templates hold that model's parameters in `const-pgroup` and `const-rate`
blocks, so reading the six numbers out of the fitted grammar and substituting
them into the templates' `&define` lines both places them and holds them there.
`--params` is for the general case, where the parameters to carry over are not
known in advance.

## The RNA structure plugin

A visualization-only plugin that draws RNA secondary structures for
features that carry one. It does not depend on xrate: structures can come
from any annotation (Rfam/Infernal output, tRNAscan-SE, RNAcentral), and
the xrate analyses that predict structure produce features in the form it
reads.

### Where structures come from

A feature has a structure if it has an attribute named `structure`,
`secondary_structure`, `dot_bracket`, `ss` or `SS_cons` (configurable).
Notation is read leniently: dot-bracket with `()[]{}<>` for nested and
pseudoknotted pairs, WUSS (Rfam's notation, including `Aa` pseudoknots and
`:,_-~` for unpaired), and xrate's annotation rows (`<>` for pairs; `.`, `_`,
`,`, `-` for unpaired). The sequence comes from a `sequence` attribute if
there is one, or else from the reference genome (reverse-complemented on
the minus strand). A feature with an RNAcentral identifier (`URS...`) needs
neither: its diagram is precomputed.

### Drawing

| Renderer | Needs | Gives |
| --- | --- | --- |
| Built-in layout | nothing (works offline) | an SVG drawn in the browser: loops as circles, helices as ladders (a "radiate" layout), or an arc diagram for long structures |
| R2DT | network access to EBI | a standard, template-based layout ([Sweeney *et al.* 2021](https://doi.org/10.1038/s41467-021-23555-5)) |
| RNAcentral | network access, a URS identifier | R2DT's precomputed diagram |

The built-in layout is the default, because it draws exactly the structure
the feature carries and needs no network. R2DT draws the families in its
template library (rRNA, tRNA, RNase P, Rfam families) in their
community-standard layouts, which the built-in layout cannot match. Its
service ([EMBL-EBI Job Dispatcher](https://www.ebi.ac.uk/Tools/common/tools/help/),
as used by [r2dt-web](https://github.com/RNAcentral/r2dt-web)) takes:

- `POST https://www.ebi.ac.uk/Tools/services/rest/r2dt/run` with form fields
  `email` (required by EBI: the plugin asks the user for theirs once, and
  never sends one otherwise), `sequence` (FASTA; a third line with a
  dot-bracket structure, as r2dt-web sends it, asks R2DT to draw that
  structure rather than predict one from a template), and optionally
  `template_id`;
- `GET .../status/{jobId}` until `FINISHED`;
- `GET .../result/{jobId}/svg` (and `json`, `tsv`, `fasta`).

RNAcentral's diagrams come from `https://rnacentral.org/api/v1/rna/{URS}/2d/`
(a JSON object whose `data.layout` is the SVG). R2DT is the right renderer
for known families; for structures predicted by xrate it is useful with the
dot-bracket line, which keeps the predicted pairs.

### Where diagrams appear

- **The feature details panel**: a "Secondary structure" section with the
  diagram, for any feature with a structure (through the
  `Core-extraFeaturePanel` extension point).
- **An RNA structure view**, opened from a feature's context menu or the
  Add menu (with a pasted sequence and structure): a larger, zoomable
  diagram with a choice of renderer, base-pair probabilities as colors when
  the feature has them (a `pair_probabilities` attribute), positions
  numbered in genome coordinates, and hovering a base highlighting its
  position in the genome view.
- Download as SVG, copy the dot-bracket, open in
  [RNAcanvas](https://rnacanvas.app) (from R2DT's JSON output).

## The analyses

Each analysis below says what it estimates, from which grammar, what it
needs, and what it shows. All work on DNA or RNA alignments unless stated.

### Conserved and accelerated regions

*Which columns evolve more slowly (conserved) or faster (accelerated) than
the neutral rate?*

- **Model**: a phylo-HMM in the manner of PhastCons, extended with faster
  classes. A neutral substitution model
  (`grammars/analyses/neutral-hky85.eg`, HKY85) is first trained on the
  whole alignment (or on a set of neutral sites, such as fourfold-degenerate
  sites); its parameters fill the `&define`s of
  `grammars/analyses/conservation-acceleration.eg`, whose five classes scale
  it by ρ = 0.1, 0.3, 1, 3 and 10. Training estimates the class frequencies
  and the probability of staying in a class; the ρs are fixed.
- **Outputs**: the posterior probability of the conserved and of the
  accelerated classes and the posterior mean rate per column (wiggles
  `Conserved`, `Accelerated`, `MeanRate`), and segments of the most likely
  class (annotation row `RATE`).
- **Needs**: a tree (estimated if absent). Fast: on 5,000 simulated columns
  of 12 sequences, training and annotating take 3.7 s, annotating alone
  1.4 s; the class is right for 95% of columns, and the `Conserved` and
  `Accelerated` tracks separate the classes with an AUC of 0.997 and 0.999
  ([doc/grammars.md](../doc/grammars.md#analysis-grammars) has the
  validation).
- **Implemented** as `analyses/conservation.ts`. The neutral model is trained
  on the whole alignment in one job (`analyses/neutralModel.ts`), then the
  phylo-HMM, then the alignment is annotated with the *trained* grammar,
  which is both what sizes the windows (see [Windows](#windows)) and what
  makes every window use the same model. Annotating with the grammar `-t`
  wrote gives byte-for-byte the same rows and wiggles as training and
  annotating in one run. Its test simulates 1,000 columns of 12 sequences
  from the grammar with `stay` = 0.97 and recovers the class of 95% of
  columns, the conserved/neutral/accelerated group of 98%, an AUC of 1.00 for
  both tracks, and `stay` = 0.979.

### Lineage-specific acceleration

*On which branch of the tree did a region's rate change?*

- **Model**: a phylo-HMM in the manner of DLESS
  (`grammars/analyses/lineage-acceleration.eg`): a conserved state, a
  neutral state, and for each named branch a state in which that branch is
  accelerated and the others conserved (*B* + 2 states for *B* branches),
  using hybrid chains that select a different rate on one branch. The three
  rates are trained along with the state frequencies, as the neutral model
  trained on a whole alignment is biased by its conserved columns. (The
  older `grammars/rescaled_branch_phylohmm.eg`, whose transition
  probabilities were wrong, has been fixed.)
- **Variants**: accelerating a whole clade (`SELECT` set to `:`) instead
  of a branch.
- **Outputs**: for each branch, the posterior probability of its
  acceleration (wiggle `ACC_NODE`, grouped in a track list) and its
  segments (annotation row `ACC_NODE`); the overall `Conserved` and
  `Accelerated` tracks; the trained rates; later, a tree diagram in the
  summary with branches colored by how much of the region they explain.
- **Needs**: a tree with named nodes. Time grows with the number of
  branches: 5,000 columns and 22 branches take 20 s to train and annotate.
  On simulated data the state is right for 88% of columns, and 78% of the
  accelerated columns are called on the right branch; acceleration on the
  shortest branches (length 0.02 to 0.03) is missed.
- **Implemented** as `analyses/lineage.ts`. Which branch accelerated is the
  point, so the headline track is one row of segments named and colored by
  the node, built by collapsing the grammar's *B* separate `ACC_` rows; the
  per-branch wiggles are shown only for the branches something was called on
  (a choice: those, all, or none), because 22 anonymous tracks, almost all
  empty, answer nothing. The summary ranks the branches by the columns they
  explain, and warns if the fitted accelerated rate did not come out above
  the conserved one, in which case the state names mean nothing. Its test
  simulates 1,000 columns of 12 sequences and recovers the state of 93% of
  columns, finds 98% of the accelerated columns and puts 95% of them on the
  branch they were simulated on (an AUC of 0.995 for `Accelerated`), showing
  4 per-branch wiggles rather than 22.

### dN/dS

*Is a coding sequence under purifying or positive selection, overall and
codon by codon?*

- **Global ω**: the Nielsen–Yang (M0) codon model
  (`grammars/analyses/dnds-m0.eg`), with a synonymous rate Rs and a
  nonsynonymous rate Rn, so that ω = Rn/Rs is the conventional dN/dS, and
  κ. The codon frequencies are fixed at F3x4 (or F61) frequencies counted
  in the alignment (`xrate-codon-frequencies`), as training them distorted
  the test. The null model (ω = 1) is trained first, then the full model
  from its Rs and κ; the summary gives ω, κ, both log-likelihoods and the
  likelihood-ratio test (χ², one degree of freedom). The older
  `xrate-NY-grammar` and `grammars/ny_phylohmm.eg` put ω on synonymous
  changes (their ω is the reciprocal of dN/dS); see
  [Decisions](#decisions-and-open-questions).
- **ω along the gene**: a codon phylo-HMM with six fixed ω classes (0.05,
  0.2, 0.5, 1, 2, 5) using M0's Rs and κ
  (`grammars/analyses/dnds-classes.eg`). It shows the posterior mean ω for
  each codon (wiggle `MeanOmega`), the posterior probability that ω > 1
  (`Positive`), and segments of the most likely class (annotation row
  `OMEGA`).
- **Branch ω** (later): ω on chosen branches through hybrid chains, tested
  against a single ω.
- **Needs**: a **codon-aware** alignment of a coding sequence (gaps in
  whole codons, in frame; see [Alignment sources](#alignment-sources)).
  The analysis takes the CDS from an annotation track (start, end, strand,
  phase), extracts its columns from the alignment, and checks the frame (no
  frameshifting gaps, no internal stop codons in the reference; other stop
  codons become gaps). Spliced CDSs are handled: see [Splicing a coding
  sequence](#splicing-a-coding-sequence).
- **Time**: codon models are slow to train. For 500 codons of 12
  sequences, M0 takes about 30 s for each of the null and the full model
  (it needs `-mi 1e-5` to converge); annotating 1,000 codons with the ω
  classes takes 7 s. On simulated genes, ω was estimated as 0.20, 1.01 and
  2.16 for true values 0.2, 1 and 2, and the class of 97% of codons was
  right.
- **Implemented** as `analyses/dnds.ts`, with `analyses/codons.ts` for the
  frame and `core/splice.ts` for the exons. Without a coding-sequence track
  the alignment is read as it lies:
  the user says which column the first codon starts at, and the analysis
  trims to a whole number of codons, moves the reference's start over the
  columns it dropped, replaces stop codons with gaps, counts the codons
  that are part gap and part residue (xrate reads those as missing data) and
  refuses an alignment whose *reference* row has a stop codon anywhere but
  at the end. The windows fall in frame because `core/mixing.ts` reads
  "three columns per emission" out of the grammar and makes that the window
  stride; the test checks it by reading the class back from the features
  the browser would draw and finding one class per codon, in all three of
  its columns. The ω-class training is bounded by `-mr`, which the grammar
  documents as the way to bound it (default 10 rounds, as in
  `tests/tools/validate-analysis.pl`): running to convergence on a short
  sequence shrinks the rarer classes until no codon is called in them, and
  the summary says how many rounds were allowed. Its tests simulate 100
  codons under ω = 0.3 and recover ω = 0.271 with a likelihood-ratio
  statistic of 46.8 (p = 8e-12), and simulate 200 codons from the ω-class
  grammar and recover the class of 88.5% of codons, the
  purifying/neutral/positive group of 90.0%, an AUC of 0.999 for `P(ω > 1)`
  and a correlation of 0.96 between log `MeanOmega` and log ω.

#### Splicing a coding sequence

A codon grammar reads three columns at a time, which means something only if
consecutive columns are consecutive bases of the coding sequence. Over a
spliced gene the alignment as it lies is not that: intron columns would be
read as coding, and the frame would be lost at every exon boundary.

`core/splice.ts` takes the CDS parts of one transcript and gathers the
columns they cover into an alignment the codon grammars can read, together
with the genome position of each of its columns. A minus-strand gene is
reverse-complemented, so the first column is the first base of the start
codon and the sequence reads 5′ to 3′ however it lies in the genome.

The results come back out through those positions, and a feature is broken
wherever they stop being consecutive (`columnAnnotationFeatures` in
`core/annotations.ts`, which does this already because a reference row can
jump), so a run of codons in one ω class comes out as one feature per exon.
That is also why a spliced reference carries its positions explicitly
(`Reference.positions`): they are not one contiguous stretch of the genome,
so they cannot be counted off from a start.

Three details decide whether the frame is right.

- **The phase comes from the first exon the alignment actually holds**, not
  from the first exon of the gene. A view showing the middle of a gene has
  neither the start codon nor the earlier exons.
- **And from how far into that exon the alignment starts.** Phase is the
  codon position of the exon's own first base; the first base here may be
  further along, and the two add.
- **Columns where the reference is gapped are left out.** They have no
  genome position, so no exon covers them, and an insertion relative to the
  reference is not part of its reading frame.

Of the transcripts the track reports, the one with the most coding sequence
is used: a gene's transcripts share most of their coding sequence, so the
longest covers the region best. The summary names it and lists the others.

The test is that splicing is right exactly when it reconstructs the coding
sequence: a simulated 80-codon gene is buried in introns, with exon
boundaries falling mid-codon, and the spliced run returns the same ω and κ
as the same alignment analysed unspliced, to six decimal places.

### RNA structure prediction

*Is there a conserved secondary structure in this region?*

- **Model**: Pfold (`grammars/pfold.eg` or the Rfam-trained
  `grammars/rfam.eg`), and `ncRnaDualStrand.eg` to find structured RNAs on
  either strand (in the manner of EvoFold).
- **Outputs**: the `structure` outputs (base-pair arcs, structured regions
  drawn by the RNA structure plugin), the posterior probability of pairing
  per column, and the score.
- **Needs**: windows with `-l` for anything longer than a few hundred
  columns.

### Other analyses

Each of these is a grammar and an output mapping, with no new machinery:

| Analysis | Grammar or option | Shows |
| --- | --- | --- |
| Site rates | `autodiscgamma.eg` (gamma rate classes) | per-column posterior mean rate, like Rate4Site |
| Coding potential | preset `codon` | segments of coding (by strand and frame) and non-coding columns |
| Ancestral sequences | `-ar` with any model | ancestral sequences at each node, as extra rows in a downloadable alignment and as features with the ancestral base |
| Tree of a region | `-nj -obl` | the tree, drawn in the summary, and the alignment opened in [jbrowse-plugin-msaview](https://github.com/GMOD/jbrowse-plugin-msaview) |
| Lineage-specific GC content | `ancestral_gc.eg` | GC content of each branch, as a table and a tree |
| Rate matrix | `-t` with `rev` (or `aa` for proteins) | the trained matrix as a heat map |
| Alignment quality | `-s` in windows | log-likelihood per column under a neutral model: low values point to misalignment |

## XDecoder

### What it does

`grammars/XDecoder.eg` (Oscar Westesson's revision of RNA-Decoder; Pedersen
*et al.* 2004, [PMID 15448187](https://pubmed.ncbi.nlm.nih.gov/15448187/))
models an alignment of coding sequences as a mixture of:

- **non-structural regions**, in which each column has a codon position (0,
  1, 2) and one of four rate classes, with an HKY-like model for each
  position and class;
- **structural regions**, Pfold-like stems and loops in which each base pair
  and loop nucleotide is modelled according to the codon positions of its
  columns, so that base pairing and coding constraints are combined.

It annotates three rows: `SS_cons` (`<`, `>` paired, `-` unpaired in a
structure, `,` outside any structure), `RdFrame` (the codon position of each
column) and `SubRate` (the rate class, outside structures), and writes a
`pairProb` wiggle (the posterior probability that each column is paired).
Its top-level grammar was written so that the span of structures can be
limited (with `-l`), which makes genome-scale scans possible.

### Who it is for

Virologists and RNA biologists with an alignment of related viral genomes
(or of any coding sequences) who want to know where structures overlap
coding regions, typically to find functional RNA elements (frameshift
signals, packaging signals, cis-acting replication elements) that coding
constraints hide from ordinary folding methods.

### The analysis

- **Input**: an alignment of a coding region or a whole viral genome, from
  any [alignment source](#alignment-sources), with the reference genome in
  JBrowse. A known reading frame is not needed: XDecoder infers codon
  positions. 4 to 40 sequences.
- **Grammar**: `grammars/XDecoder.eg`, which is the version to use; there
  is no later one.
- **Parameters**: maximum structure span (`-l`, default 150), window size
  (default 1000 columns) and overlap (at least the span), strand (forward,
  or the reverse complement for negative-strand viruses), whether to fit
  the grammar to the alignment first (EM on a sample of windows, fitted
  together in one job; what this moves is the four rate-class multipliers,
  since the rates and the 16 pairing probabilities are held at
  RNA-Decoder's published values as `const-rate` and `const-pgroup`), and a
  coding-sequence track to take the reading frame from, which holds
  `RdFrame` to the annotation already on screen rather than letting the
  grammar infer a frame that contradicts it (see
  [Two options the analyses lean on](#two-options-the-analyses-lean-on)).
- **Runs**: tree estimation once (`-nj -obl` with `jukescantor.eg`, or the
  alignment's tree), then XDecoder on each window with `-l`, and optionally
  training (`-t`) on a sample of windows before annotating.
- **Outputs**:

  | Track | From | Display |
  | --- | --- | --- |
  | XDecoder base pairs | `SS_cons` | arcs from *i* to *j*, colored by `pairProb` |
  | XDecoder structures | `SS_cons` | one feature per structured region, with `structure`, `sequence`, mean `pairProb` and score; its details panel shows the diagram (RNA structure plugin) |
  | Pairing probability | `pairProb` wiggle | quantitative |
  | Reading frame | `RdFrame` | segments of consistent frame, labelled by frame relative to the genome ((position − codon position) mod 3), colored like CDS frames |
  | Rate class | `SubRate` | quantitative (1 to 4; blank inside structures) |

  Choosing a coding-sequence track writes the frame that track gives into the
  alignment as `#=GC RdFrame` and passes `--constrain RdFrame`, so each column
  the annotation covers is held to its frame and every other column is left to
  the grammar. xrate reads a grammar's annotation from the row of that name
  whenever the input has one, and `.` in the row matches any state, which is
  what makes a partial constraint possible; `--constrain` with a bare tag adds
  the check that the row is there, so a frame that was asked for and not
  supplied stops the run rather than passing unnoticed. Measured on a 104-column
  alignment, holding the whole of it to one frame costs 508 bits against the
  free parse, so the constraint is doing work and not merely echoing.

  The summary gives each window's log-likelihood, the trained parameters if
  any, and the command lines to reproduce the run.
- **Interpretation aids**: a structured region is more credible if its
  pairing probability is high, if it is predicted in overlapping windows
  alike, and if its base pairs show compensatory changes; the structures
  track lists, for each region, the number of base pairs with covariation —
  those holding more than one kind of canonical pair across the rows —
  as `covaryingBasePairs`, computed in JavaScript from the alignment.

### Validation

**The browser reports what the program reports.** A test runs the analysis on
an alignment short enough for one window and then runs xrate directly with the
window's own command line: the base pairs it draws are exactly the pairs of the
program's `SS_cons`, mapped through the reference row's gaps, and the reading
frame it draws is at every column the phase that the program's `RdFrame` codon
positions give. This is what catches a fault in the merging, the coordinates or
the frame arithmetic, which is where a fault would be: the two runs are the
same program on the same bytes.

**Windows agree with whole alignments.** Measured in
[doc/Windowing.md](../doc/Windowing.md#xdecoder): cut at three points in 2,000
columns with `-l 100`, every one of `RdFrame`, `SS_cons` and `SubRate` came out
identical to the whole-alignment run at every column of every piece, and the
base-pair posteriors agreed to six decimal places. This is why the analysis
overlaps windows by one span rather than two.

**Annotated structures are found where they are annotated.**
[tests/tools/validate-xdecoder.py](../tests/tools/validate-xdecoder.py) runs
XDecoder on a window of a committed alignment around a feature that the
reference's own GenBank record annotates, and compares the pairing inside the
feature with the pairing through the rest of the window. On the
[corpus](#phylo-grammar-analyses-in-jbrowse-design):

| case | annotated | predicted | pairing probability |
| --- | --- | --- | --- |
| `sars-cov-2-frameshift` | `stem_loop 13476..13503`, the attenuator hairpin of the -1 frameshift element, inside ORF1ab | arms 13476–13484 and 13495–13503 | 0.667 mean inside, 0.002 outside |
| `aav2-itr` | `repeat_region 1..145`, the inverted terminal repeat, outside the ORFs | nothing | 0.000 either side |

Both arms of the predicted helix end exactly where the record's stem-loop does,
and no column of the 740 flanking ones in that window is paired at all. The
second annotated stem-loop there, `13488..13542`, is the pseudoknot, and a
nested grammar cannot represent it: XDecoder finds the hairpin the frameshift
element's attenuation needs and is blind to the knot by construction. The AAV2
window shows that the ITR is not reported as a structure in coding sequence,
which is the point of the control, though it predicts nothing anywhere in that
window and so says nothing about sensitivity.

The poliovirus 2C CRE and the HIV-1 RRE and *gag-pol* frameshift site are not
cases here: neither record annotates them, so a run against them would be a run
against coordinates taken from elsewhere.

## Performance

xrate's speed was measured natively on this machine with XDecoder, on
alignments of 8 sequences (the WebAssembly build takes about 1.5 times as
long):

| Columns | Full SCFG | With `-l 120` | Memory with `-l 120` |
| --- | --- | --- | --- |
| 100 | 2.9 s | | |
| 200 | 9.1 s | 7.7 s | 195 MB |
| 400 | 47 s | 18.6 s | 245 MB |
| 800 | about 6 min (estimated) | 45 s | 345 MB |

With `-l`, time and memory grow linearly: about 0.06 s and 0.25 MB per
column. A 10 kb genome would take about 10 minutes and 2.6 GB in one run,
too much memory for one browser worker. In 1 kb windows with 150 columns
of overlap, each window takes about a minute and a half in WebAssembly, and
400 MB, and four workers finish the genome in 4 to 5 minutes. Time should
also grow about linearly with the number of sequences (not yet measured).
HMM analyses are much faster: 10 seconds for 10,000 columns with a ten-state
phylo-HMM.

Possible speed-ups, to be measured before they are relied on: WebAssembly
SIMD (`-msimd128`), xrate's fast pruning for HMMs, and multiple threads per
run (WebAssembly threads need cross-origin isolation, which few JBrowse
deployments have; separate workers do not).

## Milestones

1. **Workspace and core**: move the plugin to `packages/plugin-xrate`,
   gather the shared code in `src/core/` (alignment, mapping, output conversion), keep all
   tests passing.
2. **RNA structure plugin**: notation parsing, the built-in layout, the
   feature panel and view, R2DT and RNAcentral (tested against recorded
   responses), an end-to-end test in JBrowse Web.
3. **Analysis framework**: the `Analysis` interface, the generated view,
   inline result tracks, steps, the summary panel.
4. **Conserved and accelerated regions, lineage-specific acceleration,
   dN/dS (global ω and ω classes)**, each with a test on a small alignment
   whose answer is known (a simulated alignment where possible). *Done:
   `analyses/conservation.ts`, `analyses/lineage.ts`, `analyses/dnds.ts`,
   each tested against an alignment simulated from its own grammar with
   `xrate -sim`, as `tests/tools/validate-analysis.pl` does natively, and
   each checked end to end in JBrowse Web.*
5. **Windows, the worker pool and caching**; RNA structure prediction
   (Pfold) as the first windowed analysis. *Done, and the overlap is now
   worked out from the grammar: see [Windows](#windows).*
6. **XDecoder**: the outputs above, training, validation on viral
   alignments. Done.
7. **Alignment sources**. Done: the extension point and MAF tracks through
   mafviewer (see [Whole-genome alignment
   tracks](#whole-genome-alignment-tracks)), Nextclade's aligner, FastTree
   (see [Trees](#trees)), spliced CDSs for dN/dS (see [Splicing a coding
   sequence](#splicing-a-coding-sequence)) and msaview interoperation (see
   [The alignment itself, through
   msaview](#the-alignment-itself-through-msaview)). The codon-aware
   aligner of (2) and (4) above is [frameup](https://github.com/ihh/frameup),
   a separate project, and comes back here as an alignment source; VIRULIGN
   is what frameup supersedes, so it is not built.
8. **General training and selected regions**, and the two xrate extensions
   (`--constrain`, `--params`). Done.
9. **JBrowse 5**: the plugins are on it. *Done: the menus are
   `addViewMenuItems` / `addDisplayMenuItems`, the views compose
   `BaseViewModel`, the feature panel is a component the details widget
   accumulates, the analyses add their tracks with `addSessionTrackConf`, and
   the two RNA displays became settings of JBrowse's own: base pairs are `link`
   marks (`interpolate: "nested"`, `bandPosition: 0.5`) and probabilities are
   the Hi-C display's `encoding.color`.*

## Decisions and open questions

Decided:

- **JBrowse 5** is the target, and what the plugins are built and tested
  against.
- **Deployment**: JBrowse Web and JBrowse Desktop, both. Embedded views are
  wanted but are harder — an embedded component has no session, no track
  selector and no worker conventions to rely on, and the analysis view
  assumes all three — so they come after the paper, not before it.
- Analyses are modules of one plugin, sharing one copy of the WebAssembly
  program, rather than separate plugins.
- dN/dS uses the conventional ω (on nonsynonymous changes) in its own
  grammar. The library's `xrate-NY-grammar` and `ny_phylohmm.eg` are left as
  they are for now; changing them changes the results of existing grammars.
- Result tracks store their features in the session, rather than re-running
  xrate when a session is opened.
- The built-in structure layout is the default renderer; R2DT and RNAcentral
  are opt-in, because they send sequences to EBI.
- **XDecoder's grammar** is `grammars/XDecoder.eg`. Fitting the four
  rate-class multipliers is offered; its rates and its 16 pairing
  probabilities stay at RNA-Decoder's published values, where the grammar's
  `const-rate` and `const-pgroup` blocks hold them.
- **Reading frames** become an annotation output track like any other, and
  a known frame can constrain a run through the general `--constrain`
  option rather than anything XDecoder-specific.
- **Neutral models**: both options. Fit to the region, or read a model
  fitted elsewhere out of the grammar it was written to, which is the file
  these analyses already offer. The templates hold the model's parameters in
  `const-pgroup` and `const-rate` blocks, so a model that arrives either way
  stays where it is put, and no parameter-copying option is needed to keep it
  there.
- **General training** is offered for any grammar, but only on a selected
  region for grammars with base-pairing rules.
- **Alignment sources**, in this order: the protein aligner already in the
  browser with codons threaded back; then Nextclade's aligner; then
  VIRULIGN. Trees from FastTree once an aligner is in place.
- Extensions to xrate are kept general and in xrate's own idiom — a named
  option that works for any grammar — rather than special cases for the
  analyses that motivated them.

Open questions:

1. **Can Nextclade align without a curated dataset?** It reads GFF3, so a
   reference and an annotation ought to be enough, but this is unverified
   and decides how much of the Nextclade route is usable. Testing it
   against biowasm's prebuilt `nextclade` CLI is cheap and comes first.
2. **Sequence sets.** The corpus above names references, not alignments:
   where the sequence sets come from (NCBI Virus, LAPIS/Pathoplexus, or
   files committed to the repository for the tests) is not settled, and
   fetching from NCBI needs its hosts allowed in the browser's environment.
3. **Where VIRULIGN's XML files come from.** It is driven by orientation
   and annotation XML per virus; the repository ships some (SARS-CoV-2),
   and whether the others have to be written by hand is unknown.
4. **The single Aioli worker.** Whether to run biowasm's tools in more than
   one worker, which Aioli does not do, or to accept that aligning and
   tree-building serialize against each other.
