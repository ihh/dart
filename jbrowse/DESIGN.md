# Phylo-grammar analyses in JBrowse: design

This document specifies a family of JBrowse 2 plugins that run xrate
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
  through a reference row. It targets JBrowse 4.3 and is tested end to end in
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
| `packages/plugin-rna-arcs` | base pairs as arcs (`BasePairAdapter`, and `LinearBasePairArcDisplay`, which joins the centres of the paired bases and never crosses nested arcs); does not depend on xrate |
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
  alphabet: 'dna' | 'rna' | 'protein'
  params: ParamSpec[]              // numbers, integers, booleans, choices, with defaults and limits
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
  method returns a region as an aligned FASTA, one row per species.

msaview is built around proteins; mafviewer around alignments made
elsewhere. Neither builds a nucleotide alignment, and a protein alignment
is the wrong thing for a viral genome or for dN/dS, which need nucleotide
alignments whose gaps fall in whole codons inside genes.

#### Sources to add

An `AlignmentSource` extension point in the xrate plugin: given the region,
the reference sequence and the gene annotations shown in the view, a
source returns a reference-anchored alignment (Stockholm, or aligned
FASTA), optionally a tree (Newick), and its provenance (for the cache key
and the track metadata). Stockholm and Newick are the interchange formats,
so any tool, in the browser or remote, can be a source. In order of value
for the effort:

1. **Files** (as today), plus **mafviewer tracks**: a region of a MAF,
   BigMaf or TAF track through `MafGetSequences`, with the track's tree.
   Whole-genome alignments (UCSC's, Cactus) then work with every analysis,
   with no aligning in the browser.
2. **Viral genomes, codon-aware.** Sequences come from a FASTA file or a
   database (NCBI Virus through the Datasets API; LAPIS for Loculus and
   Pathoplexus, which also serves sequences already aligned by Nextclade).
   Each is aligned to the reference, using the gene annotation:
   - [Nextclade](https://github.com/nextstrain/nextclade)'s aligner does
     this already: a banded affine alignment to the reference whose
     gap-open penalty is lower at codon boundaries inside genes and higher
     out of frame, with gaps pushed outside genes, so that coding regions
     keep their frame. Insertions are left out (and reported), so the
     result is reference-anchored. Nextclade is Rust, and runs as
     WebAssembly in Nextclade Web, but it is not published as a library:
     the source would build its wasm package from the Nextclade
     repository, with a "dataset" made on the fly from the genome's
     sequence and GFF3 annotation (Nextclade 3 reads GFF3). Where a
     Nextclade dataset exists for the virus, its reference tree also gives
     a placement for each sequence.
   - Alternatives: translate each CDS, align the proteins (Kalign, or
     msaview's aligner) and thread the codons back (as PAL2NAL does), with
     the non-coding parts aligned as nucleotides; or compile
     [VIRULIGN](https://doi.org/10.1093/bioinformatics/btz128), a C++
     codon-correct aligner for viruses, to wasm.
3. **Trees**: neighbor-joining by xrate (as today) is quick but crude;
   FastTree (compiled to WebAssembly by the biowasm project and used by
   ViralWasm) gives maximum-likelihood trees for thousands of sequences;
   xrate can then fit branch lengths under the analysis's own model.
4. **Genes, by way of msaview**: send a gene's homologs, found and aligned
   by msaview, to an xrate analysis (with the coding sequences fetched
   for codon models, the protein alignment threading the codons), and show
   per-column xrate results (rates, ω, conservation) as msaview
   `columnTracks`.

Tools compiled with [biowasm](https://github.com/biowasm/biowasm) run in a
web worker through Aioli, with a shared virtual file system; packaging the
xrate WebAssembly as an Aioli module would let it share files with
minimap2, Kalign or FastTree in one worker without copying. The windows,
priorities and saved results (below) apply to the alignment and tree steps
as to xrate's runs: their results are keyed by a hash of their inputs.

### From xrate output to tracks

| Output kind | Track |
| --- | --- |
| `segments` | `FeatureTrack`: one feature per run of identical labels in an annotation row (for example `#=GC CONSERVATION`), named and colored by label |
| `quantitative` | `QuantitativeTrack` (`LinearWiggleDisplay`): a wiggle file, or an annotation row mapped to numbers |
| `structure` | the predicted base pairs as arcs (a `FeatureTrack` with plugin-rna-arcs' `BasePairAdapter` and `LinearBasePairArcDisplay`, shaded by probability); every base pair above a probability threshold as a Hi-C-style triangle (a `HicTrack` with plugin-rna-dotplot's `BasePairProbabilityAdapter`); and a `FeatureTrack` of structured regions, each with attributes `structure` (dot-bracket) and `sequence`, which the RNA structure plugin draws. Both adapters take the same inline data: `refName`, and `pairs` as `[i, j]` or `[i, j, p]` (0-based genome positions, *i* < *j*). Without the RNA plugins, base pairs are a `FeatureTrack` drawn by JBrowse's `LinearArcDisplay` |
| `summary` | a table in the view: scores, trained parameters, test statistics |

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
  codons become gaps). Version 1 handles single-exon CDSs (prokaryotes,
  viruses, or a selected exon in frame); spliced CDSs need their exons'
  columns concatenated.
- **Time**: codon models are slow to train. For 500 codons of 12
  sequences, M0 takes about 30 s for each of the null and the full model
  (it needs `-mi 1e-5` to converge); annotating 1,000 codons with the ω
  classes takes 7 s. On simulated genes, ω was estimated as 0.20, 1.01 and
  2.16 for true values 0.2, 1 and 2, and the class of 97% of codons was
  right.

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
- **Parameters**: maximum structure span (`-l`, default 150), window size
  (default 1000 columns) and overlap (at least the span), strand (forward,
  or the reverse complement for negative-strand viruses), and whether to
  train the base-pair probabilities on the alignment first (EM; most of
  the grammar's rates are fixed at RNA-Decoder's published values).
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

  The summary gives each window's log-likelihood, the trained parameters if
  any, and the command lines to reproduce the run.
- **Interpretation aids**: a structured region is more credible if its
  pairing probability is high, if it is predicted in overlapping windows
  alike, and if its base pairs show compensatory changes; the structures
  track lists, for each region, the number of base pairs with covariation
  (computed in JavaScript from the alignment).

### Validation

1. The browser results equal the native program's on the same windows (they
   are the same program; checked by a test, as for the other analyses).
2. Windowed results agree with whole-alignment runs on alignments short
   enough to run whole (a test on a few kilobases).
3. Known structures in coding regions are found: for example the
   structures in the core-coding region of hepatitis C virus and the
   frameshift element of SARS-CoV-2 (Rfam RF00507), from alignments of a
   few dozen genomes.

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
   whose answer is known (a simulated alignment where possible).
5. **Windows, the worker pool and caching**; RNA structure prediction
   (Pfold) as the first windowed analysis.
6. **XDecoder**: the outputs above, training, validation on viral
   alignments.
7. **Alignment sources**: the extension point, MAF tracks through
   mafviewer, then a codon-aware aligner for viral genomes and a tree
   builder; spliced CDSs for dN/dS; msaview interoperation.

## Decisions and open questions

Decided here, unless you prefer otherwise:

- Analyses are modules of one plugin, sharing one copy of the WebAssembly
  program, rather than separate plugins.
- dN/dS uses the conventional ω (on nonsynonymous changes) in its own
  grammar. The library's `xrate-NY-grammar` and `ny_phylohmm.eg` are left as
  they are for now; changing them changes the results of existing grammars.
- Result tracks store their features in the session, rather than re-running
  xrate when a session is opened.
- The built-in structure layout is the default renderer; R2DT and RNAcentral
  are opt-in, because they send sequences to EBI.

Open questions:

1. **Data for XDecoder.** Which alignments should it be developed and
   validated on: whole viral genomes (which families?), and do they come as
   MAF, Stockholm or FASTA? Is there a reference set of RNA-Decoder or
   XDecoder predictions to compare with?
2. **XDecoder's grammar.** Is `grammars/XDecoder.eg` the version to use, or
   is there a later one? Its rates are fixed at RNA-Decoder's values: should
   the plugin offer training them?
3. **Reading frames.** Should a known reading frame (from a CDS track)
   constrain XDecoder's `RdFrame`? xrate can constrain the structure
   (`fold-string-tag`) but not other annotation rows, so this would need a
   change to xrate or to the grammar.
4. **Deployment.** Which JBrowse deployments should this run in (JBrowse
   Web, JBrowse Desktop, embedded views), and should it target JBrowse 5
   when it is released?
5. **Neutral models** for the conservation analyses: train on the region
   itself (simple, but conserved regions bias it), or load a model trained
   elsewhere (as PhastCons does)? The lineage analysis works around the
   bias by training its rates.
6. **Where alignments come from** ([Alignment sources](#alignment-sources)):
   which sources to build first, and, for viral genomes, whether to build
   Nextclade's aligner as WebAssembly (codon-aware, reference-anchored, but
   a build from its repository) or to thread codons through a protein
   aligner that already runs in the browser.
