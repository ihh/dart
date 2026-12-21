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
- **Grammars** for the analyses below, in `grammars/` (see
  [doc/grammars.md](../doc/grammars.md)), with known defects noted where
  they matter.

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

An analysis runs on an alignment of the region shown in the genome view:

1. **A Stockholm file**, URL or pasted text, with a reference row whose
   sequence is the genome's (as today). Row names of the form
   `NAME/START-END` give the reference's coordinates.
2. **A multiple-alignment track** from
   [jbrowse-plugin-mafviewer](https://github.com/GMOD/jbrowse-plugin-mafviewer)
   (`BigMafAdapter`, `MafTabixAdapter`, `BgzipTaffyAdapter`). That plugin's
   `MafGetSequences` RPC method returns a region of such a track as an
   aligned FASTA, one row per species, in reference coordinates (optionally
   with the insertions relative to the reference); the tree comes from the
   adapter's `nhLocation` (a Newick file) or is estimated. This makes
   whole-genome alignments (such as UCSC's) a source for every analysis.
3. **FASTA alignments**, converted to Stockholm.

The core (`src/core/`) converts any of these to Stockholm, keeps the mapping from
alignment columns to reference coordinates (columns where the reference has
a gap map to no position), and handles the reverse strand (reverse
complement, mapped back). If there is no tree, the analysis estimates one by
neighbor-joining with branch-length optimization (`-e` with a simple model),
once per alignment, and reuses it for every window.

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
  classes. A neutral substitution model (HKY85) is first trained on the
  whole alignment (or on a user-supplied set of neutral sites, such as
  fourfold-degenerate sites); then a phylo-HMM whose states scale it by
  rates ρ₁ < … < 1 < … < ρₖ (for example 0.1, 0.3, 1, 3) is trained for its
  transition probabilities and ρs, and used to annotate.
  `grammars/conservation_phylohmm.eg` has only classes slower than a trained
  rate (0.1 to 1); the analysis generates its own grammar, with classes on
  both sides of 1, from the trained neutral model.
- **Outputs**: per-column posterior probability of the conserved and of the
  accelerated classes (two wiggles), segments of the most likely class, and
  each segment's log-odds score; the trained ρs in the summary.
- **Needs**: a tree (estimated if absent). An HMM, so fast: xrate's
  ten-state `conservation_phylohmm.eg` annotates 10,000 columns of 8
  sequences, with posterior probabilities, in 10 seconds.

### Lineage-specific acceleration

*On which branch of the tree did a region's rate change?*

- **Model**: a phylo-HMM in the manner of DLESS
  (`grammars/rescaled_branch_phylohmm.eg`): a regular state, and for each
  branch a state in which that branch's rate is rescaled, using hybrid
  chains that select a different rate on one branch. The grammar is
  generated from the alignment's tree (it uses tree macros). The analysis
  fixes the grammar's defect first: the probability of starting in a
  branch state is written 1 + 1/*B* (more than 1) instead of 1/(1 + *B*).
- **Variants**: rescaling a whole clade (the `:NODE` annotation) instead of a
  branch; faster only, slower only, or both.
- **Outputs**: for each branch, the posterior probability of rescaling
  (one wiggle per branch, grouped in a track list), segments labelled with
  the branch, and the trained rates; a tree diagram in the summary with
  branches colored by how much of the region they explain.
- **Needs**: a tree. 2*B* + 1 states, so time grows with the number of
  branches; fine for tens of species.

### dN/dS

*Is a coding sequence under purifying or positive selection, overall and
codon by codon?*

- **Global ω**: the Nielsen–Yang (M0) codon model, trained twice, with ω
  free and with ω = 1. The summary gives ω, κ, both log-likelihoods, and the
  likelihood-ratio test (χ², one degree of freedom). The analysis uses its
  own grammar, in which ω multiplies the rates of **nonsynonymous** changes.
  The library function `xrate-NY-grammar` and `grammars/ny_phylohmm.eg` put
  ω on synonymous changes instead (so their ω is the reciprocal of dN/dS);
  see [Decisions](#decisions-and-open-questions).
- **ω along the gene**: a codon phylo-HMM with ω classes (for example 0.05,
  0.2, 0.5, 1, 2, 5), like `ny_phylohmm.eg` but with the conventional ω. It
  shows the posterior mean ω for each codon (a wiggle), the posterior
  probability that ω > 1 (positive selection), and segments of the most
  likely class.
- **Branch ω** (later): ω on chosen branches through hybrid chains, tested
  against a single ω.
- **Needs**: an in-frame alignment of a coding sequence. The analysis takes
  the CDS from an annotation track (start, end, strand, phase), extracts its
  columns from the alignment, and checks the frame (no frameshifting gaps,
  no internal stop codons in the reference). Version 1 handles single-exon
  CDSs (prokaryotes, viruses, or a selected exon in frame); spliced CDSs
  need their exons' columns concatenated, which the MAF source makes
  possible later.
- Codon models have 61 states, but a gene of a few hundred codons still
  takes well under a second (300 codons of 8 sequences: 0.3 s).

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
7. **MAF alignment tracks** as a source; spliced CDSs for dN/dS.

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
   elsewhere (as PhastCons does)?
