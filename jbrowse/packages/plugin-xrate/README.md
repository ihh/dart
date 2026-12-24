# jbrowse-plugin-xrate

A [JBrowse 2](https://jbrowse.org/jb2/) plugin that runs xrate (phylogenetic
grammars) on multiple alignments, in the browser, using xrate's WebAssembly
build. It adds:

- **XrateAdapter**, a track adapter that runs xrate on an alignment and shows
  one of its annotations on the reference genome, as a quantitative track
  (a wiggle track defined by the grammar) or as features (a `#=GC` line, or
  the grammar's GFF features). One row of the alignment is the reference:
  each column where that row has a residue maps to one genome position.
- **XrateView**, an interactive panel (*Add → xrate phylo-grammar
  analysis*): paste or open an alignment, choose a built-in model or write
  a grammar, run xrate, read or download its output, and turn an annotation
  into a track with *Add track*.
- **Analyses** (*Add → xrate analyses*): ready-made analyses with their own
  form, which add their results to the genome view as tracks (see
  [Analyses](#analyses)).

xrate runs on the user's computer: in JBrowse's RPC worker for tracks, and in
Web Workers of its own for the panel and the analyses. Nothing is sent to a
server.

## Building

The plugin includes xrate's WebAssembly build and the aligner's, so build
those first, from the repository root (see
[doc/WebAssembly.md](../../../doc/WebAssembly.md) and
[third_party/nextclade-align/README.md](../../../third_party/nextclade-align/README.md)):

```sh
make wasm                # bin/xrate-web.mjs and bin/xrate-web.wasm
make aligner-wasm        # third_party/nextclade-align/pkg/ (needs a Rust toolchain)
cd jbrowse               # the pnpm workspace that holds the plugins
pnpm install
pnpm build               # packages/plugin-xrate/dist/ (and the other plugins)
```

(`make jbrowse` does all of it.) Within `packages/plugin-xrate`,
`pnpm build` builds this plugin only.

`dist/` holds the plugin (`jbrowse-plugin-xrate.js`), the chunks it loads on
demand (`chunks/`), xrate itself (`xrate/`, about 1.6 MB, fetched only when
xrate first runs), the aligner (`aligner/`, about 370 KB, fetched only
when something is aligned) and the grammar library (`grammars/`, about
1.6 MB, of which a session fetches an index and the grammars it uses). Serve
the whole directory.

## Using it

The plugin is an ES module, so name it with `esmUrl` in the JBrowse
configuration (JBrowse 5 or later):

```json
{
  "plugins": [
    { "name": "Xrate", "esmUrl": "https://example.org/jbrowse-plugin-xrate/jbrowse-plugin-xrate.js" }
  ]
}
```

If the plugin is on another site than JBrowse, that server must allow
cross-origin requests (CORS), as most CDNs do.

### A track

```json
{
  "type": "QuantitativeTrack",
  "trackId": "conservation",
  "name": "Conservation (xrate)",
  "assemblyNames": ["hg38"],
  "adapter": {
    "type": "XrateAdapter",
    "alignmentLocation": { "uri": "locus.stk", "locationType": "UriLocation" },
    "grammarLocation": { "uri": "conservation_phylohmm.eg", "locationType": "UriLocation" },
    "annotation": "wiggle",
    "referenceRow": "human",
    "refName": "chr7",
    "start": 117480025
  }
}
```

| Setting | Meaning |
| --- | --- |
| `alignmentLocation` or `alignment` | the alignment, in Stockholm format, as a file or inline; give the tree as a `#=GF NH` line, or add `-nj` to `arguments` |
| `grammarLocation` or `grammar` | the grammar, as a file or inline; if neither is given, `preset` is used |
| `preset` | one of xrate's built-in models: `rev` (default), `irrev`, `dinuc`, `codon`, `aa`, `aa2`, `aa3`, `aa4`, `pfold` |
| `arguments` | other xrate options, as a list, e.g. `["-nj"]` |
| `annotation` | what to show: `wiggle` (the grammar's first wiggle track) or `wiggle:NAME`; `gc:TAG` (the `#=GC TAG` line xrate writes, e.g. `gc:SS_cons` for Pfold's structure); `gff` or `gff:TYPE` (the grammar's GFF features). Use a `QuantitativeTrack` for `wiggle` and a `FeatureTrack` for the others |
| `referenceRow` | the alignment row that is the reference genome (default: the first row) |
| `refName`, `start` | the reference sequence and the 1-based position of the reference row's first residue; if not given, they are read from a row name of the form `NAME/START-END`, as in Rfam and Pfam alignments |
| `reverse` | the reference row is the reverse complement of the genome (implied by START > END in a row name) |

xrate runs once per track, when the track is first drawn, so alignments
should cover a locus, not a chromosome. Features from `#=GC` lines are the
runs of a character; a digit becomes the feature's score.

## Analyses

| Analysis | What it adds |
| --- | --- |
| Conserved and accelerated regions | each column's fitted rate as a wiggle, and features for the runs of conserved and accelerated columns |
| Lineage-specific acceleration | which branches are accelerated, by name, with a wiggle per called branch |
| dN/dS (selection on a coding sequence) | ω per codon, its mean as a wiggle, the positively selected codons, and a likelihood-ratio test of ω against 1 |
| RNA secondary structure (Pfold, or the Rfam grammar) | the predicted structure as arcs; every base pair above a probability as a Hi-C-style triangle; structured regions with their dot-bracket structure and sequence; each position's pairing probability |
| XDecoder (RNA structure overlapping protein-coding genes) | the same structure tracks, the reading frame of each position, and the substitution rate class outside structures |
| Train a grammar | no tracks: a table of EM rounds and one of the parameters training moved, with the trained grammar to download |

Each opens a view: paste or open an alignment (Stockholm or aligned FASTA),
say which row is the reference and where it is in the genome (read from a
row name like `X83878.1/168-267` if there is one), set the parameters and
press Run.

Unaligned FASTA works too: the view offers to align it, and says what
aligned it and what, if anything, it would not align. The first record is
the reference and the rest are aligned to it, in its coordinates. The
aligner is
[Nextclade's](../../../third_party/nextclade-align/README.md), extracted and compiled to
WebAssembly, whose gap penalties make indels in coding sequence prefer codon
boundaries (a preference, not a constraint: see
[data/viral/alignments/README.md](../../../data/viral/alignments/README.md)
for how much it buys). Adding another
aligner means registering an `AlignmentSource` (`src/core/alignmentSource.ts`):
given a region, its reference and its annotations, a source returns a
reference-anchored alignment and its provenance. If the alignment has no tree, xrate estimates one first
(neighbor-joining, then branch-length optimization, under Jukes-Cantor).
The view lists the equivalent `xrate` command lines and offers the input
files for download, so every result can be reproduced with the native
program.

### Training a grammar

The training analysis fits any grammar's parameters to the alignment by EM.
The grammar comes from the library, from a file, or from the text area, which
says what the grammar it holds is: how many emitting states, whether it is a
codon model, whether it has base-pairing rules, and how many named parameters
it declares. `Most rounds`, `Least improvement` and `Rounds to forgive` are
xrate's `-maxrounds`, `-mininc` and `-forgive`.

The results are two tables. The first has a row per EM round with its
log-likelihood in bits; a round is marked when xrate reports the
log-likelihood falling, which EM should not do, and when expected counts came
out negative and were clamped, which biases that round's estimates upwards.
The second lists the parameters training moved, from their starting values to
the trained grammar's — which is one maximisation step beyond the last round
in the log, because that is what xrate writes. Both `trained.eg` and
`training-log.eg`, the grammar of every round, are offered for download.

A grammar with base-pairing rules is refused on more than 500 columns.
Training a phylo-SCFG runs inside-outside over the whole alignment every
round, which is cubic in its length, and it cannot be split into windows the
way annotation can: a window's expected counts are not the alignment's. Select
a region and train on that.

The library is served from `dist/grammars/` and fetched one grammar at a
time. It holds the grammars of `grammars/` that xrate loads and that declare a
grammar block, as decided by `tests/tools/grammar-library.py` and recorded in
`grammars/library.json`; run `make grammar-library` after changing a grammar.

### Running on a region

Any analysis can be restricted to a stretch of the genome: with the view's
"Restrict to the visible region" button, from the rubber-band menu after
dragging a selection, or from a feature's context menu, which uses the
feature's extent. A region either opens a view restricted to it or is sent to
a view that is already open.

The alignment is cut down to the columns that stretch covers before the
analysis runs, so the analysis sees a shorter alignment and everything else —
windowing, caching, cancelling — works as it does on a whole one. The view
says how many of the alignment's columns the region covers, or that the
reference has no residue there.

Base pairs are drawn by two companion plugins,
[plugin-rna-arcs](../plugin-rna-arcs/README.md) (arcs) and
[plugin-rna-dotplot](../plugin-rna-dotplot/README.md) (probabilities).
A third, [plugin-rna-structure](../plugin-rna-structure/README.md), draws
the structured regions: click one to see its diagram. Install them
alongside this one; without the first two, base pairs are drawn with
JBrowse's own arc display and probabilities as arcs.

**Long alignments** are cut into overlapping windows (the *Window*
parameter; the overlap is the longest base pair allowed), which run in
parallel, one per Web Worker. Windows in the part of the genome shown in the
genome view run first, and the tracks show each window's results as soon as
it finishes; scrolling while the analysis runs changes which windows run
next.

**Saved results.** xrate gives the same result for the same alignment,
grammar and options, so each run's result is saved in the browser
(IndexedDB) and reused: rerunning an analysis, reopening the page, or
changing a parameter that leaves some windows' runs unchanged costs
nothing for those runs. The view says how many runs reused saved results;
*Reuse saved results* turns this off, and *Clear* deletes them. Up to
256 MB are kept, dropping the least recently used. Saved results need the
Web Crypto API, which browsers offer only on HTTPS pages and on
`localhost`.

## Testing

`pnpm test` runs xrate's real WebAssembly build rather than a stub, so it needs
two build products that are not in the repository: the wasm, from `make wasm`
in the repository root, and the runner and client that `pnpm copy-xrate` puts
beside it. The suite checks for them before it runs anything and names
whichever is missing.

```sh
pnpm test        # unit tests, and the adapter's work on real xrate runs (Node.js)
pnpm test:e2e    # JBrowse Web in headless Chromium (needs Playwright)
pnpm demo        # serves the same demo, to try by hand
```

The end-to-end test copies JBrowse Web into `jbrowse/.jbrowse/` the first
time, and loads the two RNA plugins from their `dist/` directories (build the
whole workspace first, with `pnpm build` in `jbrowse/`). Its demo genome
contains the human sequence of `tests/data/tree.stk`, annotated with
`grammars/conservation_phylohmm.eg`, and the purine riboswitch of
`data/xrate/Purine.stock` (X83878.1), on which it runs the Pfold analysis:
whole, in windows, and again from saved results.

## Source

| File | Purpose |
| --- | --- |
| `src/index.ts` | registers the adapters, the views and the menu items |
| `src/xrate.ts` | the xrate command line for a track, and the track's features |
| `src/XrateAdapter/` | the adapter and its settings |
| `src/XrateView/` | the panel |
| `src/core/` | what the analyses share: `annotations.ts` (reading Stockholm, wiggle and GFF; mapping alignment columns to the genome), `alignment.ts`, `analysis.ts` (the `Analysis` interface and parameters), `run.ts` (jobs, trees, windows in view first, partial results), `windows.ts`, `pool.ts` and `queue.ts` (the workers), `cache.ts` (saved results), `structure.ts` (base pairs), `results.ts` and `tracks.ts` (results as track configurations) |
| `src/analyses/` | the analyses, each loaded when its view first opens |
| `src/XrateAnalysisView/` | the view that runs an analysis |
| `src/XrateValuesAdapter/` | serves an analysis's per-column values to a wiggle display |
| `scripts/copy-xrate.mjs` | copies the WebAssembly build and its JavaScript interface (`web/xrate-*.js` in the repository) into the plugin, and hashes the build (for saved results' keys) |

The plugin's build setup follows
[jbrowse-plugin-template](https://github.com/GMOD/jbrowse-plugin-template),
changed to produce an ES module split into chunks, so that JBrowse loads
only the plugin's registration code at start-up.

## License

Like xrate, which it bundles (as WebAssembly), `GPL-2.0-only OR Apache-2.0`, at your option: see the repository's [LICENSE](../../../LICENSE). The bundled xrate includes chibi-scheme (BSD license) and other permissively licensed code, listed there.
