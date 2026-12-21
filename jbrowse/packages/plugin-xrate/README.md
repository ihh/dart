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

xrate runs on the user's computer: in JBrowse's RPC worker for tracks, and in
a Web Worker of its own for the panel. Nothing is sent to a server.

## Building

The plugin includes xrate's WebAssembly build, so build that first, from the
repository root (see [doc/WebAssembly.md](../../../doc/WebAssembly.md)):

```sh
make wasm                # bin/xrate-web.mjs and bin/xrate-web.wasm
cd jbrowse               # the pnpm workspace that holds the plugins
pnpm install
pnpm build               # packages/plugin-xrate/dist/ (and the other plugins)
```

(`make jbrowse` does all three.) Within `packages/plugin-xrate`,
`pnpm build` builds this plugin only.

`dist/` holds the plugin (`jbrowse-plugin-xrate.js`), the chunks it loads on
demand (`chunks/`), and xrate itself (`xrate/`, about 1.6 MB, fetched only
when xrate first runs). Serve the whole directory.

## Using it

The plugin is an ES module, so name it with `esmUrl` in the JBrowse
configuration (JBrowse 4.3 or later):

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

## Testing

```sh
pnpm test        # unit tests, and the adapter's work on real xrate runs (Node.js)
pnpm test:e2e    # JBrowse Web in headless Chromium (needs Playwright)
pnpm demo        # serves the same demo, to try by hand
```

The end-to-end test downloads JBrowse Web 4.3.0 into `jbrowse/.jbrowse/` the first
time. Its demo genome contains the human sequence of
`tests/data/tree.stk`, annotated with `grammars/conservation_phylohmm.eg`.

## Source

| File | Purpose |
| --- | --- |
| `src/index.ts` | registers the adapter, the view and the menu item |
| `src/annotations.ts` | reading Stockholm, wiggle and GFF, and mapping alignment columns to the genome |
| `src/xrate.ts` | the xrate command line for a track, and the track's features |
| `src/XrateAdapter/` | the adapter and its settings |
| `src/XrateView/` | the panel |
| `scripts/copy-xrate.mjs` | copies the WebAssembly build and its JavaScript interface (`web/xrate-*.js` in the repository) into the plugin |

The plugin's build setup follows
[jbrowse-plugin-template](https://github.com/GMOD/jbrowse-plugin-template),
changed to produce an ES module split into chunks, so that JBrowse loads
only the plugin's registration code at start-up.
