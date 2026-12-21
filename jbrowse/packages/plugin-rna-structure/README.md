# jbrowse-plugin-rna-structure

A [JBrowse 2](https://jbrowse.org/jb2/) plugin (JBrowse 4.3 or later) that
draws the secondary structure of RNA features. It only draws: it predicts
nothing, and it changes no data.

- **A "Secondary structure" section in feature details.** Click a feature
  that has a structure attribute (a GFF3 `structure=((((...))))`, a Stockholm
  `SS_cons`, an xrate `ss`, …) and its details include a drawing of the
  structure, with the bases labelled from the feature's own sequence or from
  the reference genome.
- **An "RNA structure" view**, opened from that section or from
  *Add → RNA secondary structure* (where you can paste a sequence and
  structure). It can draw the structure four ways: the plugin's own layout,
  an arc diagram, [R2DT](https://doi.org/10.1038/s41467-021-23555-5)
  (EMBL-EBI's template-based drawings) or RNAcentral's stored diagram.

![Yeast tRNA-Phe, drawn by the plugin](doc/trna.svg)

The built-in drawings are SVG made in the browser, so they work offline,
with no data leaving the page. They can be downloaded as SVG, and the
structure copied as dot-bracket.

## Structures

### Where the structure comes from

The plugin looks for the structure in these feature attributes, in order
(case is ignored, and the list can be changed, see
[Configuration](#configuration)):

`structure`, `secondary_structure`, `dot_bracket`, `ss`, `SS_cons`

It reads these notations, telling them apart by the characters they use:

| Notation | Pairs | Unpaired | Pseudoknots |
| --- | --- | --- | --- |
| dot-bracket (ViennaRNA) | `()` | `.` | `[]`, `{}`, `<>` |
| WUSS (Infernal, Rfam `SS_cons`) | `<>`, `()`, `[]`, `{}` | `.`, `,`, `_`, `-`, `:`, `~` | `Aa`, `Bb`, … |
| xrate (`ss` in xrate's GFF) | `<>` | `.`, `_`, `,`, `-` | |

Unbalanced brackets are reported with their position ("')' at position 5
has no matching '('"). Pseudoknotted pairs (those that cross the others) are
drawn as extra lines or arcs that do not shape the layout.

### Where the sequence comes from

1. A `sequence` or `seq` attribute on the feature. If it is aligned (it has
   gaps, `-`, `.`, `_` or `~`, and is as long as the structure), the gaps are
   removed, with their structure columns and any pairs they took part in.
2. Otherwise the reference genome under the feature, reverse complemented
   for features on the minus strand (up to 100 kb).

`T` is drawn as `U`. If the sequence is not as long as the structure, the
diagram is drawn without letters, with a message that says so.

### Pair probabilities

A `pair_probabilities` attribute (also `pair_probability` or `pairprob`),
holding one number between 0 and 1 per position, comma-separated, colors
the bases from light to dark blue, with a legend.

### In GFF3

```
chrR  demo  tRNA   1001  1076  .  +  .  Name=tRNA-Phe;SS_cons=(((((((%2C%2C<<<<________>>>>%2C<<<<<_______>>>>>%2C%2C%2C%2C%2C<<<<<_______>>>>>)))))))::::
chrR  demo  ncRNA  1201  1214  .  -  .  Name=hairpin;dot_bracket=.((((....))));pair_probabilities=0.10,0.62,0.64,0.66,0.68,0.10,0.10,0.10,0.10,0.78,0.80,0.82,0.84,0.10
```

(Columns are separated by tabs in a real file.) In GFF3 a comma separates several values of an attribute, so a WUSS
structure's commas must be written `%2C`, as above. (JBrowse's GFF3 reader
drops the empty values between repeated commas, so a structure written with
bare commas loses some; the plugin then says so.) A list of probabilities
can use bare commas.

## Drawings

| Drawing | What it is | What leaves the browser |
| --- | --- | --- |
| Built-in layout (default) | Loops on circles and helices as ladders (the "radiate" style of RNAplot), laid out without overlaps; for structures over 1,500 nt, an arc diagram | nothing |
| Arc diagram | the sequence on a line, with an arc over it for each pair | nothing |
| R2DT | the standard layout of the closest of R2DT's templates (rRNA, tRNA, RNase P, Rfam families) | the sequence (and, if you leave the box ticked, the structure) and your email address, to EMBL-EBI |
| RNAcentral | RNAcentral's own diagram (from R2DT) of a sequence it knows | only the RNAcentral identifier (URS) |

The built-in drawings label every tenth base, either by position in the RNA
or by genome coordinate, show 5′ and 3′, draw G·U pairs with a dot and
non-canonical pairs dashed, and show a base's position, partner and
probability as a tooltip. When there is not room for letters, bases are
drawn as dots. *Flip* mirrors the drawing.

### Privacy: R2DT and RNAcentral

**R2DT** runs on EMBL-EBI's servers
([Job Dispatcher](https://www.ebi.ac.uk/jdispatcher/)), which ask for an
email address with every job. The plugin never sends anything until you type
your address and press *Send to EBI and draw*; it explains what will be
sent, and keeps the address in your browser's local storage (key
`jbrowse-plugin-rna-structure:r2dt-email`), not in the session or on any
server but EBI's. There is no default address. Jobs are polled with
increasing intervals (up to 15 s), time out after 10 minutes, and can be
cancelled. The result can be downloaded as SVG or opened in
[RNAcanvas](https://rnacanvas.app).

**RNAcentral** diagrams are fetched for features whose name, ID, `Dbxref`
or `urs` attribute holds an RNAcentral identifier (`URS` and ten hexadecimal
digits, with or without a taxon suffix such as `_9606`); only the
identifier is sent.

Both services' SVGs are shown as images, so any script in them cannot run.

## Using it

The plugin is an ES module, so name it with `esmUrl` in the JBrowse
configuration (JBrowse 4.3 or later):

```json
{
  "plugins": [
    {
      "name": "RnaStructure",
      "esmUrl": "https://example.org/jbrowse-plugin-rna-structure/jbrowse-plugin-rna-structure.js"
    }
  ]
}
```

Serve the whole of `dist/` (the plugin loads its views and drawings from
`dist/chunks/` when they are first used). If the plugin is on another site
than JBrowse, that server must allow cross-origin requests (CORS).

### Configuration

All settings are optional, under `RnaStructurePlugin` in the top-level
`configuration`:

```json
{
  "configuration": {
    "RnaStructurePlugin": {
      "structureAttributes": ["structure", "secondary_structure", "dot_bracket", "ss", "SS_cons", "fold"],
      "r2dtUrl": "https://www.ebi.ac.uk/Tools/services/rest/r2dt",
      "rnacentralUrl": "https://rnacentral.org/api/v1"
    }
  }
}
```

| Setting | Default | |
| --- | --- | --- |
| `structureAttributes` | as above, without `fold` | the attributes to look in, in order (case is ignored) |
| `r2dtUrl` | EBI's | the R2DT REST service (for a mirror or a stand-in) |
| `rnacentralUrl` | RNAcentral's | the RNAcentral API |

## Building

From the workspace (`jbrowse/`), `pnpm install && pnpm build` builds every
plugin. On its own, from this directory:

```sh
pnpm install
pnpm build     # type-checks, then bundles into dist/
pnpm start     # rebuilds on change (development build)
pnpm serve     # serves this directory, with CORS, on port 9000
```

## Testing

```sh
pnpm test        # unit tests (Vitest, Node.js)
pnpm test:e2e    # in JBrowse Web, in headless Chromium (after pnpm build; needs Playwright)
pnpm demo        # serves the end-to-end test's JBrowse, to try by hand
pnpm preview     # SVGs of the test structures, to look at (RNA_PREVIEW_DIR=dir)
```

The unit tests cover the notations (including unbalanced and pseudoknotted
structures), the layout's geometry (backbone and pair distances, no
overlapping bases or crossing helices, for a hairpin, a tRNA cloverleaf, a
four-way junction, 5S and 6S RNAs and random structures of up to 600 nt),
the SVG drawing, and the R2DT and RNAcentral clients against stand-ins of
the services (polling, timeouts, cancellation, errors).

The end-to-end test serves JBrowse Web with the built plugin, a demo genome
(both inline and as an indexed FASTA file) with structured features, and
stand-ins for R2DT and RNAcentral, then checks the feature panel, the view,
and each drawing. Give it a directory to save screenshots in:
`node test/e2e.mjs shots/`. It uses the JBrowse Web in the workspace's
`.jbrowse/` (downloading it the first time) or the one `JBROWSE_WEB` names,
and finds Playwright through `NODE_PATH` if it is not installed here.

## Source

| File | What it does |
| --- | --- |
| `src/index.ts` | the plugin: registers the view and the feature-panel section, and the *Add* menu item |
| `src/notation.ts` | reads dot-bracket, WUSS and xrate structures; pairs, pseudoknots, helices |
| `src/layout.ts` | the radiate layout, the arc layout, and label placement (pure functions) |
| `src/components/StructureDiagram.tsx` | draws a layout as SVG |
| `src/feature.ts` | finds the structure, sequence, probabilities and URS of a feature |
| `src/genomeSequence.ts` | fetches the reference sequence under a feature |
| `src/sequence.ts` | reverse complement, U for T, base-pair kinds |
| `src/record.ts` | splits a pasted FASTA or Vienna record |
| `src/r2dt.ts`, `src/rnacentral.ts`, `src/net.ts` | the web-service clients: polling, timeouts, cancellation |
| `src/FeaturePanel/` | the "Secondary structure" section of feature details |
| `src/RnaStructureView/` | the RNA structure view |
| `src/config.ts` | the plugin's settings |

## Notes on JBrowse 4.3

- In JBrowse 4.3, the sequence adapter of an inline assembly
  (`FromConfigSequenceAdapter`) cannot fetch a region's sequence
  (`CoreGetSequence` fails); the plugin then reads the sequence from the
  adapter's features instead.
- `Core-extraFeaturePanel` holds one panel: a later plugin that adds one
  replaces an earlier plugin's. This plugin keeps any panel added before it
  for features that have no structure.

## License

Apache License 2.0, like JBrowse: see [LICENSE](LICENSE).
