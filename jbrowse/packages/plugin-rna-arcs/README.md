# jbrowse-plugin-rna-arcs

A [JBrowse 2](https://jbrowse.org/jb2/) plugin (JBrowse 4.3 or later) that
draws RNA base pairs as arcs over the genome: one arc per pair, from one
paired base to the other, its height growing with the pair's span, and
shaded by the pair's probability when it has one.

The pairs can come from

- a list of pairs in the track's configuration (what the xrate analyses
  write),
- a BEDPE file, or
- the secondary structures of another adapter's features (a GFF file, say),
  in dot-bracket, WUSS or xrate notation.

The plugin adds no display of its own. Its adapter, `BasePairAdapter`, makes
one feature per base pair in the form that JBrowse's own
`LinearPairedArcDisplay` (the display for BEDPE files and structural-variant
breakends) draws, and a jexl function, `basePairColor`, colors the arcs by
probability. It does not depend on the xrate plugin or on the RNA structure
plugin.

## Base pairs tracks

A track of base pairs is a `VariantTrack` (the track type that
`LinearPairedArcDisplay` belongs to) with a `BasePairAdapter` and that
display:

```json
{
  "type": "VariantTrack",
  "trackId": "xrate-pfold-pairs",
  "name": "Base pairs (xrate pfold)",
  "assemblyNames": ["hg38"],
  "category": ["xrate"],
  "adapter": {
    "type": "BasePairAdapter",
    "refName": "chr1",
    "pairs": [[100, 140, 0.98], [101, 139, 0.95], [102, 138]]
  },
  "displays": [
    {
      "type": "LinearPairedArcDisplay",
      "displayId": "xrate-pfold-pairs-LinearPairedArcDisplay",
      "color": "jexl:basePairColor(feature)",
      "height": 150
    }
  ]
}
```

- `color: "jexl:basePairColor(feature)"` shades each arc by its pair's
  probability, from pale blue (near 0) to dark blue (1); pairs without a
  probability are drawn in a mid blue. `basePairColor(feature, 'darkred')`
  draws those in the given color instead. Without the `color` setting, the
  display's own default makes every arc brown.
- `height` is the track's height in pixels. An arc's height is half its
  width on screen, up to the track's height, so a taller track keeps long
  pairs round when zoomed in. The default is 100.
- The `displays` entry comes first so that it is the display the track opens
  with; the track's other displays (the variant displays) still appear in
  its menu.

Hovering over an arc shows the pair's positions and probability; clicking it
shows its details (positions, probability, and where it came from).

### The `pairs` data contract

Shared with the xrate analyses and with `plugin-rna-dotplot`:

> `pairs` is an array of `[i, j]` or `[i, j, p]`, with i < j the 0-based
> genome positions of the two paired bases on `refName`, and p, if present,
> the pair's probability (0..1).

So `[100, 140, 0.98]` pairs the bases at 1-based positions 101 and 141 with
probability 0.98. A pair given as `[j, i]` is read as `[i, j]`; anything else
that breaks the contract (a position that is not a non-negative integer, a
base paired with itself, a probability outside 0..1, pairs without a
`refName`) is an error, shown in the track, that says which pair is wrong.

## BasePairAdapter

| Slot | Default | Meaning |
| --- | --- | --- |
| `pairs` | `[]` | base pairs, as above |
| `refName` | `""` | the sequence the positions in `pairs` are on |
| `pairsLocation` | none | a BEDPE file of base pairs (plain or gzipped) |
| `subadapter` | none | a feature adapter whose features carry secondary structures |
| `structureAttributes` | `["structure", "secondary_structure", "dot_bracket", "ss", "SS_cons"]` | the attributes that may hold a structure (case is ignored, so `ss_cons`, as a GFF3 parser leaves `SS_cons`, matches); the first one a feature has is used |
| `minProbability` | `0` | leave out pairs whose probability is below this; pairs without a probability are kept |

Any combination of `pairs`, `pairsLocation` and `subadapter` can be given;
the track shows the pairs of all of them.

Each base pair is a feature with

- `start` = i and `end` = j + 1, so that it is fetched whenever its arc
  crosses the view, even when both bases are off screen;
- `mate` = `{ refName, start: j, end: j + 1 }`, the second base, which is
  where `LinearPairedArcDisplay` ends the arc;
- `left_base` and `right_base`, the 1-based positions of the two bases;
- `score`, the probability, if there is one;
- `name`, for the tooltip: for example `base pair 101–141, p = 0.98`, or
  `P1: 301–341, p = 0.9` for a BEDPE line named P1, or
  `tRNA-Phe: 1–72` for a pair from the structure of a feature named
  tRNA-Phe (which is also recorded as `source_name`);
- `type` = `base_pair`, and, for pairs from a structure, the feature's
  `strand`.

### BEDPE files

One base pair per line, tab-separated (or, failing tabs, space-separated):

```
#chrom1	start1	end1	chrom2	start2	end2	name	score
chrT	300	301	chrT	340	341	P1	0.9
chrT	301	302	chrT	339	340	P1	0.85
chrT	305	306	chrT	320	321
```

Coordinates are 0-based and half-open, as in BED, and each end is one base
(`end = start + 1`); both bases are on the same sequence. The name (column 7,
`.` for none) labels the pair, and the score (column 8), if present and not
`.`, is the pair's probability, so it must be between 0 and 1. Further
columns are ignored, as are blank lines and lines starting with `#`,
`track` or `browser`.

### Structures on features

With a `subadapter`, a feature with a structure attribute (on the feature
itself or on any of its subfeatures) gives the pairs of that structure. The
structure covers the feature from start to end, one character per base,
reading 5' to 3' along the feature's strand: on the minus strand, character
k (from 0) is the base at `end - 1 - k`. For example, with a GFF3 file:

```json
{
  "type": "BasePairAdapter",
  "subadapter": {
    "type": "Gff3Adapter",
    "gffLocation": { "uri": "riboswitches.gff3" }
  }
}
```

One parser reads all these notations, since they agree where they overlap:

| Notation | Pairs | Unpaired |
| --- | --- | --- |
| dot-bracket (including extended dot-bracket) | `()`, and `[]`, `{}`, `<>`, `Aa`, `Bb`, ... for pseudoknots | `.` |
| WUSS (Rfam's `SS_cons`) | `<>`, `()`, `[]`, `{}`; `Aa`, `Bb`, ... for pseudoknots (upper case opens, lower case closes) | `:`, `,`, `_`, `-`, `~`, `.` |
| xrate's annotation rows | `<>` | `.`, `,`, `_`, `-` |

Each kind of bracket, and each letter, is matched separately, so pseudoknots
may cross other pairs. A GFF3 parser splits attribute values at commas, which
WUSS uses for unpaired bases, so a list value is joined with commas again.
An unbalanced structure, an unexpected character, or a structure whose length
is not the feature's, is an error naming the feature and the position, such
as `tRNA-Phe (chr1:1001-1072): unmatched '(' at position 3 of the structure`.

## Why `LinearPairedArcDisplay`

JBrowse 4.3 has two arc displays, both in JBrowse Web's standard build:

- `LinearPairedArcDisplay` draws an arc from each feature to its `mate`,
  over the whole view at once. An arc's height is half its width on screen,
  up to the track's height, at any zoom level; arcs are colored by a jexl
  setting; hovering shows the feature's name and both ends; clicking opens
  the feature's details.
- `LinearArcDisplay` (with `ArcRenderer`) draws an arc from each feature's
  start to its end, block by block. Its arc height is a jexl function of the
  feature alone, with no access to the zoom level, so arcs are tall and thin
  when zoomed out and flat when zoomed in; its "semicircles" mode does scale
  with the zoom, but is not limited to the track's height, so long pairs are
  cut off into two vertical lines. Its default line width (the logarithm of
  1 + score) also makes arcs with probabilities hairline-thin.

So this plugin uses `LinearPairedArcDisplay` and gives each base pair a
`mate`. (`LinearArcDisplay` would draw the same features, as it needs only a
start and an end; it would need a zoom-dependent arc height to draw base
pairs well.) Two limitations of `LinearPairedArcDisplay` remain:

- an arc runs from the left edge of base i to the left edge of base j, so
  when zoomed in to single bases it is half a base left of the bases'
  centers;
- arcs narrower than 2 pixels are not drawn, and, as for every feature
  display, a view of more than 20 kb with many features asks to zoom in.

## Building and testing

From this directory (with the workspace installed, `pnpm install` in
`jbrowse/`):

```sh
pnpm build       # dist/jbrowse-plugin-rna-arcs.js, an ES module plugin
pnpm test        # unit tests (Node.js): notations, BEDPE, the adapter, colors
pnpm test:e2e    # JBrowse Web 4.3.0 in headless Chromium (needs Playwright)
pnpm demo        # serves the end-to-end test's demo, for trying it by hand
```

The end-to-end test serves JBrowse Web with the built plugin and a demo
genome holding two purine riboswitches from `data/xrate/Purine.stock` (the
B. subtilis xpt guanine riboswitch on the plus strand, a second one on the
minus strand), with three tracks of base pairs: inline pairs with made-up
probabilities, a BEDPE file, and features with dot-bracket and WUSS
structures. It checks that each track draws one arc per pair, that the three
sources agree on where the arcs go, that arcs are shaded by probability,
that the tooltip and the details panel work, zoomed in and out, and that the
page logs no errors. `node test/e2e.mjs DIR` also saves screenshots in DIR.
It downloads JBrowse Web into `../../.jbrowse/` the first time (or uses the
copy that `JBROWSE_WEB` names); Playwright is found through `NODE_PATH`.

To use the plugin in a JBrowse configuration:

```json
"plugins": [{ "name": "RnaArcs", "esmUrl": "https://example.org/jbrowse-plugin-rna-arcs.js" }]
```

(with `dist/chunks/` served next to it).
