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

The plugin adds an adapter, `BasePairAdapter`, which makes one feature per
base pair; a display, `LinearBasePairArcDisplay`, which draws each as an
arc joining the centres of its two bases; and a jexl function,
`basePairColor`, which colors the arcs by probability. It does not depend
on the xrate plugin or on the RNA structure plugin.

## Base pairs tracks

A track of base pairs is a `FeatureTrack` with a `BasePairAdapter` and that
display:

```json
{
  "type": "FeatureTrack",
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
      "type": "LinearBasePairArcDisplay",
      "displayId": "xrate-pfold-pairs-LinearBasePairArcDisplay",
      "height": 150
    }
  ]
}
```

- `color` defaults to `jexl:basePairColor(feature)`, which shades each arc
  by its pair's probability, from pale blue (near 0) to dark blue (1);
  pairs without a probability are drawn in a mid blue.
  `"color": "jexl:basePairColor(feature, 'darkred')"` draws those in the
  given color instead, and any other color or jexl expression may be given.
- `height` is the track's height in pixels (default 100). Short arcs are
  close to semicircles; longer ones deepen as the square root of their
  width, so that an arc eight times as wide as the track is deep just
  reaches its bottom, and wider ones run off it. A taller track keeps more
  of the long pairs in view.
- The `displays` entry comes first so that it is the display the track opens
  with; the track's other displays (the feature displays) still appear in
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
  where the arc ends;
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

## Why a display of its own

JBrowse 4.3 has two arc displays, both in JBrowse Web's standard build:

- `LinearPairedArcDisplay` draws an arc from each feature to its `mate`,
  over the whole view at once, colored by a jexl setting; hovering shows
  the feature's name and clicking opens its details. But an arc runs from
  the left edge of one base to the left edge of the other, so at base level
  arcs sit half a base left of the bases they join; and an arc's depth is
  half its width on screen, capped at the track's height, so that a long
  pair nested inside a longer one (the next pair of a stem) is as deep as
  it but narrower, falls faster near its ends, and crosses it.
- `LinearArcDisplay` (with `ArcRenderer`) draws an arc from each feature's
  start to its end, block by block. Its arc height is a jexl function of the
  feature alone, with no access to the zoom level, so arcs are tall and thin
  when zoomed out and flat when zoomed in; its "semicircles" mode does scale
  with the zoom, but is not limited to the track's height, so long pairs are
  cut off into two vertical lines. Its default line width (the logarithm of
  1 + score) also makes arcs with probabilities hairline-thin.

`LinearBasePairArcDisplay` extends `LinearPairedArcDisplay`'s model (feature
fetching, the jexl `color` setting, the feature details on click, SVG
export) and draws the arcs itself, in `src/LinearBasePairArcDisplay/geometry.ts`:

- each arc joins the centres of its two bases (0-based position p is drawn
  at p + 0.5), whichever way the view runs;
- where a semicircle on the arc's ends would be r below the top of the
  track, the arc is K (√(1 + 2r/K) − 1) below it, with K a sixth of the
  track's height: about r for short arcs, growing as √r for long ones. As
  the depth at every point grows with the distance to both ends, a pair
  nested inside another is drawn inside it at every point, so arcs cross
  only where the pairs cross (pseudoknots).

Arcs 1 pixel wide or less are not drawn, and, as for every feature
display, a view of more than 20 kb with many features asks to zoom in.
Tracks written for `LinearPairedArcDisplay` (a `VariantTrack` with a
`BasePairAdapter`) still work, with that display's drawing.

## Building and testing

From this directory (with the workspace installed, `pnpm install` in
`jbrowse/`):

```sh
pnpm build       # dist/jbrowse-plugin-rna-arcs.js, an ES module plugin
pnpm test        # unit tests (Node.js): notations, BEDPE, the adapter, colors, arc shapes
pnpm test:e2e    # JBrowse Web 4.3.0 in headless Chromium (needs Playwright)
pnpm demo        # serves the end-to-end test's demo, for trying it by hand
```

The end-to-end test serves JBrowse Web with the built plugin and a demo
genome holding two purine riboswitches from `test/data/purine.stock` (the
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

## License

Apache License 2.0, like JBrowse: see [LICENSE](LICENSE).
