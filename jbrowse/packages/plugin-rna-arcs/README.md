# jbrowse-plugin-rna-arcs

A [JBrowse 2](https://jbrowse.org/jb2/) plugin (JBrowse 5 or later) that
draws RNA base pairs as arcs over the genome: one arc per pair, from one
paired base to the other, its height growing with the pair's span, and
shaded by the pair's probability when it has one.

The pairs can come from

- a list of pairs in the track's configuration (what the xrate analyses
  write),
- a BEDPE file, or
- the secondary structures of another adapter's features (a GFF file, say),
  in dot-bracket, WUSS or xrate notation.

The plugin adds one thing: an adapter, `BasePairAdapter`, which makes one
feature per base pair. JBrowse's own mark display draws them, as `link` marks
(see [How it is drawn](#how-it-is-drawn)); the plugin gives a base-pair track
that display. It needs JBrowse 5, and does not depend on the xrate plugin or
on the RNA structure plugin.

## Base pairs tracks

A track of base pairs is a `FeatureTrack` with a `BasePairAdapter`. The plugin
gives such a track its display, so this is all a track needs:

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
  }
}
```

What the track says itself wins, and the arcs fill in around it. Any mark
setting can be given either in the track's `displayDefaults` or in a
`LinearMarkDisplay` entry of its `displays`: `height`, the plot's height in
pixels (150 by default), the arcs' `strokeWidth`, or another `encoding.color`;
the color of a pair without a probability is `encoding.color.scale.invalid`. A
whole `marks` array replaces the arcs.

A track opens on the first display its `displays` names, so a track that names
one of its own keeps it: `"displays": [{ "type": "LinearBasicDisplay" }]` draws
the pairs as boxes, with the arcs offered beside it in the track menu's
*Display types*. The arcs are a track's first display only where it names none.

Only a `FeatureTrack` is given the arcs. The mark display also registers on
`VariantTrack` and on several other track types, but the plugin seeds none of
them, so a base-pair track is written as a `FeatureTrack` whatever the pairs
came from.

Hovering over an arc shows the pair's positions and probability; clicking it
shows its details (positions, probability, and where it came from).

### Coming from the JBrowse 4.3 plugin

This plugin targets JBrowse 5 and carries nothing forward from 4.3. **Delete
any `displays` entry naming `LinearBasePairArcDisplay`**, as the 4.3 README
told every track to write, and let the plugin give the track its display.

A track configuration that still names it opens as arcs anyway: JBrowse drops
a display type it does not know, with a warning on the console, and the
plugin's own entry is there beside it. A **session** saved by the 4.3 plugin
is the case that fails — it holds a display of that type rather than a name in
a configuration, so the track is kept but not shown, reported as waiting on a
plugin that is in fact installed. There is no migration: open the track again
from its configuration.

A `VariantTrack` with `LinearPairedArcDisplay` is the same story: write the
track as a `FeatureTrack` with a `BasePairAdapter` and no `displays`.

The jexl function `basePairColor` is gone with that display, since the mark's
own `encoding.color` shades each arc by probability.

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

## How it is drawn

JBrowse's `LinearMarkDisplay` draws each pair as a `link` mark, a curve from
one paired base to the other:

```json
{
  "mark": { "type": "link", "interpolate": "nested", "bandPosition": 0.5 },
  "encoding": {
    "x2": { "refName": "mate.refName", "pos": "mate.start" },
    "strokeWidth": 2,
    "color": {
      "field": "score",
      "scale": {
        "type": "linear",
        "domainMin": 0,
        "domainMax": 1,
        "range": ["#cce3fd", "#6aabf1", "#2370cd", "#0e3d7e"],
        "invalid": "#1b64be"
      },
      "legend": { "title": "Pairing probability" }
    }
  }
}
```

- `bandPosition: 0.5` stands each foot on the centre of its base, where 0 (the
  default) is the base's left edge, which is where a breakpoint between two
  bases lies.
- `interpolate: "nested"` raises each curve as the square root of its width, so
  a pair that lies inside another is drawn inside it at every point and arcs
  cross only where the pairs do (pseudoknots). The default, `dome`, gives every
  wide pair the same apex, which a nested pair can cross; `arc`, a true
  semicircle, leaves the track for a wide pair. A taller track keeps more of the
  long pairs in view.
- The color scale runs light (improbable, fading into the background) to dark
  (certain) over the pair's probability, which the adapter puts in `score`;
  `invalid` is the color of a pair that has none.

Both `nested` and `bandPosition` are JBrowse 5 settings
([ADR-303](https://github.com/GMOD/jbrowse-components/blob/main/agent-docs/architecture-decision-records/adr-303-a-nested-link-rises-as-the-root-of-its-width.md)),
added for base pairs. The 4.3 arc displays, which this plugin needed before
them, joined the left edges of the two bases and capped each arc's depth at the
track's height, so that nested arcs crossed.

## Building and testing

From this directory (with the workspace installed, `pnpm install` in
`jbrowse/`):

```sh
pnpm build       # dist/jbrowse-plugin-rna-arcs.js, an ES module plugin
pnpm test        # unit tests (Node.js): notations, BEDPE, the adapter, the track
pnpm test:e2e    # JBrowse Web in headless Chromium (needs Playwright)
pnpm demo        # serves the end-to-end test's demo, for trying it by hand
```

The end-to-end test serves JBrowse Web with the built plugin and a demo
genome holding two purine riboswitches from `test/data/purine.stock` (the
B. subtilis xpt guanine riboswitch on the plus strand, a second one on the
minus strand), with three tracks of base pairs: inline pairs with made-up
probabilities, a BEDPE file, and features with dot-bracket and WUSS
structures. It checks that each track draws one arc per pair, that the three
sources agree on where the arcs go, that arcs are shaded by probability, that
an arc is lower than every arc it lies inside, that each foot stands on the
centre of its base whichever way the view runs, that the tooltip and the
details panel work, zoomed in and out, and that the page logs no errors. `node test/e2e.mjs DIR` also saves screenshots in DIR.
It copies JBrowse Web into `../../.jbrowse/` the first time (or uses the copy
that `JBROWSE_WEB` names); Playwright is found through `NODE_PATH`.

To use the plugin in a JBrowse configuration:

```json
"plugins": [{ "name": "RnaArcs", "esmUrl": "https://example.org/jbrowse-plugin-rna-arcs.js" }]
```

(with `dist/chunks/` served next to it).

## License

Apache License 2.0, like JBrowse: see [LICENSE](LICENSE).
