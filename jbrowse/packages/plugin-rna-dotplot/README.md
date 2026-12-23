# jbrowse-plugin-rna-dotplot

A [JBrowse 2](https://jbrowse.org/jb2/) plugin that shows RNA base-pair
probabilities as a Hi-C-style triangle: the upper half of an RNA dot plot,
rotated by 45° so that the sequence runs along the genome. A pair of bases
i < j is a diamond below the genome, midway between them, at a depth
proportional to j − i; a helix is a vertical stack of diamonds, and
alternative structures are fainter diamonds elsewhere.

The drawing is done by JBrowse's own Hi-C track (`HicTrack`,
`LinearHicDisplay`, both in JBrowse Web). This plugin adds only:

- **BasePairProbabilityAdapter**, which serves base pairs to that track as a
  contact matrix whose values are probabilities, from the same `pairs` that
  the arc plugin (`plugin-rna-arcs`) and the xrate analyses use, from BEDPE
  files, or from ViennaRNA dot plots;
- a color scale for such tracks that shows the probability itself (JBrowse's
  Hi-C colors follow the counts it has loaded; see [Colors](#colors)).

## Building

```sh
cd jbrowse               # the pnpm workspace that holds the plugins
pnpm install
pnpm build               # all the plugins; or, in packages/plugin-rna-dotplot, this one
```

`dist/` holds the plugin (`jbrowse-plugin-rna-dotplot.js`) and the adapter,
which JBrowse loads only when a track uses it (`chunks/`). Serve the whole
directory, and name the plugin with `esmUrl` (JBrowse 5 or later):

```json
{
  "plugins": [
    { "name": "RnaDotplot", "esmUrl": "https://example.org/jbrowse-plugin-rna-dotplot/jbrowse-plugin-rna-dotplot.js" }
  ]
}
```

## A track

```json
{
  "type": "HicTrack",
  "trackId": "purine-bpp",
  "name": "Purine riboswitch: base-pair probabilities",
  "assemblyNames": ["purine"],
  "adapter": {
    "type": "BasePairProbabilityAdapter",
    "refName": "chrT",
    "pairs": [[100, 140, 0.98], [101, 139, 0.95], [102, 138]]
  }
}
```

That is all a track needs: the plugin gives every `HicTrack` whose adapter is
a `BasePairProbabilityAdapter` a `LinearHicDisplay` with the probability
color (through JBrowse's `Core-preProcessTrackConfig` extension point). The
same track, written out in full, as other programs may prefer to emit it:

```json
{
  "type": "HicTrack",
  "trackId": "purine-bpp",
  "name": "Purine riboswitch: base-pair probabilities",
  "assemblyNames": ["purine"],
  "adapter": {
    "type": "BasePairProbabilityAdapter",
    "refName": "chrT",
    "pairs": [[100, 140, 0.98], [101, 139, 0.95], [102, 138]]
  },
  "displays": [
    {
      "type": "LinearHicDisplay",
      "height": 300,
      "legend": { "show": true },
      "encoding": {
        "color": {
          "scale": { "type": "linear", "domainMin": 0, "domainMax": 1 },
          "legend": { "title": "Pairing probability" }
        }
      }
    }
  ]
}
```

Display settings given in `displays` (`height`, say, or another
`encoding.color`) are kept; the plugin fills in only the color scale and its
key, and only where the configuration does not.

### The pairs

`pairs` is the data contract shared with plugin-rna-arcs and the xrate
analyses: `pairs` is an array of `[i, j]` or `[i, j, p]`, with i < j the
0-based genome positions of the two paired bases on `refName`, and p, if
present, the pair's probability (0..1; a pair without p counts as 1).

A pair given as i > j is taken as j < i (a pair is unordered); i = j, a
position that is not an integer ≥ 0, or a probability outside 0..1 is an
error, which the track shows, naming the pair. Positions are genome
positions, so a structure on the reverse strand needs no other setting.

### Adapter settings

| Setting | Meaning |
| --- | --- |
| `refName` | the reference sequence that `pairs` and `dotPlotLocation` are on; if set, pairs on other sequences in a BEDPE file are ignored |
| `pairs` | base pairs on `refName`, as above |
| `pairsLocation` | base pairs in a BEDPE file (below) |
| `dotPlotLocation`, `start` | a ViennaRNA dot plot (below), of a sequence whose first base is at the 1-based genome position `start` on `refName` |
| `minProbability` | pairs less probable than this are not shown (default 0; pairs of probability 0 are never shown) |

The sources can be combined; the track shows all their pairs.

### File formats

**BEDPE** (`pairsLocation`): tab-separated
`chrom1 start1 end1 chrom2 start2 end2 [name [score ...]]`, 0-based starts,
one line per pair, the score being the probability (1 if absent or `.`):

```
chrT	100	101	chrT	140	141	pair1	0.98
chrT	101	102	chrT	139	140	pair2	0.95
```

The pair is (start1, start2); the ends are not used. Lines starting with
`#`, `track` or `browser` are skipped, as are pairs between two chromosomes
and BEDPE's unpaired entries (chromosome `.`, start −1).

**ViennaRNA dot plots** (`dotPlotLocation`, with `refName` and `start`): the
`*_dp.ps` files of `RNAfold -p` and `RNAplfold`. The base-pair probabilities
are their `i j sqrt(p) ubox` lines (1-based positions in the folded
sequence); the `lbox` lines (the MFE structure) are ignored.

### Adding a track at run time

```js
session.addSessionTrackConf({
  type: 'HicTrack',
  trackId,
  name,
  assemblyNames: [assemblyName],
  adapter: { type: 'BasePairProbabilityAdapter', refName, pairs },
  // optional: squeeze the whole triangle into the track's height
  displayDefaults: { heightMode: 'fit' },
})
view.showTrack(trackId)
```

`showTrack` refuses a track from another assembly, so call it on the views on
the track's own.

Inline `pairs` travel with every request the track makes to JBrowse's
worker, so for thousands of pairs prefer a `minProbability` (or leave weak
pairs out when making the track), or a BEDPE file.

## How it is drawn

`LinearHicDisplay` asks the adapter for `getHeader`, the bin sizes and
normalizations on offer (the bin sizes are 1, 5, 10, 20, 50, … bp; pairs have
no normalization to choose between, which Hi-C spells `NONE`), and then for
`getMultiRegionContactRecords(regions, { resolution })`, a matrix per pair of
displayed regions: `bin1`, `bin2` and `counts`, which here hold probabilities.
It draws each contact as a square of the bin size, rotated by −45°. Only pairs
with both bases in view are drawn: as for Hi-C contacts, a pair that reaches
outside the view appears when you zoom out.

### Bins

The display takes the coarsest bin size that is at most twice the bp per pixel,
so at base level each pair is a diamond of its own, and a bin's value is the
**maximum** probability of the pairs in it, not the sum (Hi-C read counts are
summed), so a strong pair stays visible, with its own probability, however far
out you zoom. The track menu's *Finer / Coarser resolution* steps the bins.

### Colors

The color is `encoding.color`, as every other display's is. The plugin's scale
runs from 0 to 1, so a pair of probability 0.5 looks the same whatever else is
in view, and the key says what the colors mean. The Hi-C display's own scale
follows the counts it has loaded, which would show a lone 0.05 pair as strongly
as a 0.99 one; a track that wants it, or another ramp, can say so.

A color channel is written whole, not member by member, so a track that names
`encoding.color` replaces the plugin's channel entirely — scale, key and all —
and spells out every part it wants. Another ramp over the probability domain is
therefore

```json
"encoding": {
  "color": {
    "scale": { "type": "linear", "domainMin": 0, "domainMax": 1, "scheme": "viridis" },
    "legend": { "title": "Pairing probability" }
  }
}
```

and leaving `domainMin` and `domainMax` out is how a track asks for the Hi-C
display's own count-following scale.

*Log scale* in the track menu writes `scale.type: "symlog"`, which is
log(1 + p): on a domain of 0 to 1 that is close to a straight line, so it does
little to a probability — p = 0.05 sits at 0.07 of the ramp against 0.05 on the
linear scale. What lifts weak alternative pairs off the floor is a plain log
scale over three decades, which spreads the weak pairs across most of the ramp
and puts p = 0.05 at 0.57:

```json
"encoding": {
  "color": {
    "scale": { "type": "log", "domainMin": 0.001, "domainMax": 1 },
    "legend": { "title": "Pairing probability" }
  }
}
```

Every pair below `domainMin` paints as the bottom of the ramp. Symlog earns its
keep on counts, which is what the Hi-C display's toggle is for. The toggle only
knows symlog, so with `type: "log"` configured the *Log scale* box reads
checked, and clearing it and ticking it again writes `symlog` with no way back:
the plain log scale comes back only through *Edit plot*.

*Fit to track height* in the track menu's *Layout* (`heightMode: "fit"`)
squeezes the triangle of the whole view into the track, where the default
geometry puts pairs further apart than twice the track's height below its
bottom edge. Hovering over a diamond shows its probability.

## Testing

```sh
pnpm test        # unit tests (Node.js)
pnpm test:e2e    # JBrowse Web in headless Chromium (needs Playwright)
pnpm demo        # serves the same demo, to try by hand
```

The unit tests cover the `pairs` contract, BEDPE and dot-plot reading,
binning and bin sizes, the adapter as the Hi-C track calls it, and the track
configuration. The end-to-end test copies JBrowse Web into `jbrowse/.jbrowse/`
the first time (or set `JBROWSE_WEB` to a copy). Its
demo genome, `chrT`, is a purine riboswitch (the first row of
`test/data/purine.stock`, at 2451–2550) between stretches of pseudo-random
sequence, with the consensus structure (`SS_cons`) as pairs of made-up
probabilities and some weaker alternative pairs (`test/purine.mjs`). It
shows the pairs inline, from a BEDPE file, and in a track added at run time,
checks that they are drawn at full zoom and zoomed out (with the bins and
colors described above) without errors, and, given a directory
(`node test/e2e.mjs DIR`), saves screenshots there.

## Source

| File | Purpose |
| --- | --- |
| `src/index.ts` | registers the adapter, and the color for its tracks |
| `src/basePairs.ts` | reading pairs, BEDPE and dot plots; resolutions; binning |
| `src/trackConfig.ts` | the probability color, and the display it goes on |
| `src/BasePairProbabilityAdapter/` | the adapter and its settings |

## License

Apache License 2.0, like JBrowse: see [LICENSE](LICENSE).
