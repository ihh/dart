# jbrowse-plugin-rna-dotplot

A [JBrowse 2](https://jbrowse.org/jb2/) plugin that shows RNA base-pair
probabilities as a Hi-C-style triangle: the upper half of an RNA dot plot,
rotated by 45° so that the sequence runs along the genome. A pair of bases
i < j is a diamond below the genome, midway between them, at a depth
proportional to j − i; a helix is a vertical stack of diamonds, and
alternative structures are fainter diamonds elsewhere.

The drawing is done by JBrowse's own Hi-C track (`HicTrack`,
`LinearHicDisplay`, `HicRenderer`, all in JBrowse Web 4.3). This plugin adds
only:

- **BasePairProbabilityAdapter**, which serves base pairs to that track as a
  contact matrix whose values are probabilities, from the same `pairs` that
  the arc plugin (`plugin-rna-arcs`) and the xrate analyses use, from BEDPE
  files, or from ViennaRNA dot plots;
- a color for such tracks that shows the probability itself (JBrowse's Hi-C
  colors are scaled to the strongest contact in view; see
  [Colors](#colors)).

## Building

```sh
cd jbrowse               # the pnpm workspace that holds the plugins
pnpm install
pnpm build               # all the plugins; or, in packages/plugin-rna-dotplot, this one
```

`dist/` holds the plugin (`jbrowse-plugin-rna-dotplot.js`) and the adapter,
which JBrowse loads only when a track uses it (`chunks/`). Serve the whole
directory, and name the plugin with `esmUrl` (JBrowse 4.3 or later):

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
      "renderer": {
        "type": "HicRenderer",
        "color": "jexl:colorString(alpha(baseColor, useLogScale ? max(0, 1 + log10(count) / 3) : count))"
      }
    }
  ]
}
```

Display settings given in `displays` (such as `height`, or the renderer's
`baseColor`, default red) are kept; the plugin fills in only the color, and
only if it is not given.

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
| `resolutionMultiplier` | makes the bins coarser at every zoom level (default 1), as for JBrowse's `HicAdapter` |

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
session.addTrackConf(trackConfig)
view.showTrack(trackConfig.trackId)
// or, squeezing the whole triangle into the track's height:
view.showTrack(trackConfig.trackId, {}, { mode: 'adjust' })
```

`src/trackConfig.ts` builds the configuration
(`basePairProbabilityTrack({ trackId, name, assemblyName, refName, pairs,
minProbability })`); it has no dependencies, so other plugins can use it.

Inline `pairs` travel with every request the track makes to JBrowse's
worker, so for thousands of pairs prefer a `minProbability` (or leave weak
pairs out when making the track), or a BEDPE file.

## How it is drawn

JBrowse 4.3's `LinearHicDisplay` asks its renderer, `HicRenderer`, to draw
the regions in view; the renderer asks the adapter for
`getMultiRegionContactRecords(regions, { bpPerPx, resolution })`, records
`{ bin1, bin2, counts, region1Idx, region2Idx }`, and for `getResolution`,
the bin size, and draws each record as a square of that size, rotated by
−45°, colored by its `counts`. The display also asks for `getHeader` (for
its normalizations; there are none here) and, through its feature-density
check, `getMultiRegionFeatureDensityStats` (here always 0, so it never
refuses to draw). Only pairs with both bases in view are drawn: as for Hi-C
contacts, a pair that reaches outside the view appears when you zoom out.

### Bins

At high zoom each base is its own bin, so each pair is one diamond. When
zoomed out, the bin size is the largest of 1, 2, 5, 10, 20, 50, … bp that is
at most two pixels (JBrowse's rule for `.hic` files), and a bin's value is
the **maximum** probability of the pairs in it, not the sum (Hi-C read
counts are summed), so a strong pair stays visible, with its own
probability, however far out you zoom. The track menu's *Resolution → Finer
/ Coarser resolution* halves or doubles the bins.

### Colors

A bin is drawn in the renderer's `baseColor` (default red) with opacity
equal to its probability: the scale is absolute, so a pair of probability
0.5 looks the same whatever else is in view, and white is 0. With the track
menu's *Use log scale*, the opacity is 1 + log₁₀(p)/3 instead, from 0 at
p = 0.001 to 1 at p = 1, which shows weak alternative pairs.

Other items of the Hi-C track menu follow Hi-C's conventions:

- *Color scheme* (Fall, Viridis, Juicebox) switches to Hi-C's scale, which
  is relative: it saturates at 1/20 of the highest value in view, so all but
  the weakest pairs look the same. *Default* restores the probability
  scale. With those schemes, *Use log scale* is not meaningful (its scale
  starts at 1).
- *Show legend* draws Hi-C's legend: a transparent-to-red bar from 0 to the
  highest probability in view, rounded. It matches the default colors only
  when the highest probability in view is close to 1; full red always means
  p = 1.
- *Rendering mode*: *Triangular* (default) keeps the dot plot's geometry,
  so pairs further apart than twice the track's height (in pixels) are below
  its bottom edge: make the track taller, or choose *Adjust to height of
  display*, which squeezes the triangle of the whole view into the track.
- Hovering over a diamond shows its probability (*Score*).

## Testing

```sh
pnpm test        # unit tests (Node.js)
pnpm test:e2e    # JBrowse Web in headless Chromium (needs Playwright)
pnpm demo        # serves the same demo, to try by hand
```

The unit tests cover the `pairs` contract, BEDPE and dot-plot reading,
binning and resolutions, the adapter as the Hi-C track calls it, and the
track configuration. The end-to-end test downloads JBrowse Web 4.3.0 into
`jbrowse/.jbrowse/` the first time (or set `JBROWSE_WEB` to a copy). Its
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
| `src/trackConfig.ts` | the probability color, and track configurations |
| `src/BasePairProbabilityAdapter/` | the adapter and its settings |

## License

Apache License 2.0, like JBrowse: see [LICENSE](LICENSE).
