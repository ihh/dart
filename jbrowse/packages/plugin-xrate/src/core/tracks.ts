// JBrowse track configurations for an analysis's results. Results are held
// in the configurations themselves (inline features or values), so a saved
// session shows them again without rerunning xrate.
//
// Base pairs are shown with the RNA arcs plugin (plugin-rna-arcs:
// BasePairAdapter in a FeatureTrack, drawn by its LinearBasePairArcDisplay,
// or by JBrowse's LinearPairedArcDisplay in a VariantTrack with versions of
// the plugin that have no display of their own) and the RNA dot plot plugin (plugin-rna-dotplot: BasePairProbabilityAdapter
// in a HicTrack, a Hi-C-style triangle) when they are installed. Both take
// the same data: refName, and pairs as [i, j] or [i, j, probability], 0-based
// genome positions, i < j. Without them, base pairs are features drawn by
// JBrowse's own arc display; without the dot plot plugin, a probability
// track shows its pairs as arcs.

import type { AnalysisResult, ResultTrack } from './results'

export interface TrackContext {
  assemblyName: string
  // a prefix that makes track ids unique to this run
  runId: string
  // the analysis, for track names and categories
  analysisName: string
  // what produced the tracks: parameters, xrate's version, command lines
  metadata: Record<string, unknown>
  // whether an adapter type is available (i.e. its plugin is installed)
  hasAdapter: (type: string) => boolean
  // whether a display type is available (if not given, any display is)
  hasDisplay?: (type: string) => boolean
}

export type TrackConfiguration = Record<string, unknown> & { trackId: string; type: string; name: string }

function pairFeatures(track: Extract<ResultTrack, { kind: 'basePairs' }>, trackId: string) {
  return track.pairs.map(([i, j, p]) => ({
    uniqueId: `${trackId}-${i}-${j}`,
    refName: track.refName,
    start: i,
    end: j + 1,
    type: 'base_pair',
    name: `${i + 1}–${j + 1}`,
    ...(p === undefined ? {} : { score: p, probability: p }),
  }))
}

export function trackConfiguration(track: ResultTrack, context: TrackContext): TrackConfiguration {
  const trackId = `${context.runId}-${track.id}`
  const common = {
    trackId,
    name: track.name,
    description: track.description,
    category: ['xrate', context.analysisName],
    assemblyNames: [context.assemblyName],
    metadata: { ...context.metadata, description: track.description },
  }
  if (track.kind === 'values') {
    return {
      ...common,
      type: 'QuantitativeTrack',
      adapter: { type: 'XrateValuesAdapter', refName: track.refName, start: track.start, values: track.values },
      displays: [
        {
          type: 'LinearWiggleDisplay',
          displayId: `${trackId}-LinearWiggleDisplay`,
          ...(track.min === undefined ? {} : { minScore: track.min }),
          ...(track.max === undefined ? {} : { maxScore: track.max }),
        },
      ],
    }
  }
  if (track.kind === 'features') {
    return {
      ...common,
      type: 'FeatureTrack',
      adapter: { type: 'FromConfigAdapter', features: track.features },
      displays: [
        {
          type: 'LinearBasicDisplay',
          displayId: `${trackId}-LinearBasicDisplay`,
          renderer: { type: 'SvgFeatureRenderer', color1: "jexl:get(feature,'color') || 'goldenrod'" },
        },
      ],
    }
  }
  // base pairs
  if (track.show === 'probabilities' && context.hasAdapter('BasePairProbabilityAdapter')) {
    // plugin-rna-dotplot gives the display a color that shows each pair's
    // probability itself (JBrowse's Hi-C colors are relative to the view)
    return {
      ...common,
      type: 'HicTrack',
      adapter: { type: 'BasePairProbabilityAdapter', refName: track.refName, pairs: track.pairs },
      displays: [{ type: 'LinearHicDisplay', displayId: `${trackId}-LinearHicDisplay` }],
    }
  }
  if (context.hasAdapter('BasePairAdapter') && (context.hasDisplay?.('LinearBasePairArcDisplay') ?? true)) {
    return {
      ...common,
      type: 'FeatureTrack',
      adapter: { type: 'BasePairAdapter', refName: track.refName, pairs: track.pairs },
      // arcs joining the centres of the paired bases, shaded by probability
      displays: [{ type: 'LinearBasePairArcDisplay', displayId: `${trackId}-LinearBasePairArcDisplay`, height: 150 }],
    }
  }
  if (context.hasAdapter('BasePairAdapter')) {
    return {
      ...common,
      type: 'VariantTrack',
      adapter: { type: 'BasePairAdapter', refName: track.refName, pairs: track.pairs },
      displays: [
        {
          type: 'LinearPairedArcDisplay',
          displayId: `${trackId}-LinearPairedArcDisplay`,
          // shaded by probability (plugin-rna-arcs's jexl function)
          color: 'jexl:basePairColor(feature)',
          height: 150,
        },
      ],
    }
  }
  return {
    ...common,
    type: 'FeatureTrack',
    adapter: { type: 'FromConfigAdapter', features: pairFeatures(track, trackId) },
    displays: [{ type: 'LinearArcDisplay', displayId: `${trackId}-LinearArcDisplay` }],
  }
}

export function trackConfigurations(result: AnalysisResult, context: TrackContext) {
  return result.tracks
    .filter((track) => (track.kind === 'features' ? track.features.length : track.kind === 'values' ? track.values.length : track.pairs.length))
    .map((track) => trackConfiguration(track, context))
}
