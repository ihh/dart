// JBrowse track configurations for an analysis's results. Results are held
// in the configurations themselves (inline features or values), so a saved
// session shows them again without rerunning xrate.
//
// Base pairs are drawn as arcs by JBrowse's own mark display. The RNA dot plot
// plugin (plugin-rna-dotplot: BasePairProbabilityAdapter in a HicTrack, a
// Hi-C-style triangle), when it is installed, shows a probability track
// instead. The RNA arcs plugin's BasePairAdapter, when it is installed, holds
// the pairs more compactly than one feature each. Both adapters take the same
// data: refName, and pairs as [i, j] or [i, j, probability], 0-based genome
// positions, i < j.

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
}

export type TrackConfiguration = Record<string, unknown> & { trackId: string; type: string; name: string }

// An arc from the centre of one paired base to the centre of the other, shaded
// by the pair's probability. Nested links cross only where the pairs do.
const BASE_PAIR_MARK = {
  mark: { type: 'link', interpolate: 'nested', bandPosition: 0.5 },
  encoding: {
    x2: { refName: 'mate.refName', pos: 'mate.start' },
    strokeWidth: 2,
    color: {
      field: 'score',
      scale: { type: 'linear', domainMin: 0, domainMax: 1, range: ['#cce3fd', '#6aabf1', '#2370cd', '#0e3d7e'], invalid: '#1b64be' },
      legend: { title: 'Pairing probability' },
    },
  },
}

function pairFeatures(track: Extract<ResultTrack, { kind: 'basePairs' }>, trackId: string) {
  return track.pairs.map(([i, j, p]) => ({
    uniqueId: `${trackId}-${i}-${j}`,
    refName: track.refName,
    start: i,
    end: j + 1,
    type: 'base_pair',
    name: `${i + 1}–${j + 1}`,
    mate: { refName: track.refName, start: j, end: j + 1 },
    ...(p === undefined ? {} : { score: p }),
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
          encoding: { y: { scale: { domainMin: track.min, domainMax: track.max } } },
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
          encoding: { color: { value: "jexl:get(feature,'color') || 'goldenrod'" } },
        },
      ],
    }
  }
  // base pairs
  if (track.show === 'probabilities' && context.hasAdapter('BasePairProbabilityAdapter')) {
    // plugin-rna-dotplot gives the display a color scale of probabilities
    return {
      ...common,
      type: 'HicTrack',
      adapter: { type: 'BasePairProbabilityAdapter', refName: track.refName, pairs: track.pairs },
      // squeezed into the track's height, so long-range pairs are not cut off
      displays: [{ type: 'LinearHicDisplay', displayId: `${trackId}-LinearHicDisplay`, heightMode: 'fit' }],
    }
  }
  return {
    ...common,
    type: 'FeatureTrack',
    adapter: context.hasAdapter('BasePairAdapter')
      ? { type: 'BasePairAdapter', refName: track.refName, pairs: track.pairs }
      : { type: 'FromConfigAdapter', features: pairFeatures(track, trackId) },
    displays: [{ type: 'LinearMarkDisplay', displayId: `${trackId}-LinearMarkDisplay`, height: 150, tooltip: 'name', marks: [BASE_PAIR_MARK] }],
  }
}

export function trackConfigurations(result: AnalysisResult, context: TrackContext) {
  return result.tracks
    .filter((track) => (track.kind === 'features' ? track.features.length : track.kind === 'values' ? track.values.length : track.pairs.length))
    .map((track) => trackConfiguration(track, context))
}
