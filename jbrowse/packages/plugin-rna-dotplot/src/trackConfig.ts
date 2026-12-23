// Track configuration for base-pair probabilities: JBrowse's own Hi-C track
// and display (HicTrack, LinearHicDisplay), with a color scale that shows the
// probability itself. Nothing here depends on JBrowse, so an xrate analysis (or
// any other code) can build its tracks with it.

export type PairInput = [number, number] | [number, number, number]

// The Hi-C display's own scale follows the counts it has loaded (right for
// read counts, but it would show a lone 0.05 pair as strongly as a 0.99 one).
// This one is fixed from 0 to 1.
export const PROBABILITY_COLOR = {
  scale: { type: 'linear', domainMin: 0, domainMax: 1 },
  legend: { title: 'Pairing probability' },
}

interface DisplaySnapshot {
  type?: string
  encoding?: { color?: object }
  legend?: object
}

interface TrackSnapshot {
  type?: string
  adapter?: { type?: string }
  displays?: DisplaySnapshot[]
  displayDefaults?: unknown
}

function isRecord(value: unknown): value is Record<string, unknown> {
  return typeof value === 'object' && value !== null && !Array.isArray(value)
}

// The display of a base-pair probability track: the color and its key, which
// anything the track says itself wins over, whether it says it in the track's
// "displays" or in its "displayDefaults". JBrowse folds displayDefaults into
// the displays array after this hook has run, and an entry's own value wins
// there, so a setting the track gives in displayDefaults has to be left
// unwritten here rather than written and then overridden. `encoding.color` is
// a channel, which JBrowse writes whole, so a track naming a color of its own
// replaces this one rather than merging with it; `legend` is a namespace,
// written member by member.
export function probabilityDisplay<T extends DisplaySnapshot>(display?: T, displayDefaults?: unknown) {
  const defaults = isRecord(displayDefaults) ? displayDefaults : {}
  const legend = isRecord(defaults.legend) ? defaults.legend : {}
  const encoding = isRecord(defaults.encoding) ? defaults.encoding : {}
  return {
    ...display,
    type: 'LinearHicDisplay',
    ...(legend.show === undefined && display?.legend === undefined ? { legend: { show: true } } : {}),
    ...(encoding.color === undefined && display?.encoding?.color === undefined
      ? { encoding: { ...display?.encoding, color: PROBABILITY_COLOR } }
      : {}),
  }
}

// Applied by the plugin to every track configuration (JBrowse's
// Core-preProcessTrackConfig extension point): a HicTrack whose adapter is a
// BasePairProbabilityAdapter gets the probability color, unless its config
// sets another. Hi-C tracks of .hic files are left alone.
export function withProbabilityDisplay<T extends object>(snapshot: T): T {
  const track = snapshot as TrackSnapshot
  if (track.type !== 'HicTrack' || track.adapter?.type !== 'BasePairProbabilityAdapter') return snapshot
  const displays = track.displays ?? []
  const { displayDefaults } = track
  return {
    ...snapshot,
    displays: displays.some((d) => d.type === 'LinearHicDisplay')
      ? displays.map((d) => (d.type === 'LinearHicDisplay' ? probabilityDisplay(d, displayDefaults) : d))
      : [...displays, probabilityDisplay(undefined, displayDefaults)],
  }
}
