// Track configuration for base-pair probabilities: JBrowse's own Hi-C track
// and display (HicTrack, LinearHicDisplay, HicRenderer), with a color that
// shows the probability itself. Nothing here depends on JBrowse, so an xrate
// analysis (or any other code) can build its tracks with it.

export type PairInput = [number, number] | [number, number, number]

// HicRenderer's default color, interpolate(count, scale), is scaled to 1/20
// of the highest count in view (right for read counts, but it would show a
// lone 0.05 pair as strongly as a 0.99 one). This one is absolute: the
// renderer's baseColor (default red) with opacity p, or, with the track
// menu's "Use log scale", with opacity rising from 0 at p = 0.001 to 1 at
// p = 1. count is the bin's probability (see contactRecords in basePairs.ts).
export const PROBABILITY_COLOR = 'jexl:colorString(alpha(baseColor, useLogScale ? max(0, 1 + log10(count) / 3) : count))'

interface DisplaySnapshot {
  type: string
  renderer?: { color?: string; [key: string]: unknown }
  [key: string]: unknown
}

interface TrackSnapshot {
  type?: string
  trackId?: string
  adapter?: { type?: string }
  displays?: DisplaySnapshot[]
  [key: string]: unknown
}

// The display of a base-pair probability track. Any of its settings can be
// given in the track's "displays" instead; this only fills in the color.
export function probabilityDisplay(display: Partial<DisplaySnapshot> = {}): DisplaySnapshot {
  const renderer = display.renderer ?? {}
  return {
    ...display,
    type: 'LinearHicDisplay',
    renderer: { ...renderer, type: 'HicRenderer', color: renderer.color ?? PROBABILITY_COLOR },
  }
}

// Applied by the plugin to every track configuration (JBrowse's
// Core-preProcessTrackConfig extension point): a HicTrack whose adapter is a
// BasePairProbabilityAdapter gets the probability color, unless its config
// sets another. Hi-C tracks of .hic files are left alone.
export function withProbabilityDisplay<T>(snapshot: T): T {
  const track = snapshot as TrackSnapshot | undefined
  if (track?.type !== 'HicTrack' || track.adapter?.type !== 'BasePairProbabilityAdapter') return snapshot
  const displays = track.displays ?? []
  const hic = displays.findIndex((d) => d?.type === 'LinearHicDisplay')
  return {
    ...track,
    displays:
      hic === -1
        ? [...displays, probabilityDisplay()]
        : displays.map((d, n) => (n === hic ? probabilityDisplay(d) : d)),
  } as T
}

export interface BasePairProbabilityTrackOptions {
  trackId: string
  name: string
  assemblyName: string
  // the reference sequence the pairs are on
  refName: string
  // [i, j] or [i, j, p]: i < j 0-based genome positions, p (default 1) the
  // probability of the pair
  pairs: PairInput[]
  // pairs less probable than this are left out
  minProbability?: number
  category?: string[]
  description?: string
}

// A complete track configuration, for session.addTrackConf or config.json.
export function basePairProbabilityTrack(options: BasePairProbabilityTrackOptions) {
  const { trackId, name, assemblyName, refName, pairs, minProbability, category, description } = options
  return {
    type: 'HicTrack',
    trackId,
    name,
    assemblyNames: [assemblyName],
    ...(category ? { category } : {}),
    ...(description ? { description } : {}),
    adapter: {
      type: 'BasePairProbabilityAdapter',
      refName,
      pairs,
      ...(minProbability ? { minProbability } : {}),
    },
    displays: [probabilityDisplay()],
  }
}
