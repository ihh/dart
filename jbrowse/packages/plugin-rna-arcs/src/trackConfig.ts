// How a base-pair track is drawn: JBrowse's own mark display, with one link
// per pair. Nothing here depends on JBrowse, so other code can build tracks
// with it.

// The shade of a pair by its probability (the feature's score), light for an
// improbable pair, so that alternatives recede behind the likely structure.
export const PROBABILITY_RANGE = ['#cce3fd', '#6aabf1', '#2370cd', '#0e3d7e']

// The color of a pair without a probability (a given structure, rather than a
// prediction).
export const DEFAULT_ARC_COLOR = '#1b64be'

// - "nested" links never cross a link they hold, so arcs cross only where the
//   pairs do (pseudoknots);
// - bandPosition 0.5 stands each foot on the centre of its base;
// - the far foot is the pair's second base, its mate.
export const BASE_PAIR_MARK = {
  mark: { type: 'link', interpolate: 'nested', bandPosition: 0.5 },
  encoding: {
    x2: { refName: 'mate.refName', pos: 'mate.start' },
    strokeWidth: 2,
    color: {
      field: 'score',
      scale: { type: 'linear', domainMin: 0, domainMax: 1, range: PROBABILITY_RANGE, invalid: DEFAULT_ARC_COLOR },
      legend: { title: 'Pairing probability' },
    },
  },
}

export const DISPLAY_TYPE = 'LinearMarkDisplay'

// `tooltip` by its member rather than by its `field` shorthand, so that what a
// track's own tooltip merges with is plain to read. `height` is the height the
// arcs are drawn and documented at; LinearMarkDisplay's own default is the same
// 150 today, and this does not follow it.
export const basePairDisplay = () => ({ type: DISPLAY_TYPE, height: 150, tooltip: { field: 'name' }, marks: [BASE_PAIR_MARK] })

interface TrackSnapshot {
  type?: string
  adapter?: { type?: string }
  displays?: { type?: string }[]
  displayDefaults?: unknown
}

// The arcs' settings that are namespaces rather than slots. JBrowse writes a
// namespace member by member and a slot whole, so a track that names one
// member of `tooltip` (`writes: 'members'`) leaves the arcs' other members
// standing, where naming `height` replaces it outright.
const NAMESPACE_SETTINGS = new Set(['tooltip'])

function isRecord(value: unknown): value is Record<string, unknown> {
  return typeof value === 'object' && value !== null && !Array.isArray(value)
}

// Which members of a namespace a displayDefaults value names; a bare string is
// the namespace's shorthand, which for `tooltip` is its `field`.
function membersGiven(given: unknown) {
  return new Set(typeof given === 'string' ? ['field'] : isRecord(given) ? Object.keys(given) : [])
}

// What `settings` holds that `displayDefaults` does not already speak for.
// JBrowse folds displayDefaults into the displays array after this hook has
// run, and an entry's own value wins there, so a setting the track gives in
// displayDefaults has to be left unwritten here rather than written and then
// overridden. For a namespace that is per member: the arcs keep the members
// the track does not name, so `tooltip: { show: false }` still leaves the
// hover box naming the pair, while `tooltip: 'id'` names the field itself and
// takes it.
function notGivenIn<T extends object>(settings: T, displayDefaults: unknown): T {
  if (!isRecord(displayDefaults)) return settings
  const given = displayDefaults
  // A `type` routes every setting beside it to that display alone, so
  // `displayDefaults: { type: 'LinearBasicDisplay', height: 300 }` says nothing
  // about the arcs and leaves all of their settings to be written here.
  if (typeof given.type === 'string' && given.type !== DISPLAY_TYPE) return settings
  return Object.fromEntries(
    Object.entries(settings).flatMap(([slot, value]) => {
      if (given[slot] === undefined) return [[slot, value]]
      if (!NAMESPACE_SETTINGS.has(slot) || !isRecord(value)) return []
      const named = membersGiven(given[slot])
      const kept = Object.entries(value).filter(([member]) => !named.has(member))
      return kept.length ? [[slot, Object.fromEntries(kept)]] : []
    }),
  ) as T
}

// An explicit entry's settings win, member by member where JBrowse merges a
// namespace member by member: a track naming `tooltip: { show: false }` keeps
// the arcs' `field`, as the same setting in displayDefaults does.
function mergedWith(arcs: Record<string, unknown>, display: Record<string, unknown>) {
  const merged = { ...arcs, ...display }
  for (const slot of NAMESPACE_SETTINGS) {
    if (isRecord(arcs[slot]) && isRecord(display[slot])) merged[slot] = { ...arcs[slot], ...display[slot] }
  }
  return merged
}

// Applied to every track configuration (JBrowse's Core-preProcessTrackConfig
// extension point): a track whose adapter is a BasePairAdapter opens as arcs.
// What the track says itself wins — an explicit mark display entry keeps every
// setting it names, and the rest of the arcs' settings fill in around it.
// A track opens on its first display, so a track that names another display of
// its own keeps that one first and the arcs follow it: naming
// `LinearBasicDisplay` is asking for boxes. A track that names no display gets
// the arcs, which are then its only entry and so its first.
export function withBasePairDisplay<T extends object>(snapshot: T): T {
  const track = snapshot as TrackSnapshot
  if (track.type !== 'FeatureTrack' || track.adapter?.type !== 'BasePairAdapter') return snapshot
  const displays = track.displays ?? []
  const { type, ...settings } = basePairDisplay()
  const arcs = { type, ...notGivenIn(settings, track.displayDefaults) }
  return {
    ...snapshot,
    displays: displays.some((display) => display.type === DISPLAY_TYPE)
      ? displays.map((display) => (display.type === DISPLAY_TYPE ? mergedWith(arcs, display) : display))
      : [...displays, arcs],
  }
}
