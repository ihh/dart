// Arc colors: a one-hue sequential ramp, light (improbable, fading into the
// background) to dark (certain), so that alternative low-probability pairs
// recede behind the likely structure.
const RAMP = [
  '#cce3fd', '#b6d5f8', '#9dc8f7', '#84b9f3', '#6aabf1', '#519ced', '#338ced',
  '#257de0', '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e',
].map((hex) => [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16)) as [number, number, number])

// for pairs without a probability (a given structure, rather than a prediction)
export const DEFAULT_ARC_COLOR = '#1b64be'

export function probabilityColor(p: number) {
  const x = Math.min(1, Math.max(0, p)) * (RAMP.length - 1)
  const k = Math.min(RAMP.length - 2, Math.floor(x))
  const t = x - k
  const [a, b] = [RAMP[k]!, RAMP[k + 1]!]
  const rgb = a.map((v, n) => Math.round(v + (b[n]! - v) * t))
  return `rgb(${rgb.join(',')})`
}

interface FeatureLike {
  get(name: string): unknown
}

// The jexl function basePairColor(feature[, color]): the arc's color from the
// pair's probability (its score), or the given (or default) color if it has
// none.
export function basePairColor(feature: FeatureLike | undefined, color?: string) {
  const p = feature?.get('score')
  return typeof p === 'number' && Number.isFinite(p) ? probabilityColor(p) : color || DEFAULT_ARC_COLOR
}
