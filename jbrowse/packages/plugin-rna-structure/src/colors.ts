// A one-hue sequential scale (light to dark blue) for pair probabilities.
const RAMP = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']

function hexToRgb(hex: string): [number, number, number] {
  const v = Number.parseInt(hex.slice(1), 16)
  return [(v >> 16) & 255, (v >> 8) & 255, v & 255]
}

/** The ramp's color for a probability in [0, 1]. */
export function probabilityColor(p: number): string {
  const t = Math.min(1, Math.max(0, Number.isFinite(p) ? p : 0)) * (RAMP.length - 1)
  const k = Math.min(RAMP.length - 2, Math.floor(t))
  const a = hexToRgb(RAMP[k]!)
  const b = hexToRgb(RAMP[k + 1]!)
  const f = t - k
  const mix = a.map((x, m) => Math.round(x + (b[m]! - x) * f))
  return `#${mix.map((x) => x.toString(16).padStart(2, '0')).join('')}`
}

/** Text on a probability color: dark on the light half of the ramp, white on the dark half. */
export function probabilityTextColor(p: number): string {
  return p >= 0.55 ? '#ffffff' : '#1a1a1a'
}

export const RAMP_STOPS = RAMP

export const COLORS = {
  text: '#1a1a1a',
  muted: '#6b6b6b',
  backbone: '#9a9a9a',
  pair: '#4a4a4a',
  baseFill: '#ffffff',
  baseStroke: '#b8b8b8',
  pseudoknot: '#c2410c',
  dot: '#5a5a5a',
}
