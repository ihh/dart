import { describe, expect, it } from 'vitest'

import { arcDepth, arcEnds, arcPath } from '../src/LinearBasePairArcDisplay/geometry'

// the points of a path drawn by arcPath, in order
function points(d: string) {
  return d
    .split(/[ML]/)
    .map((s) => s.trim())
    .filter(Boolean)
    .map((s) => s.split(/\s+/).map(Number) as [number, number])
}

// the depth of a polyline at x (it runs left to right or right to left)
function depthOfPolyline(line: [number, number][], x: number) {
  const sorted = [...line].sort((p, q) => p[0] - q[0])
  for (let k = 1; k < sorted.length; k++) {
    const [x0, y0] = sorted[k - 1]!
    const [x1, y1] = sorted[k]!
    if (x >= x0 && x <= x1) return x1 === x0 ? Math.max(y0, y1) : y0 + ((y1 - y0) * (x - x0)) / (x1 - x0)
  }
  return 0
}

describe('arc ends', () => {
  it('are the centres of the two bases', () => {
    expect(arcEnds({ refName: 'chr1', start: 10, end: 31 })).toEqual({
      left: { refName: 'chr1', coord: 10.5 },
      right: { refName: 'chr1', coord: 30.5 },
    })
    expect(arcEnds({ refName: 'chr1', start: 10, end: 11, mate: { start: 30 } }).right).toEqual({ refName: 'chr1', coord: 30.5 })
  })
})

describe('arc paths', () => {
  it('start and end at the given positions, at the top of the track', () => {
    for (const [x1, x2] of [[12.5, 412.5], [412.5, 12.5], [-1081, -181]] as const) {
      const line = points(arcPath(x1, x2, 147))
      expect(line[0]).toEqual([x1, 0])
      expect(line.at(-1)).toEqual([x2, 0])
    }
  })

  it('are deepest in the middle', () => {
    for (const width of [4, 40, 400, 40000]) {
      const line = points(arcPath(0, width, 147))
      const deepest = Math.max(...line.map(([, y]) => y))
      expect(deepest).toBeCloseTo(arcDepth(width / 2, 0, width, 147), 1)
    }
  })

  it('are close to semicircles while short, and deepen ever more slowly beyond', () => {
    const middle = (width: number) => arcDepth(width / 2, 0, width, 147)
    expect(middle(4)).toBeGreaterThan(1.9)
    expect(middle(40)).toBeGreaterThan(15)
    // wider arcs are deeper, but doubling the width adds less and less
    const widths = [100, 200, 400, 800, 1600, 3200, 6400]
    const depths = widths.map(middle)
    for (let k = 1; k < widths.length; k++) {
      expect(depths[k]!).toBeGreaterThan(depths[k - 1]!)
      expect(depths[k]!).toBeLessThan(2 * depths[k - 1]!)
    }
    // the track holds an arc eight times as wide as it is deep
    expect(middle(8 * 147 - 10)).toBeLessThan(147)
    expect(middle(8 * 147 + 10)).toBeGreaterThan(147)
  })

  it('follow the curve', () => {
    for (const width of [10, 300, 3000, 30000]) {
      const line = points(arcPath(0, width, 147))
      for (let k = 1; k < 200; k++) {
        const x = (width * k) / 200
        // the polyline is close to the curve (the steep ends are checked
        // by distance, not depth, so allow more there)
        const ends = Math.min(x, width - x) < 2
        expect(Math.abs(depthOfPolyline(line, x) - arcDepth(x, 0, width, 147))).toBeLessThan(ends ? 20 : 1)
      }
    }
  })

  it('are not much longer than they need to be', () => {
    expect(points(arcPath(0, 40, 147)).length).toBeLessThan(40)
    expect(points(arcPath(0, 40000, 147)).length).toBeLessThan(200)
  })
})

describe('nested arcs', () => {
  // pairs (i, j) and (i + 1, j - 1) of a stem, wider than the track is deep:
  // a depth capped at the track's height made the inner arc cross the outer
  const stems = [
    [0, 3000, 50, 2950],
    [0, 3000, 1, 2999],
    [100, 1300, 400, 1200],
    [0, 40000, 39000, 39990],
    [0, 20, 5, 15],
  ]

  it('never cross', () => {
    for (const [a, b, c, d] of stems) {
      for (let k = 0; k <= 1000; k++) {
        const x = c! + ((d! - c!) * k) / 1000
        expect(arcDepth(x, a!, b!, 147)).toBeGreaterThanOrEqual(arcDepth(x, c!, d!, 147))
      }
    }
  })

  it('never cross as drawn either', () => {
    for (const [a, b, c, d] of stems) {
      const outer = points(arcPath(a!, b!, 147))
      const inner = points(arcPath(d!, c!, 147))
      for (let k = 0; k <= 1000; k++) {
        const x = c! + ((d! - c!) * k) / 1000
        expect(depthOfPolyline(outer, x)).toBeGreaterThan(depthOfPolyline(inner, x) - 0.5)
      }
    }
  })

  it('stay apart', () => {
    // a 30-pair stem: neighbouring pairs, as far apart as their bases are
    // while short, are still more than a stroke width apart where they
    // reach the bottom of the track at base level (50 pixels a base), and
    // in order zoomed out (2 pixels a base)
    for (const [perBase, least] of [[50, 3], [2, 0.5]] as const) {
      const width = 2 * perBase * 30
      const depth = (k: number) => arcDepth(width / 2, perBase * k, width - perBase * k, 147)
      const gaps = []
      for (let k = 0; k < 28; k++) if (depth(k) <= 147) gaps.push(depth(k) - depth(k + 1))
      expect(gaps.length).toBeGreaterThan(5)
      expect(Math.min(...gaps)).toBeGreaterThan(least)
    }
  })

  it('but crossing pairs (pseudoknots) cross', () => {
    const deeper = [100, 200, 300, 400, 500].map((x) => arcDepth(x, 0, 400, 147) - arcDepth(x, 200, 600, 147))
    expect(deeper.some((d) => d > 0) && deeper.some((d) => d < 0)).toBe(true)
  })
})
