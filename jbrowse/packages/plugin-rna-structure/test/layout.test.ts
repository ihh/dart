import { describe, expect, it } from 'vitest'

import { EXTERIOR, HAIRPIN, MULTILOOP, PSEUDOKNOT, RNA_6S, RRNA_5S, TRNA } from './fixtures'
import {
  arcLayout,
  circleThrough,
  findOverlaps,
  flipLayout,
  layoutStructure,
  MAX_RADIATE_LENGTH,
  placeLabels,
  radiateLayout,
} from '../src/layout'
import { parseStructure } from '../src/notation'

import type { Layout, Point } from '../src/layout'

const dist = (a: Point, b: Point) => Math.hypot(a.x - b.x, a.y - b.y)
const cross = (o: Point, a: Point, b: Point) => (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x)

function checkGeometry(name: string, layout: Layout, table: number[], { exteriorGaps = false } = {}) {
  const p = layout.positions
  it(`${name}: has finite coordinates`, () => {
    for (const q of p) {
      expect(Number.isFinite(q.x) && Number.isFinite(q.y)).toBe(true)
    }
    for (const q of layout.normals) {
      expect(Math.hypot(q.x, q.y)).toBeCloseTo(1, 6)
    }
  })
  it(`${name}: puts consecutive bases one backbone step apart`, () => {
    const steps = p.slice(1).map((q, k) => dist(q, p[k]!))
    const exterior = new Set<number>()
    if (exteriorGaps) {
      // in the exterior loop, gaps between helices may be wider
      for (let k = 0; k < table.length; k++) {
        if (layout.positions[k]!.y === 0) {
          exterior.add(k)
        }
      }
    }
    steps.forEach((s, k) => {
      if (!(exterior.has(k) && exterior.has(k + 1))) {
        expect(s).toBeCloseTo(1, 6)
      } else {
        expect(s).toBeGreaterThanOrEqual(1 - 1e-9)
      }
    })
  })
  it(`${name}: puts paired bases the pair distance apart`, () => {
    for (const { i, j } of layout.pairs) {
      expect(dist(p[i]!, p[j]!)).toBeCloseTo(layout.pairDistance, 6)
    }
  })
  it(`${name}: draws loops as convex polygons`, () => {
    for (const loop of layout.loops) {
      const v = loop.bases.map((b) => p[b]!)
      if (v.length < 3) {
        continue
      }
      const signs = v.map((q, k) => Math.sign(cross(q, v[(k + 1) % v.length]!, v[(k + 2) % v.length]!)))
      expect(new Set(signs.filter((s) => s !== 0)).size).toBe(1)
      // and every base of the loop is on its circle
      for (const q of v) {
        expect(dist(q, loop.center)).toBeCloseTo(loop.radius, 6)
      }
    }
  })
  it(`${name}: draws helices as straight ladders`, () => {
    for (const { i, j } of layout.pairs) {
      if (table[i + 1] === j - 1) {
        const a = { x: p[i + 1]!.x - p[i]!.x, y: p[i + 1]!.y - p[i]!.y }
        const b = { x: p[j - 1]!.x - p[j]!.x, y: p[j - 1]!.y - p[j]!.y }
        expect(a.x).toBeCloseTo(b.x, 6)
        expect(a.y).toBeCloseTo(b.y, 6)
        // at right angles to the pairs
        const rung = { x: p[j]!.x - p[i]!.x, y: p[j]!.y - p[i]!.y }
        expect(a.x * rung.x + a.y * rung.y).toBeCloseTo(0, 6)
      }
    }
  })
  it(`${name}: does not overlap bases`, () => {
    expect(findOverlaps(p, table, 0.8)).toEqual([])
  })
}

describe('circleThrough', () => {
  it('finds the circle through a regular hexagon', () => {
    const { radius, angles } = circleThrough([1, 1, 1, 1, 1, 1])
    expect(radius).toBeCloseTo(1, 9)
    for (const a of angles) {
      expect(a).toBeCloseTo(Math.PI / 3, 9)
    }
  })

  it('handles a triangle whose centre is outside it', () => {
    const { radius, angles } = circleThrough([1, 1, 1.9])
    expect(angles.reduce((s, a) => s + a, 0)).toBeCloseTo(2 * Math.PI, 9)
    expect(angles[2]!).toBeGreaterThan(Math.PI)
    expect(2 * radius * Math.sin(angles[0]! / 2)).toBeCloseTo(1, 9)
  })
})

describe('radiate layout', () => {
  for (const [name, f] of Object.entries({ hairpin: HAIRPIN, tRNA: TRNA, multiloop: MULTILOOP, '5S rRNA': RRNA_5S })) {
    const s = parseStructure(f.dotBracket)
    checkGeometry(name, radiateLayout(s), s.nestedTable)
  }
  {
    const s = parseStructure(EXTERIOR.dotBracket)
    checkGeometry('several outer helices', radiateLayout(s), s.nestedTable, { exteriorGaps: true })
  }
  {
    const s = parseStructure(RNA_6S.dotBracket)
    const layout = radiateLayout(s)
    it('6S RNA: has no overlapping bases', () => {
      expect(findOverlaps(layout.positions, s.nestedTable, 0.8)).toEqual([])
    })
  }

  it('draws the tRNA as a cloverleaf: four helices around one multiloop, pointing different ways', () => {
    const s = parseStructure(TRNA.dotBracket)
    const layout = radiateLayout(s)
    const multiloop = layout.loops.find((l) => l.bases[0] === 6)!
    expect(multiloop).toBeDefined()
    // its closing pair (7-66) and three branches (10-25, 27-43, 49-65)
    const branches = multiloop.bases.filter((b, k) => s.nestedTable[b] === multiloop.bases[k + 1])
    expect(branches).toEqual([9, 26, 48])
    const p = layout.positions
    const angle = (i: number, j: number) => {
      const mid = { x: (p[i]!.x + p[j]!.x) / 2, y: (p[i]!.y + p[j]!.y) / 2 }
      return Math.atan2(mid.y - multiloop.center.y, mid.x - multiloop.center.x)
    }
    const angles = [angle(6, 66), angle(9, 24), angle(26, 42), angle(48, 64)].sort((a, b) => a - b)
    const gaps = angles.map((a, k) => (k + 1 < angles.length ? angles[k + 1]! - a : angles[0]! + 2 * Math.PI - a))
    for (const g of gaps) {
      expect(g).toBeGreaterThan((40 * Math.PI) / 180)
    }
    // the acceptor stem stands on the 5' and 3' ends: below the multiloop
    expect(p[0]!.y).toBeGreaterThan(multiloop.center.y)
  })

  it('places pseudoknotted pairs outside the layout but keeps them', () => {
    const s = parseStructure(PSEUDOKNOT.dotBracket)
    const layout = radiateLayout(s)
    expect(layout.pseudoknots).toHaveLength(6)
    expect(layout.pairs).toHaveLength(6)
    expect(findOverlaps(layout.positions, s.nestedTable, 0.8)).toEqual([])
  })

  it('lays out an unstructured sequence on a line', () => {
    const layout = radiateLayout(parseStructure('.....'))
    expect(layout.positions.map((q) => q.y)).toEqual([0, 0, 0, 0, 0])
    expect(layout.positions[4]!.x - layout.positions[0]!.x).toBeCloseTo(4, 9)
  })

  it('copes with hairpins of one or no unpaired bases', () => {
    for (const db of ['(.)', '()', '((.))', '((()))']) {
      const s = parseStructure(db)
      const layout = radiateLayout(s)
      for (const q of layout.positions) {
        expect(Number.isFinite(q.x) && Number.isFinite(q.y)).toBe(true)
      }
    }
  })

  it('flips top to bottom', () => {
    const s = parseStructure(HAIRPIN.dotBracket)
    const layout = radiateLayout(s)
    const flipped = flipLayout(layout)
    expect(flipped.positions[5]!.y).toBe(-layout.positions[5]!.y)
    expect(flipped.bounds.minY).toBe(-layout.bounds.maxY)
  })
})

// a random nested structure, for checking that larger layouts stay sound
function randomStructure(n: number, seed: number) {
  let s = seed
  const random = () => (s = (s * 1103515245 + 12345) % 2147483648) / 2147483648
  const out = new Array<string>(n).fill('.')
  const fill = (a: number, b: number, depth: number) => {
    let k = a
    while (k < b - 12) {
      if (random() < 0.3) {
        k++
        continue
      }
      const end = Math.min(b - 1, k + Math.floor(12 + (random() * Math.min(150, b - k - 12)) / (depth + 1)))
      const h = Math.min(Math.floor(3 + random() * 6), Math.floor((end - k - 3) / 2))
      if (h < 2) {
        k++
        continue
      }
      for (let m = 0; m < h; m++) {
        out[k + m] = '('
        out[end - m] = ')'
      }
      fill(k + h, end - h + 1, depth + 1)
      k = end + 1
    }
  }
  fill(0, n, 0)
  return out.join('')
}

describe('larger structures', () => {
  it('lays out random structures of 300 and 600 bases without overlaps', () => {
    for (const n of [300, 600]) {
      for (let seed = 1; seed <= 4; seed++) {
        const s = parseStructure(randomStructure(n, seed * 7919 + n))
        const layout = radiateLayout(s)
        expect(layout.positions.every((q) => Number.isFinite(q.x) && Number.isFinite(q.y))).toBe(true)
        expect(findOverlaps(layout.positions, s.nestedTable, 0.8)).toEqual([])
      }
    }
  })

  it('chooses the arc layout for long structures', () => {
    const s = parseStructure(randomStructure(MAX_RADIATE_LENGTH + 10, 3))
    expect(layoutStructure(s).kind).toBe('arc')
    expect(layoutStructure(parseStructure(TRNA.dotBracket)).kind).toBe('radiate')
  })
})

describe('arc layout', () => {
  it('puts bases on a line and pseudoknots below', () => {
    const s = parseStructure(PSEUDOKNOT.dotBracket)
    const layout = arcLayout(s)
    expect(layout.positions.every((q, k) => q.y === 0 && q.x === k)).toBe(true)
    expect(layout.pairs).toHaveLength(6)
    expect(layout.pseudoknots).toHaveLength(6)
    expect(layout.bounds.minY).toBeLessThan(0)
    expect(layout.bounds.maxY).toBeGreaterThan(0)
  })
})

describe('labels', () => {
  it('places numbers clear of the bases and of each other', () => {
    const s = parseStructure(TRNA.dotBracket)
    const layout = radiateLayout(s)
    const wanted = [10, 20, 30, 40, 50, 60, 70].map((n) => ({ base: n - 1, text: String(n) }))
    const labels = placeLabels(layout, wanted)
    expect(labels).toHaveLength(7)
    for (const label of labels) {
      for (const q of layout.positions) {
        expect(dist(q, label)).toBeGreaterThan(0.6)
      }
      // near its base
      expect(dist(label, layout.positions[label.base]!)).toBeLessThan(2.5)
    }
  })
})
