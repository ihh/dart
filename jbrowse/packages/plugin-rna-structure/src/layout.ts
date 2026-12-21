// Coordinates for drawing a secondary structure, as pure functions.
//
// The radiate layout draws every loop on a circle: its unpaired bases and
// the two bases of each pair that closes it or branches from it lie on the
// circumference, consecutive bases one backbone unit apart and paired bases
// one pair distance apart. Helices are straight ladders that leave a loop at
// right angles to their first pair. The exterior loop is a straight line
// along which the outermost helices stand, spaced so that they do not
// overlap. Where branches of a multiloop still collide, that loop's circle
// is enlarged (its backbone steps lengthened) until they do not.
// Pseudoknotted pairs take no part in the layout; they are drawn as extra
// lines between bases placed by the rest.
//
// The arc layout puts the bases on a line, with nested pairs as arcs above
// it and pseudoknotted pairs as arcs below.
//
// Coordinates are in units of the backbone step, with y pointing down, as
// in SVG.

import type { Pair } from './notation'

export interface Point {
  x: number
  y: number
}

export interface Bounds {
  minX: number
  minY: number
  maxX: number
  maxY: number
}

export interface LayoutLoop {
  /** the loop's bases, in order around the circle */
  bases: number[]
  center: Point
  radius: number
}

export interface Layout {
  kind: 'radiate' | 'arc'
  /** position of each base */
  positions: Point[]
  /** for each base, a unit vector pointing away from the drawing (where its number goes) */
  normals: Point[]
  /** pairs of the nested part */
  pairs: Pair[]
  /** pseudoknotted pairs */
  pseudoknots: Pair[]
  /** the loops (radiate layout only) */
  loops: LayoutLoop[]
  bounds: Bounds
  backbone: number
  pairDistance: number
}

export interface LayoutInput {
  length: number
  /** partner of each base in the nested part, or -1 */
  nestedTable: number[]
  pseudoknots?: Pair[]
}

export interface LayoutOptions {
  /** distance between paired bases, in backbone units (default 1.5) */
  pairDistance?: number
  /** bases closer than this (in backbone units) count as overlapping (default 0.8) */
  minDistance?: number
  /** how many rounds of enlarging loops to resolve overlaps (default 40) */
  maxRounds?: number
}

const BACKBONE = 1
const EXTERIOR = -1

const add = (a: Point, b: Point): Point => ({ x: a.x + b.x, y: a.y + b.y })
const sub = (a: Point, b: Point): Point => ({ x: a.x - b.x, y: a.y - b.y })
const scale = (a: Point, s: number): Point => ({ x: a.x * s, y: a.y * s })
const norm = (a: Point) => Math.hypot(a.x, a.y)
const unit = (a: Point): Point => {
  const l = norm(a)
  return l > 0 ? scale(a, 1 / l) : { x: 0, y: 1 }
}
// rotated a quarter turn anticlockwise (with y up)
const left = (a: Point): Point => ({ x: -a.y, y: a.x })

/** Pairs (i < j) of a pair table. */
export function pairsOf(table: number[]): Pair[] {
  const pairs: Pair[] = []
  table.forEach((j, i) => {
    if (j > i) {
      pairs.push({ i, j })
    }
  })
  return pairs
}

/**
 * The radius of the circle through a closed polygon with these side
 * lengths, and the angle each side subtends at the centre. If one side is
 * so long that the centre lies outside the polygon, that side's angle is
 * more than half a turn.
 */
export function circleThrough(sides: number[]): { radius: number; angles: number[] } {
  const longest = Math.max(...sides)
  const at = sides.indexOf(longest)
  const total = sides.reduce((s, l) => s + l, 0)
  const angle = (l: number, r: number) => 2 * Math.asin(Math.min(1, l / (2 * r)))
  // the sum of the angles, if the centre is inside the polygon, minus a turn
  const inside = (r: number) => sides.reduce((s, l) => s + angle(l, r), 0) - 2 * Math.PI
  // the same if the centre is beyond the longest side
  const outside = (r: number) =>
    sides.reduce((s, l, k) => (k === at ? s : s + angle(l, r)), 0) - angle(longest, r)
  const centreInside = inside(longest / 2) >= 0
  const f = centreInside ? inside : outside
  if (!centreInside && total - longest <= longest) {
    // no such polygon (a pair with nothing between its bases): degenerate
    return {
      radius: longest / 2,
      angles: sides.map((l, k) => (k === at ? Math.PI : (Math.PI * l) / (total - longest || 1))),
    }
  }
  // f is positive at longest / 2 (or negative for "outside") and changes sign once
  let lo = longest / 2
  let hi = Math.max(total, longest)
  const sign = Math.sign(f(lo)) || 1
  for (let k = 0; k < 100; k++) {
    const mid = (lo + hi) / 2
    if (Math.sign(f(mid)) === sign) {
      lo = mid
    } else {
      hi = mid
    }
  }
  const radius = (lo + hi) / 2
  const angles = sides.map((l, k) =>
    !centreInside && k === at ? 2 * Math.PI - angle(l, radius) : angle(l, radius),
  )
  return { radius, angles }
}

/** Collisions: pairs of bases closer than minDistance that are neither adjacent nor paired. */
export function findOverlaps(positions: Point[], table: number[], minDistance: number): [number, number][] {
  const cells = new Map<string, number[]>()
  const key = (cx: number, cy: number) => `${cx},${cy}`
  const found: [number, number][] = []
  positions.forEach((p, a) => {
    const cx = Math.floor(p.x / minDistance)
    const cy = Math.floor(p.y / minDistance)
    for (let dx = -1; dx <= 1; dx++) {
      for (let dy = -1; dy <= 1; dy++) {
        for (const b of cells.get(key(cx + dx, cy + dy)) ?? []) {
          if (a - b > 1 && table[a] !== b && norm(sub(p, positions[b]!)) < minDistance) {
            found.push([b, a])
          }
        }
      }
    }
    const k = key(cx, cy)
    const cell = cells.get(k)
    if (cell) {
      cell.push(a)
    } else {
      cells.set(k, [a])
    }
  })
  return found
}

function boundsOf(points: Point[]): Bounds {
  const b = { minX: Infinity, minY: Infinity, maxX: -Infinity, maxY: -Infinity }
  for (const p of points) {
    b.minX = Math.min(b.minX, p.x)
    b.maxX = Math.max(b.maxX, p.x)
    b.minY = Math.min(b.minY, p.y)
    b.maxY = Math.max(b.maxY, p.y)
  }
  return points.length ? b : { minX: 0, minY: 0, maxX: 0, maxY: 0 }
}

// One pass of the radiate layout, with the given enlargements of loops and
// gaps around the outermost helices. Works with y pointing up.
class RadiatePass {
  readonly positions: Point[]
  readonly normals: Point[]
  readonly loops: LayoutLoop[] = []
  /** the loop tree: each base's node (the key of a loop), and each loop's parent */
  readonly nodeOf: number[]
  readonly parent = new Map<number, number>()
  /** the outermost helices, by their first base */
  readonly branches: Pair[] = []

  constructor(
    private readonly table: number[],
    private readonly pairDistance: number,
    private readonly loopScale: Map<number, number>,
    private readonly gapBefore: Map<number, number>,
    private readonly gapAfter: Map<number, number>,
  ) {
    const n = table.length
    this.positions = Array.from({ length: n }, () => ({ x: 0, y: 0 }))
    this.normals = Array.from({ length: n }, () => ({ x: 0, y: -1 }))
    this.nodeOf = new Array<number>(n).fill(EXTERIOR)
    this.exterior()
  }

  private exterior() {
    const { table, positions } = this
    const n = table.length
    const P = this.pairDistance
    // room between neighbouring helices' drawings, for their numbers
    const separation = 2.5 * BACKBONE
    // lay out each outermost helix on its own, standing on the x axis
    const extents: { minX: number; maxX: number; firstLoop: number; endLoop: number }[] = []
    for (let k = 0; k < n; k++) {
      const l = table[k]!
      if (l > k) {
        positions[k] = { x: 0, y: 0 }
        positions[l] = { x: P, y: 0 }
        const firstLoop = this.loops.length
        this.helix(k, l, { x: 0, y: 1 }, EXTERIOR)
        const b = boundsOf(positions.slice(k, l + 1))
        extents.push({ minX: b.minX, maxX: b.maxX, firstLoop, endLoop: this.loops.length })
        this.branches.push({ i: k, j: l })
        k = l
      }
    }
    // move a helix, and everything beyond it, along the x axis
    const shift = (k: number, l: number, b: number, dx: number) => {
      for (let m = k; m <= l; m++) {
        positions[m] = { x: positions[m]!.x + dx, y: positions[m]!.y }
      }
      for (let m = extents[b]!.firstLoop; m < extents[b]!.endLoop; m++) {
        const loop = this.loops[m]!
        loop.center = { x: loop.center.x + dx, y: loop.center.y }
      }
    }
    // then place them from left to right, with the unpaired bases between
    let previous: { l: number; x: number; maxX: number } | undefined
    this.branches.forEach(({ i: k, j: l }, b) => {
      const start = previous ? previous.l + 1 : 0
      const unpaired = k - start
      const gap = (this.gapBefore.get(k) ?? 0) + (previous ? (this.gapAfter.get(previous.l) ?? 0) : 0)
      let x = 0
      if (previous) {
        x = Math.max(
          previous.x + (unpaired + 1) * BACKBONE + gap,
          previous.maxX + separation - extents[b]!.minX,
        )
        for (let m = 1; m <= unpaired; m++) {
          positions[start + m - 1] = { x: previous.x + ((x - previous.x) * m) / (unpaired + 1), y: 0 }
        }
      } else {
        for (let m = 1; m <= unpaired; m++) {
          positions[k - m] = { x: x - gap - m * BACKBONE, y: 0 }
        }
      }
      shift(k, l, b, x)
      previous = { l, x: x + P, maxX: x + extents[b]!.maxX }
    })
    const tailStart = previous ? previous.l + 1 : 0
    const tailGap = previous ? (this.gapAfter.get(previous.l) ?? 0) : 0
    for (let m = tailStart; m < n; m++) {
      positions[m] = { x: (previous?.x ?? -BACKBONE) + tailGap + (m - tailStart + 1) * BACKBONE, y: 0 }
    }
  }

  // A helix whose outermost pair (k, l) is placed; d points along it, away
  // from the loop it leaves (parentKey).
  private helix(k: number, l: number, d: Point, parentKey: number) {
    const { table, positions, normals } = this
    const stack = [k]
    while (k + 1 < l - 1 && table[k + 1] === l - 1) {
      positions[k + 1] = add(positions[k]!, d)
      positions[l - 1] = add(positions[l]!, d)
      k++
      l--
      stack.push(k)
    }
    for (const m of stack) {
      const partner = table[m]!
      normals[m] = unit(sub(positions[m]!, positions[partner]!))
      normals[partner] = scale(normals[m]!, -1)
      this.nodeOf[m] = k
      this.nodeOf[partner] = k
    }
    this.parent.set(k, parentKey)
    this.loop(k, l, d)
  }

  // The loop closed by the pair (i, j), whose bases are placed; d points
  // into the loop.
  private loop(i: number, j: number, d: Point) {
    const { table, positions, normals } = this
    const step = BACKBONE * (this.loopScale.get(i) ?? 1)
    const bases = [i]
    const sides: number[] = []
    for (let k = i + 1; k <= j; k++) {
      bases.push(k)
      sides.push(step)
      const l = table[k]!
      if (k < j && l > k) {
        bases.push(l)
        sides.push(this.pairDistance)
        k = l
      }
    }
    sides.push(this.pairDistance) // the closing pair
    const { radius, angles } = circleThrough(sides)
    // the arc from i round to j, clockwise (with y up)
    const swept = angles.slice(0, -1).reduce((s, a) => s + a, 0)
    const middle = scale(add(positions[i]!, positions[j]!), 0.5)
    const center = add(middle, scale(d, -radius * Math.cos(swept / 2)))
    const r0 = sub(positions[i]!, center)
    let angle = Math.atan2(r0.y, r0.x)
    for (let m = 1; m < bases.length - 1; m++) {
      angle -= angles[m - 1]!
      const b = bases[m]!
      positions[b] = add(center, { x: radius * Math.cos(angle), y: radius * Math.sin(angle) })
    }
    for (let m = 1; m < bases.length - 1; m++) {
      const b = bases[m]!
      if (table[b] === -1) {
        normals[b] = unit(sub(positions[b]!, center))
        this.nodeOf[b] = i
      }
    }
    this.loops.push({ bases, center, radius })
    // the helices that branch from this loop
    for (let m = 1; m < bases.length - 2; m++) {
      const k = bases[m]!
      const l = bases[m + 1]!
      if (table[k] === l) {
        this.helix(k, l, left(unit(sub(positions[l]!, positions[k]!))), i)
      }
    }
  }

  /** The loop where the branches holding bases a and b part. */
  meeting(a: number, b: number) {
    const ancestors = (node: number) => {
      const chain = [node]
      while (node !== EXTERIOR) {
        node = this.parent.get(node) ?? EXTERIOR
        chain.push(node)
      }
      return chain
    }
    const fromA = new Set(ancestors(this.nodeOf[a]!))
    return ancestors(this.nodeOf[b]!).find((node) => fromA.has(node)) ?? EXTERIOR
  }
}

/** The radiate layout. */
export function radiateLayout(input: LayoutInput, options: LayoutOptions = {}): Layout {
  const { nestedTable: table } = input
  const pairDistance = options.pairDistance ?? 1.5
  const minDistance = options.minDistance ?? 0.8
  const maxRounds = options.maxRounds ?? 40
  const loopScale = new Map<number, number>()
  const gapBefore = new Map<number, number>()
  const gapAfter = new Map<number, number>()

  let pass = new RadiatePass(table, pairDistance, loopScale, gapBefore, gapAfter)
  for (let round = 0; round < maxRounds; round++) {
    const overlaps = findOverlaps(pass.positions, table, minDistance)
    if (!overlaps.length) {
      break
    }
    const enlarge = new Set<number>()
    for (const [a, b] of overlaps) {
      const node = pass.meeting(a, b)
      if (node !== EXTERIOR) {
        enlarge.add(node)
        continue
      }
      // an unpaired base of the exterior loop under an outermost helix:
      // move that helix away from it
      const [free, other] = pass.nodeOf[a] === EXTERIOR && table[a] === -1 ? [a, b] : [b, a]
      const branch = pass.branches.find(({ i, j }) => i <= other && other <= j)
      if (branch && table[free] === -1) {
        const gaps = free < branch.i ? gapBefore : gapAfter
        const end = free < branch.i ? branch.i : branch.j
        gaps.set(end, (gaps.get(end) ?? 0) + BACKBONE)
      }
    }
    for (const node of enlarge) {
      loopScale.set(node, Math.min(8, (loopScale.get(node) ?? 1) * 1.2))
    }
    pass = new RadiatePass(table, pairDistance, loopScale, gapBefore, gapAfter)
  }

  // y down, for SVG
  const flip = (p: Point): Point => ({ x: p.x, y: 0 - p.y })
  const positions = pass.positions.map(flip)
  return {
    kind: 'radiate',
    positions,
    normals: pass.normals.map(flip),
    pairs: pairsOf(table),
    pseudoknots: input.pseudoknots ?? [],
    loops: pass.loops.map((l) => ({ ...l, center: flip(l.center) })),
    bounds: boundsOf(positions),
    backbone: BACKBONE,
    pairDistance,
  }
}

/** The arc layout: bases on a line, nested pairs above, pseudoknots below. */
export function arcLayout(input: LayoutInput): Layout {
  const n = input.length
  const positions = Array.from({ length: n }, (_, k) => ({ x: k * BACKBONE, y: 0 }))
  const pairs = pairsOf(input.nestedTable)
  const pseudoknots = input.pseudoknots ?? []
  const span = (ps: Pair[]) => Math.max(0, ...ps.map(({ i, j }) => (j - i) * BACKBONE))
  return {
    kind: 'arc',
    positions,
    normals: positions.map(() => ({ x: 0, y: 1 })),
    pairs,
    pseudoknots,
    loops: [],
    bounds: { minX: 0, maxX: Math.max(0, n - 1) * BACKBONE, minY: -span(pairs) / 2, maxY: span(pseudoknots) / 2 },
    backbone: BACKBONE,
    pairDistance: BACKBONE,
  }
}

/** The layout mirrored top to bottom (helices pointing down, ends at the top). */
export function flipLayout(layout: Layout): Layout {
  const flip = (p: Point): Point => ({ x: p.x, y: 0 - p.y })
  const { bounds } = layout
  return {
    ...layout,
    positions: layout.positions.map(flip),
    normals: layout.normals.map(flip),
    loops: layout.loops.map((l) => ({ ...l, center: flip(l.center) })),
    bounds: { minX: bounds.minX, maxX: bounds.maxX, minY: -bounds.maxY, maxY: -bounds.minY },
  }
}

export interface Label {
  base: number
  text: string
  /** where the text goes, and how it is anchored there */
  x: number
  y: number
  anchor: 'start' | 'middle' | 'end'
  /** a short line from the base towards the text */
  tick: [Point, Point]
}

const LABEL_FONT = 0.6
const CHAR_WIDTH = 0.55 * LABEL_FONT

function anchorFor(d: Point): Label['anchor'] {
  return d.x > 0.35 ? 'start' : d.x < -0.35 ? 'end' : 'middle'
}

/**
 * Places labels (base numbers, 5' and 3') next to their bases, trying
 * directions around each base's normal until the text overlaps no base and
 * no label placed before.
 */
export function placeLabels(layout: Layout, wanted: { base: number; text: string; direction?: Point }[]): Label[] {
  const { positions } = layout
  const cell = 1
  const grid = new Map<string, number[]>()
  positions.forEach((p, k) => {
    const key = `${Math.floor(p.x / cell)},${Math.floor(p.y / cell)}`
    const list = grid.get(key)
    if (list) {
      list.push(k)
    } else {
      grid.set(key, [k])
    }
  })
  const nearBase = (q: Point, clearance: number) => {
    const cx = Math.floor(q.x / cell)
    const cy = Math.floor(q.y / cell)
    for (let dx = -1; dx <= 1; dx++) {
      for (let dy = -1; dy <= 1; dy++) {
        for (const k of grid.get(`${cx + dx},${cy + dy}`) ?? []) {
          if (norm(sub(q, positions[k]!)) < clearance) {
            return true
          }
        }
      }
    }
    return false
  }
  const boxes: Bounds[] = []
  const boxOf = (x: number, y: number, anchor: Label['anchor'], width: number): Bounds => {
    const x0 = anchor === 'start' ? x : anchor === 'end' ? x - width : x - width / 2
    return { minX: x0, maxX: x0 + width, minY: y - LABEL_FONT / 2, maxY: y + LABEL_FONT / 2 }
  }
  const clear = (b: Bounds) => {
    const samples: Point[] = []
    for (let t = 0; t <= 1.0001; t += 0.5) {
      samples.push({ x: b.minX + (b.maxX - b.minX) * t, y: (b.minY + b.maxY) / 2 })
    }
    return (
      samples.every((q) => !nearBase(q, 0.62)) &&
      boxes.every((o) => b.maxX < o.minX - 0.1 || b.minX > o.maxX + 0.1 || b.maxY < o.minY || b.minY > o.maxY)
    )
  }
  const turns = [0, 25, -25, 50, -50, 75, -75, 100, -100, 135, -135, 180].map((deg) => (deg * Math.PI) / 180)
  return wanted.map(({ base, text, direction }) => {
    const p = positions[base]!
    const d0 = unit(direction ?? layout.normals[base] ?? { x: 0, y: 1 })
    const width = text.length * CHAR_WIDTH
    let chosen: Label | undefined
    for (const distance of [1.25, 1.8, 2.4]) {
      for (const turn of turns) {
        const d = { x: d0.x * Math.cos(turn) - d0.y * Math.sin(turn), y: d0.x * Math.sin(turn) + d0.y * Math.cos(turn) }
        const anchor = anchorFor(d)
        const x = p.x + d.x * distance
        const y = p.y + d.y * distance
        const box = boxOf(x, y, anchor, width)
        if (clear(box)) {
          chosen = { base, text, x, y, anchor, tick: [add(p, scale(d, 0.5)), add(p, scale(d, distance - 0.35))] }
          break
        }
      }
      if (chosen) {
        break
      }
    }
    chosen ??= {
      base,
      text,
      x: p.x + d0.x * 1.25,
      y: p.y + d0.y * 1.25,
      anchor: anchorFor(d0),
      tick: [add(p, scale(d0, 0.5)), add(p, scale(d0, 0.9))],
    }
    boxes.push(boxOf(chosen.x, chosen.y, chosen.anchor, width))
    return chosen
  })
}

/** Above this length, "auto" chooses the arc layout. */
export const MAX_RADIATE_LENGTH = 1500

export type LayoutKind = 'auto' | 'radiate' | 'arc'

export function layoutStructure(input: LayoutInput, kind: LayoutKind = 'auto', options?: LayoutOptions): Layout {
  const radiate = kind === 'radiate' || (kind === 'auto' && input.length <= MAX_RADIATE_LENGTH)
  return radiate ? radiateLayout(input, options) : arcLayout(input)
}
