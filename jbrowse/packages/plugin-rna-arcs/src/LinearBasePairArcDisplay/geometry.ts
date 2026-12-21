// Where an arc goes: from the centre of one paired base to the centre of the
// other. A base at 0-based position p covers [p, p + 1), so its centre is
// p + 0.5. The second base is the feature's mate if it has one, else the
// feature's last base (a base pair's feature spans both bases).
export function arcEnds(feature: { refName: string; start: number; end: number; mate?: { refName?: string; start: number } }) {
  const mate = feature.mate
  return {
    left: { refName: feature.refName, coord: feature.start + 0.5 },
    right: { refName: mate?.refName ?? feature.refName, coord: (mate ? mate.start : feature.end - 1) + 0.5 },
  }
}

// The shape of an arc. At a point x between its ends a and b, a semicircle
// on [a, b] would hang r = sqrt((x - a)(b - x)) below the top of the track;
// the arc hangs K (sqrt(1 + 2r / K) - 1) below it instead, with K a sixth
// of the track's height. That is about r while r is less than K, so short
// arcs are close to semicircles, and grows as the square root of r beyond
// it, so that long arcs stay within reach of the track: an arc eight times
// as wide as the track is deep reaches its bottom, and wider ones run off
// it (as in JBrowse's own arc displays), still apart from one another.
//
// Nested pairs never cross: if [a, b] contains [c, d], then at every x in
// [c, d] both x - a ≥ x - c and b - x ≥ d - x, so the outer arc's r, and so
// its depth, is at least the inner arc's. (Capping each arc's depth at the
// track's height, as LinearPairedArcDisplay does, breaks this: an inner arc
// as deep as its outer one, but narrower, falls faster near its ends and
// crosses it.) Pairs that cross (pseudoknots) still give arcs that cross.
function depthAt(r: number, height: number) {
  const knee = height / 6
  return knee * (Math.sqrt(1 + (2 * r) / knee) - 1)
}

// How far below the top of the track the arc between x1 and x2 is at x (0
// outside the arc).
export function arcDepth(x: number, x1: number, x2: number, height: number) {
  const a = Math.min(x1, x2)
  const b = Math.max(x1, x2)
  return x <= a || x >= b ? 0 : depthAt(Math.sqrt((x - a) * (b - x)), height)
}

// The arc between screen positions x1 and x2, hanging from the top of a
// track of the given height, as an SVG path: a polyline close enough to the curve (within
// `tolerance` pixels) to look smooth. The curve is followed by the angle t
// round the semicircle (x = centre - radius cos t, r = radius sin t), which
// puts points where the curve turns: near the ends of a long arc, where it
// drops steeply, and across the bottom of a short one. Each piece is halved
// until its middle is within the tolerance of a straight line.
export function arcPath(x1: number, x2: number, height: number, tolerance = 0.25) {
  const centre = (x1 + x2) / 2
  const radius = (x2 - x1) / 2
  const point = (t: number): [number, number] => [centre - radius * Math.cos(t), depthAt(Math.abs(radius) * Math.sin(t), height)]
  const round = (n: number) => Math.round(n * 100) / 100
  const steps: string[] = [`M ${x1} 0`]
  const offLine = ([x0, y0]: number[], [x, y]: number[], [x2_, y2]: number[]) => {
    const dx = x2_ - x0
    const dy = y2 - y0
    const length = Math.hypot(dx, dy)
    return length === 0 ? Math.hypot(x - x0, y - y0) : Math.abs(dy * (x - x0) - dx * (y - y0)) / length
  }
  const piece = (t0: number, t1: number, p0: [number, number], p1: [number, number], depth: number) => {
    const t = (t0 + t1) / 2
    const p = point(t)
    if (depth < 20 && offLine(p0, p, p1) > tolerance) {
      piece(t0, t, p0, p, depth + 1)
      steps.push(`L ${round(p[0])} ${round(p[1])}`)
      piece(t, t1, p, p1, depth + 1)
    }
  }
  // start from eight pieces, so that no turn of the curve is missed
  const pieces = 8
  let previous = point(0)
  for (let k = 1; k <= pieces; k++) {
    const next = point((Math.PI * k) / pieces)
    piece((Math.PI * (k - 1)) / pieces, (Math.PI * k) / pieces, previous, next, 0)
    steps.push(k === pieces ? `L ${x2} 0` : `L ${round(next[0])} ${round(next[1])}`)
    previous = next
  }
  return steps.join(' ')
}
