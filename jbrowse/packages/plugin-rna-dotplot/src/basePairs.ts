// Base pairs and their probabilities, read from the shared `pairs` contract
// (also used by plugin-rna-arcs and the xrate analyses), BEDPE or ViennaRNA
// dot plots, and binned into the contact records that JBrowse's Hi-C
// renderer draws. Nothing here depends on JBrowse, so it is unit-tested
// directly.

// A base pair: i < j are the 0-based genome positions of the two bases, p
// the probability that they pair.
export interface BasePair {
  i: number
  j: number
  p: number
}

// What JBrowse's HicRenderer draws: one square per (bin1, bin2), at
// bin1 * resolution of region region1Idx and bin2 * resolution of region
// region2Idx, colored by counts (here: a probability).
export interface ContactRecord {
  bin1: number
  bin2: number
  counts: number
  region1Idx: number
  region2Idx: number
}

export interface Region {
  refName: string
  start: number
  end: number
}

// Bin sizes in bp, finest first. A 1-2-5 series, so that each zoom level gets
// bins of 1-2 pixels (the same rule as HicAdapter, see chooseResolution).
export const RESOLUTIONS = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000]

function position(value: unknown, what: string) {
  if (typeof value !== 'number' || !Number.isInteger(value) || value < 0) {
    throw new Error(`${what}: ${JSON.stringify(value)} is not a 0-based genome position (an integer >= 0)`)
  }
  return value
}

// a text field that should hold an integer (Number('') would be 0)
function integer(field: string) {
  return /^-?\d+$/.test(field) ? Number(field) : field
}

function probability(value: unknown, what: string) {
  if (typeof value !== 'number' || !(value >= 0 && value <= 1)) {
    throw new Error(`${what}: ${JSON.stringify(value)} is not a probability (a number from 0 to 1)`)
  }
  return value
}

// Checks one pair; i > j is swapped (a pair is unordered), i = j rejected.
function basePair(i: number, j: number, p: number, what: string): BasePair {
  if (i === j) throw new Error(`${what}: a base cannot pair with itself (i = j = ${i})`)
  return i < j ? { i, j, p } : { i: j, j: i, p }
}

// The shared contract: an array of [i, j] or [i, j, p], i < j 0-based genome
// positions, p (default 1) the pair's probability.
export function readPairs(pairs: unknown): BasePair[] {
  if (pairs === undefined || pairs === null) return []
  if (!Array.isArray(pairs)) throw new Error(`pairs must be an array of [i, j] or [i, j, p], not ${JSON.stringify(pairs)}`)
  return pairs.map((pair: unknown, n) => {
    const what = `pairs[${n}]`
    if (!Array.isArray(pair) || pair.length < 2 || pair.length > 3) {
      throw new Error(`${what}: ${JSON.stringify(pair)} is not [i, j] or [i, j, p]`)
    }
    return basePair(
      position(pair[0], `${what}[0]`),
      position(pair[1], `${what}[1]`),
      pair.length === 3 ? probability(pair[2], `${what}[2]`) : 1,
      what,
    )
  })
}

// BEDPE: chrom1 start1 end1 chrom2 start2 end2 [name [score ...]], 0-based
// starts, score = probability (1 if absent or "."). Pairs between two
// chromosomes, and BEDPE's unpaired entries (chrom ".", start -1), are not
// base pairs of one RNA, so they are skipped.
export function parseBedpe(text: string): Map<string, BasePair[]> {
  const byRef = new Map<string, BasePair[]>()
  text.split(/\r?\n/).forEach((line, n) => {
    if (!line.trim() || /^(#|track\b|browser\b)/.test(line)) return
    const what = `BEDPE line ${n + 1}`
    // BEDPE is tab-separated, but allow other whitespace in hand-written files
    const fields = line.includes('\t') ? line.split('\t').map((f) => f.trim()) : line.trim().split(/\s+/)
    if (fields.length < 6) throw new Error(`${what}: expected at least 6 columns (chrom1 start1 end1 chrom2 start2 end2), got ${fields.length}`)
    const [chrom1, start1, , chrom2, start2] = fields as [string, string, string, string, string]
    if (chrom1 === '.' || chrom2 === '.' || start1 === '-1' || start2 === '-1' || chrom1 !== chrom2) return
    const score = fields[7]
    const pair = basePair(
      position(integer(start1), `${what}, start1`),
      position(integer(start2), `${what}, start2`),
      score === undefined || score === '' || score === '.' ? 1 : probability(Number(score), `${what}, score`),
      what,
    )
    const pairs = byRef.get(chrom1)
    if (pairs) pairs.push(pair)
    else byRef.set(chrom1, [pair])
  })
  return byRef
}

// ViennaRNA dot plots (RNAfold -p, RNAplfold): the base-pair probabilities are
// the lines "i j sqrt(p) ubox", 1-based positions in the folded sequence;
// "lbox" lines (the MFE structure) and the PostScript around them are ignored.
// firstBase is the 0-based genome position of the sequence's first base.
export function parseDotPlot(text: string, firstBase: number): BasePair[] {
  const pairs: BasePair[] = []
  text.split(/\r?\n/).forEach((line, n) => {
    const match = /^\s*(\d+)\s+(\d+)\s+(\S+)\s+ubox\s*$/.exec(line)
    if (!match) return
    const what = `dot plot line ${n + 1}`
    const sqrtP = Number(match[3])
    pairs.push(
      basePair(
        position(firstBase + Number(match[1]) - 1, `${what}, i`),
        position(firstBase + Number(match[2]) - 1, `${what}, j`),
        probability(sqrtP * sqrtP, `${what}, probability`),
        what,
      ),
    )
  })
  return pairs
}

// HicAdapter's rule: the coarsest bin size that is at most twice the bp per
// pixel (times a multiplier), else the finest. bp is the view's bpPerPx
// divided by the display's resolution setting (its "Finer/Coarser resolution"
// menu items).
export function chooseResolution(bp: number, multiplier = 1) {
  let chosen = RESOLUTIONS[0]!
  for (const r of RESOLUTIONS) {
    if (r <= 2 * bp * multiplier) chosen = r
  }
  return chosen
}

// The pairs of one reference sequence, sorted by i for range queries.
export class PairIndex {
  readonly pairs: BasePair[]

  constructor(pairs: BasePair[]) {
    this.pairs = [...pairs].sort((a, b) => a.i - b.i || a.j - b.j)
  }

  // index of the first pair with i >= position
  private lowerBound(position: number) {
    let lo = 0
    let hi = this.pairs.length
    while (lo < hi) {
      const mid = (lo + hi) >> 1
      if (this.pairs[mid]!.i < position) lo = mid + 1
      else hi = mid
    }
    return lo
  }

  // pairs with start <= i < end
  *withFirstBaseIn(start: number, end: number) {
    for (let k = this.lowerBound(start); k < this.pairs.length && this.pairs[k]!.i < end; k++) {
      yield this.pairs[k]!
    }
  }

  // pairs that overlap [start, end), as features spanning i..j
  *overlapping(start: number, end: number) {
    for (const pair of this.pairs) {
      if (pair.i >= end) break
      if (pair.j >= start) yield pair
    }
  }
}

// The contact records of the pairs whose two bases are both in the displayed
// regions, binned at the given resolution. A bin's value is the maximum
// probability of its pairs (not the sum, as for Hi-C read counts), so that a
// strong pair stays visible, with its own probability, when zoomed out.
export function contactRecords(byRef: Map<string, PairIndex>, regions: Region[], resolution: number): ContactRecord[] {
  const bins = new Map<string, ContactRecord>()
  regions.forEach((region1, a) => {
    const index = byRef.get(region1.refName)
    if (!index) return
    for (const { i, j, p } of index.withFirstBaseIn(region1.start, region1.end)) {
      regions.forEach((region2, b) => {
        if (region2.refName !== region1.refName || j < region2.start || j >= region2.end) return
        // the renderer draws a record below the diagonal only if region1Idx
        // <= region2Idx (and bin1 <= bin2 within a region)
        const [pos1, idx1, pos2, idx2] = a <= b ? [i, a, j, b] : [j, b, i, a]
        const bin1 = Math.floor(pos1 / resolution)
        const bin2 = Math.floor(pos2 / resolution)
        const key = `${idx1}:${idx2}:${bin1}:${bin2}`
        const record = bins.get(key)
        if (!record) bins.set(key, { bin1, bin2, counts: p, region1Idx: idx1, region2Idx: idx2 })
        else if (p > record.counts) record.counts = p
      })
    }
  })
  return [...bins.values()]
}
