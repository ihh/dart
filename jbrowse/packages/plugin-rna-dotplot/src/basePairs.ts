// Base pairs and their probabilities, read from the shared `pairs` contract
// (also used by plugin-rna-arcs and the xrate analyses), BEDPE or ViennaRNA
// dot plots, and binned into the contact records that JBrowse's Hi-C
// display draws. Nothing here depends on JBrowse, so it is unit-tested
// directly.

// A base pair: i < j are the 0-based genome positions of the two bases, p
// the probability that they pair.
export interface BasePair {
  i: number
  j: number
  p: number
}

// The contacts between two displayed regions, as JBrowse's Hi-C display reads
// them: contact k is the bin starting at bin1[k] * resolution on region
// region1Idx against bin2[k] * resolution on region region2Idx, and its count
// is here a probability. region1Idx <= region2Idx, and bin1 <= bin2 within a
// region, so every contact lies above the diagonal.
export interface ContactMatrix {
  region1Idx: number
  region2Idx: number
  bin1: Int32Array
  bin2: Int32Array
  counts: Float32Array
}

export interface Region {
  refName: string
  start: number
  end: number
}

// The bin sizes on offer, in bp, finest first. The display takes the coarsest
// at most twice the bp per pixel, reading any zoom closer than 1 bp per pixel
// as 1; so the series has no 2, which it would take at base level, where each
// pair should have a bin of its own.
export const RESOLUTIONS = [1, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000]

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

// The pairs whose two bases are both in the displayed regions, binned at the
// given resolution, one matrix per pair of regions that has any. A bin's value
// is the maximum probability of its pairs (not the sum, as for Hi-C read
// counts), so that a strong pair stays visible, with its own probability, when
// zoomed out.
export function contactMatrices(byRef: Map<string, PairIndex>, regions: Region[], resolution: number): ContactMatrix[] {
  const matrices: ContactMatrix[] = []
  regions.forEach((region1, region1Idx) => {
    regions.forEach((region2, region2Idx) => {
      const index = byRef.get(region1.refName)
      if (region2Idx < region1Idx || region1.refName !== region2.refName || !index) return
      const bins = new Map<string, [number, number, number]>()
      const add = (first: Region, second: Region) => {
        for (const { i, j, p } of index.withFirstBaseIn(first.start, first.end)) {
          if (j < second.start || j >= second.end) continue
          const [pos1, pos2] = first === region1 ? [i, j] : [j, i]
          const bin1 = Math.floor(pos1 / resolution)
          const bin2 = Math.floor(pos2 / resolution)
          const bin = bins.get(`${bin1}:${bin2}`)
          if (!bin) bins.set(`${bin1}:${bin2}`, [bin1, bin2, p])
          else if (p > bin[2]) bin[2] = p
        }
      }
      add(region1, region2)
      // a pair whose first base is in the later region (regions can be shown
      // in any order)
      if (region1Idx !== region2Idx) add(region2, region1)
      if (!bins.size) return
      const contacts = [...bins.values()]
      matrices.push({
        region1Idx,
        region2Idx,
        bin1: Int32Array.from(contacts, ([bin1]) => bin1),
        bin2: Int32Array.from(contacts, ([, bin2]) => bin2),
        counts: Float32Array.from(contacts, ([, , p]) => p),
      })
    })
  })
  return matrices
}
