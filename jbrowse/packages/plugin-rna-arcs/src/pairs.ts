// Base pairs from the adapter's sources, and the features that show them.

export interface BasePair {
  refName: string
  // 0-based genome positions of the two paired bases, i < j
  i: number
  j: number
  // the probability of the pair (0..1), if known
  p?: number
  // what the pair came from (a BEDPE name, or the feature with the
  // structure), for the label
  source?: string
  strand?: number
}

function describe(value: unknown) {
  return JSON.stringify(value) ?? String(value)
}

function checkProbability(p: number, where: string) {
  if (!Number.isFinite(p) || p < 0 || p > 1) {
    throw new Error(`${where}: the probability must be a number from 0 to 1, not ${describe(p)}`)
  }
}

// The inline pairs of an adapter configuration (the "pairs" slot), checked:
// each is [i, j] or [i, j, p], i and j 0-based positions on refName.
export function inlinePairs(pairs: unknown, refName: string): BasePair[] {
  if (pairs === undefined || pairs === null) return []
  if (!Array.isArray(pairs)) throw new Error(`pairs must be an array of [i, j] or [i, j, p], not ${describe(pairs)}`)
  if (pairs.length && !refName) throw new Error('pairs needs a refName (the sequence the positions are on)')
  return pairs.map((pair: unknown, n) => {
    const where = `pairs[${n}]`
    if (!Array.isArray(pair) || pair.length < 2 || pair.length > 3) {
      throw new Error(`${where}: expected [i, j] or [i, j, p], not ${describe(pair)}`)
    }
    const [a, b, p] = pair as unknown[]
    for (const x of [a, b]) {
      if (typeof x !== 'number' || !Number.isInteger(x) || x < 0) {
        throw new Error(`${where}: positions must be 0-based integers, not ${describe(pair)}`)
      }
    }
    if (a === b) throw new Error(`${where}: a base cannot pair with itself (${describe(pair)})`)
    // i < j is the contract; accept the pair either way round
    const [i, j] = (a as number) < (b as number) ? [a as number, b as number] : [b as number, a as number]
    if (p === undefined || p === null) return { refName, i, j }
    if (typeof p !== 'number') throw new Error(`${where}: the probability must be a number, not ${describe(p)}`)
    checkProbability(p, where)
    return { refName, i, j, p }
  })
}

// Base pairs from a BEDPE file: one pair per line, each end one base
// (chrom1 start1 end1 chrom2 start2 end2 [name [score ...]]), the score, if
// any, being the probability. Header, comment and "track"/"browser" lines
// are skipped.
export function parseBedpe(text: string): BasePair[] {
  const pairs: BasePair[] = []
  const lines = text.split(/\r\n|\r|\n/)
  lines.forEach((line, n) => {
    if (!line.trim() || /^(#|track\b|browser\b)/.test(line)) return
    const where = `BEDPE line ${n + 1}`
    const fields = line.includes('\t') ? line.split('\t') : line.trim().split(/\s+/)
    if (fields.length < 6) throw new Error(`${where}: expected at least 6 columns, found ${fields.length}`)
    const [chrom1, s1, e1, chrom2, s2, e2, name, score] = fields
    const [start1, end1, start2, end2] = [s1, e1, s2, e2].map(Number) as [number, number, number, number]
    if (![start1, end1, start2, end2].every((x) => Number.isInteger(x) && x >= 0)) {
      throw new Error(`${where}: start and end must be 0-based integers`)
    }
    if (end1 !== start1 + 1 || end2 !== start2 + 1) {
      throw new Error(`${where}: each end of a base pair must be one base (end = start + 1)`)
    }
    if (chrom1 !== chrom2) throw new Error(`${where}: the two bases are on different sequences (${chrom1}, ${chrom2})`)
    if (start1 === start2) throw new Error(`${where}: a base cannot pair with itself`)
    const pair: BasePair = {
      refName: chrom1!,
      i: Math.min(start1, start2),
      j: Math.max(start1, start2),
    }
    if (name && name !== '.') pair.source = name
    if (score !== undefined && score !== '' && score !== '.') {
      const p = Number(score)
      checkProbability(p, `${where} (score)`)
      pair.p = p
    }
    pairs.push(pair)
  })
  return pairs
}

function formatProbability(p: number) {
  return p.toFixed(3).replace(/\.?0+$/, '') || '0'
}

// The data of the feature that shows one base pair: it spans both bases
// (start = i, end = j + 1), so that it is fetched whenever its arc crosses
// the view; "mate" is the second base (LinearBasePairArcDisplay joins the
// centres of the feature's first base and its mate's; LinearPairedArcDisplay
// joins their starts).
export function basePairFeatureData(pair: BasePair, uniqueId: string) {
  const { refName, i, j, p, source, strand } = pair
  const label = `${i + 1}–${j + 1}${p === undefined ? '' : `, p = ${formatProbability(p)}`}`
  return {
    uniqueId,
    refName,
    start: i,
    end: j + 1,
    type: 'base_pair',
    name: source ? `${source}: ${label}` : `base pair ${label}`,
    // 1-based positions of the two bases, for the feature details
    left_base: i + 1,
    right_base: j + 1,
    ...(p === undefined ? {} : { score: p }),
    ...(source === undefined ? {} : { source_name: source }),
    ...(strand === undefined ? {} : { strand }),
    mate: { refName, start: j, end: j + 1 },
  }
}
