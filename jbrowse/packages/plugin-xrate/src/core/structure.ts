// RNA secondary structure in xrate's output: base pairs from annotation rows
// (such as Pfold's #=GC PFOLD or XDecoder's #=GC SS_cons), base-pair
// probabilities from posterior probabilities of the grammar's pair states,
// and the structured regions they make up.

import type { GffRecord } from './annotations'

// A base pair between alignment columns i < j (0-based), with its posterior
// probability if known.
export interface ColumnPair {
  i: number
  j: number
  probability?: number
}

const OPENERS = '<([{'
const CLOSERS = '>)]}'

// The base pairs of a row in dot-bracket-like notation: <>, (), [] and {}
// pair; other characters are unpaired.
export function rowPairs(row: string): ColumnPair[] {
  const stacks: number[][] = OPENERS.split('').map(() => [])
  const pairs: ColumnPair[] = []
  for (let c = 0; c < row.length; c++) {
    const ch = row[c]!
    const open = OPENERS.indexOf(ch)
    const close = CLOSERS.indexOf(ch)
    if (open >= 0) {
      stacks[open]!.push(c)
    } else if (close >= 0) {
      const i = stacks[close]!.pop()
      if (i === undefined) throw new Error(`Unbalanced structure: "${ch}" in column ${c + 1} closes nothing`)
      pairs.push({ i, j: c })
    }
  }
  const unclosed = stacks.flat()
  if (unclosed.length) throw new Error(`Unbalanced structure: column ${Math.min(...unclosed) + 1} is never closed`)
  return pairs.sort((a, b) => a.i - b.i)
}

// Base-pair probabilities from xrate's -pp output: the posterior probability
// that a pair state (one that emits the first and last column of its
// subsequence) is used at subsequence [i, j] is the probability that i and j
// pair. pairStates are the names of those states (GFF type); probabilities
// of states pairing the same columns add up.
export function pairProbabilities(gff: GffRecord[], pairStates: string[], offset = 0): ColumnPair[] {
  const states = new Set(pairStates)
  const byPair = new Map<string, ColumnPair>()
  for (const record of gff) {
    if (!states.has(record.type) || record.end <= record.start) continue
    const logPost = Number(record.attributes.lgPost ?? record.score)
    if (!Number.isFinite(logPost)) continue
    const i = record.start - 1 + offset
    const j = record.end - 1 + offset
    const key = `${i}:${j}`
    const pair = byPair.get(key) ?? { i, j, probability: 0 }
    pair.probability! += 2 ** logPost // lgPost is log base 2
    byPair.set(key, pair)
  }
  return [...byPair.values()].map((p) => ({ ...p, probability: Math.min(1, p.probability!) })).sort((a, b) => a.i - b.i || a.j - b.j)
}

// Per-column probability of being paired, from base-pair probabilities.
export function pairedProbability(pairs: ColumnPair[], length: number) {
  const paired = new Array<number>(length).fill(0)
  for (const { i, j, probability = 1 } of pairs) {
    if (i < length) paired[i] += probability
    if (j < length) paired[j] += probability
  }
  return paired.map((p) => Math.min(1, p))
}

// Structured regions: the spans of the outermost pairs, so that a
// multi-branched structure is one region, and hairpins side by side are
// separate regions.
export function structuredRegions(pairs: ColumnPair[]): { start: number; end: number; pairs: ColumnPair[] }[] {
  const sorted = [...pairs].sort((a, b) => a.i - b.i || b.j - a.j)
  const regions: { start: number; end: number; pairs: ColumnPair[] }[] = []
  for (const pair of sorted) {
    const last = regions[regions.length - 1]
    if (last && pair.i > last.start && pair.j < last.end) last.pairs.push(pair)
    else regions.push({ start: pair.i, end: pair.j, pairs: [pair] })
  }
  return regions
}

// The structure of columns [start, end] as dot-bracket, over the columns
// for which keep(column) is true (e.g. the reference's residues); pairs
// with a dropped column are left out.
export function dotBracket(pairs: ColumnPair[], start: number, end: number, keep: (column: number) => boolean = () => true) {
  const chars: string[] = []
  const index = new Map<number, number>()
  for (let c = start; c <= end; c++) {
    if (keep(c)) {
      index.set(c, chars.length)
      chars.push('.')
    }
  }
  for (const { i, j } of pairs) {
    const a = index.get(i)
    const b = index.get(j)
    if (a !== undefined && b !== undefined) {
      chars[a] = '('
      chars[b] = ')'
    }
  }
  return chars.join('')
}

// Canonical pairs, in both orientations: Watson-Crick and the GU wobble.
const CANONICAL = new Set(['au', 'ua', 'gc', 'cg', 'gu', 'ug'])

// How many of these base pairs covary: how many hold more than one kind of
// canonical pair across the rows. The pair being conserved while the bases are
// not is the substitution pattern that tells a real helix from a chance
// complement, so this is what makes a predicted structure credible. A row with
// a gap, an ambiguity or a non-canonical pair at the two columns is not
// counted, and a pair that only one row resolves cannot covary.
export function covaryingPairs(rows: string[], pairs: ColumnPair[]): number {
  let covarying = 0
  for (const { i, j } of pairs) {
    const kinds = new Set<string>()
    for (const row of rows) {
      const pair = `${row[i] ?? ''}${row[j] ?? ''}`.toLowerCase().replace(/t/g, 'u')
      if (CANONICAL.has(pair)) kinds.add(pair)
      if (kinds.size > 1) break
    }
    if (kinds.size > 1) covarying++
  }
  return covarying
}
