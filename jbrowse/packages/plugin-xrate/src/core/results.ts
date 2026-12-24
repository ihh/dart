// An analysis's results, in genome coordinates: tracks (features, values
// along the genome, base pairs) and a summary. Built from per-column
// results through the reference row.

import { type Alignment, type Reference, referencePositions } from './alignment'
import { type GenomeFeature, columnAnnotationFeatures } from './annotations'
import { type ColumnPair, covaryingPairs, dotBracket, structuredRegions } from './structure'

import type { CommandRecord } from './run'

interface TrackBase {
  // unique within the analysis's results
  id: string
  name: string
  description?: string
}

export type ResultTrack =
  // features, such as segments of an annotation row or structured regions
  | (TrackBase & { kind: 'features'; features: GenomeFeature[] })
  // a value at each genome position from start (0-based); null where there
  // is none (e.g. the reference has a gap). columnValues is the same data
  // before the genome mapping, one value per alignment column from the
  // first, which a viewer of the alignment itself wants: the mapping drops
  // every column the reference has a gap in, and those are columns too
  | (TrackBase & {
      kind: 'values'
      refName: string
      start: number
      values: (number | null)[]
      columnValues?: number[]
      min?: number
      max?: number
    })
  // base pairs between genome positions i < j (0-based), with probabilities
  // if known: shown as arcs, or (show: 'probabilities') as a Hi-C-style
  // triangle of pair probabilities. columnPairs is the same data in
  // 0-based alignment columns, before the mapping
  | (TrackBase & {
      kind: 'basePairs'
      refName: string
      pairs: BasePairData[]
      columnPairs?: BasePairData[]
      show: 'arcs' | 'probabilities'
    })

// The base-pair data contract shared with the RNA arcs and dot plot plugins:
// [i, j] or [i, j, probability], 0-based genome positions, i < j.
export type BasePairData = [number, number] | [number, number, number]

export interface SummaryItem {
  label: string
  value: string | number
  detail?: string
}

// A table of results that is not a track: the rounds of a training run, say,
// where the figures belong beside each other rather than along the genome.
export interface ResultTable {
  id: string
  name: string
  description?: string
  columns: { key: string; label: string; help?: string }[]
  // one object per row, keyed by column key; a missing key shows as blank
  rows: Record<string, string | number | undefined>[]
}

export interface AnalysisResult {
  tracks: ResultTrack[]
  summary: SummaryItem[]
  // tables to show beside the summary
  tables?: ResultTable[]
  // the xrate command lines that produced the results, with the files they
  // read (grammars and the alignment), so they can be rerun natively
  commands: CommandRecord[]
  files: Record<string, string>
}

const round = (x: number, digits = 4) => (Number.isFinite(x) ? Number(x.toPrecision(digits)) : null)

// Per-column values as values along the genome.
export function valuesTrack(
  alignment: Alignment,
  reference: Reference,
  perColumn: number[],
  track: TrackBase & { min?: number; max?: number },
): ResultTrack {
  const positions = referencePositions(alignment, reference)
  let lo = Infinity
  let hi = -Infinity
  for (let c = 0; c < positions.length; c++) {
    if (positions[c]! >= 0) {
      lo = Math.min(lo, positions[c]!)
      hi = Math.max(hi, positions[c]!)
    }
  }
  const values: (number | null)[] = lo <= hi ? new Array(hi - lo + 1).fill(null) : []
  for (let c = 0; c < Math.min(positions.length, perColumn.length); c++) {
    if (positions[c]! >= 0) values[positions[c]! - lo] = round(perColumn[c]!)
  }
  const columnValues = perColumn.slice(0, positions.length).map((x) => round(x) ?? 0)
  return { ...track, kind: 'values', refName: reference.refName, start: lo <= hi ? lo : 0, values, columnValues }
}

export interface SegmentLabel {
  name: string
  color?: string
  score?: number
}

// Runs of an annotation row as features, for the characters in labels
// (others make no features).
export function segmentsTrack(
  alignment: Alignment,
  reference: Reference,
  row: string,
  labels: Record<string, SegmentLabel>,
  track: TrackBase,
): ResultTrack {
  const positions = referencePositions(alignment, reference)
  // columns where the reference has a gap are not on the genome: they take
  // the label before them, so that they don't break up a run
  let filled = ''
  for (let c = 0; c < row.length; c++) filled += positions[c]! < 0 && c > 0 ? filled[c - 1] : row[c]
  const skip = [...new Set(filled)].filter((ch) => !labels[ch]).join('')
  const features = columnAnnotationFeatures(filled, positions, reference.refName, track.id, track.id, reference.reverse, skip).map((f) => {
    const label = labels[f.name!]!
    return { ...f, type: track.id, name: label.name, label: f.name, score: label.score ?? f.score, color: label.color }
  })
  return { ...track, kind: 'features', features }
}

// Base pairs between alignment columns as pairs of genome positions; pairs
// with a column that is a gap in the reference are dropped.
export function basePairsTrack(
  alignment: Alignment,
  reference: Reference,
  pairs: ColumnPair[],
  track: TrackBase & { show: 'arcs' | 'probabilities' },
): ResultTrack {
  const positions = referencePositions(alignment, reference)
  const data: BasePairData[] = []
  for (const { i, j, probability } of pairs) {
    const a = positions[i]
    const b = positions[j]
    if (a === undefined || b === undefined || a < 0 || b < 0) continue
    const [lo, hi] = a < b ? [a, b] : [b, a]
    data.push(probability === undefined ? [lo, hi] : [lo, hi, round(probability, 3)!])
  }
  data.sort((x, y) => x[0] - y[0] || x[1] - y[1])
  const columnPairs: BasePairData[] = pairs.map(({ i, j, probability }) => {
    const [a, b] = i < j ? [i, j] : [j, i]
    return probability === undefined ? [a, b] : [a, b, round(probability, 3)!]
  })
  return { ...track, kind: 'basePairs', refName: reference.refName, pairs: data, columnPairs }
}

// One feature per structured region (the span of an outermost base pair),
// with its structure in dot-bracket notation and its sequence (the
// reference's residues, 5' to 3' along the alignment), which the RNA
// structure plugin draws; mean pair probability as the score if known.
export function structuresTrack(
  alignment: Alignment,
  reference: Reference,
  pairs: ColumnPair[],
  track: TrackBase,
): ResultTrack {
  const positions = referencePositions(alignment, reference)
  const row = alignment.rows[alignment.names.indexOf(reference.row)]!
  const features: GenomeFeature[] = []
  for (const region of structuredRegions(pairs)) {
    const keep = (c: number) => positions[c]! >= 0
    const structure = dotBracket(region.pairs, region.start, region.end, keep)
    const sequence = [...row.slice(region.start, region.end + 1)].filter((_, k) => keep(region.start + k)).join('')
    const covered = []
    for (let c = region.start; c <= region.end; c++) if (keep(c)) covered.push(positions[c]!)
    if (covered.length < 2 || !structure.includes('(')) continue
    const probabilities = region.pairs.map((p) => p.probability).filter((p): p is number => p !== undefined)
    const covarying = covaryingPairs(alignment.rows, region.pairs.filter((p) => keep(p.i) && keep(p.j)))
    features.push({
      uniqueId: `${track.id}-${region.start}`,
      refName: reference.refName,
      start: Math.min(...covered),
      end: Math.max(...covered) + 1,
      strand: reference.reverse ? -1 : 1,
      type: 'structured_region',
      name: `${structure.replace(/[^(]/g, '').length} base pairs`,
      structure,
      sequence,
      basePairs: structure.replace(/[^(]/g, '').length,
      covaryingBasePairs: covarying,
      score: probabilities.length ? round(probabilities.reduce((a, b) => a + b, 0) / probabilities.length, 3)! : undefined,
      firstColumn: region.start + 1,
      lastColumn: region.end + 1,
    })
  }
  return { ...track, kind: 'features', features }
}
