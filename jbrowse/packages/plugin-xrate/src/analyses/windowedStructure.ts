// Shared by the analyses that predict RNA structure with a phylo-SCFG
// (Pfold, XDecoder): run the grammar in overlapping windows with a limited
// base-pair span, and merge the windows' predicted structures, base-pair
// probabilities and per-column annotations.

import { type Alignment, columns } from '../core/alignment'
import { type ColumnPair, pairProbabilities, rowPairs } from '../core/structure'
import { mergeRows, mergeValues, ownsSpan } from '../core/windows'

import type { AnalysisRun } from '../core/run'
import type { SummaryItem } from '../core/results'

export interface WindowedStructureOptions {
  grammar: string
  grammarName: string
  // the #=GC row holding the predicted structure (CYK parse)
  structureRow: string
  // names of the grammar's states that emit a base pair
  pairStates: (name: string) => boolean
  maxSpan: number
  window: number
  // smallest base-pair probability reported
  minProbability: number
  args?: string[]
  label: string
}

export interface WindowedStructure {
  // the predicted structure's pairs, with their probabilities
  structure: ColumnPair[]
  // every pair with probability at least minProbability
  probabilities: ColumnPair[]
  // per-column annotation rows and wiggles, merged
  rows: Record<string, string>
  wiggles: Record<string, number[]>
  summary: SummaryItem[]
}

export async function windowedStructure(run: AnalysisRun, alignment: Alignment, options: WindowedStructureOptions): Promise<WindowedStructure> {
  const length = columns(alignment)
  const overlap = Math.min(options.maxSpan, Math.max(0, options.window - 1))
  const results = await run.windows(alignment, options.window, overlap, (windowAlignment) => ({
    alignment: windowAlignment,
    grammar: options.grammar,
    grammarName: options.grammarName,
    args: ['-l', String(options.maxSpan), '-pp', '-mpp', String(options.minProbability), ...(options.args ?? [])],
    wiggle: true,
    label: options.label,
  }))
  const structure: ColumnPair[] = []
  const probabilities: ColumnPair[] = []
  const stateNames = new Set<string>()
  for (const { window, output } of results) {
    const row = output.rows[options.structureRow]
    if (row === undefined) throw new Error(`xrate wrote no #=GC ${options.structureRow} line`)
    for (const record of output.gff) stateNames.add(record.type)
    const states = [...stateNames].filter(options.pairStates)
    const windowProbabilities = new Map<string, number>()
    for (const pair of pairProbabilities(output.gff, states, window.start)) {
      if (!ownsSpan(window, pair.i, pair.j)) continue
      windowProbabilities.set(`${pair.i}:${pair.j}`, pair.probability!)
      probabilities.push(pair)
    }
    for (const pair of rowPairs(row)) {
      const i = pair.i + window.start
      const j = pair.j + window.start
      if (ownsSpan(window, i, j)) structure.push({ i, j, probability: windowProbabilities.get(`${i}:${j}`) })
    }
  }
  const rowNames = new Set(results.flatMap(({ output }) => Object.keys(output.rows)))
  const wiggleNames = new Set(results.flatMap(({ output }) => Object.keys(output.wiggles)))
  const windows = results.map((r) => r.window)
  const rows = Object.fromEntries([...rowNames].map((name) => [name, mergeRows(windows, results.map((r) => r.output.rows[name]), length)]))
  const wiggles = Object.fromEntries(
    [...wiggleNames].map((name) => [name, mergeValues(windows, results.map((r) => r.output.wiggles[name]), length)]),
  )
  const summary: SummaryItem[] = [
    { label: 'Columns', value: length },
    {
      label: 'Windows',
      value: windows.length,
      detail: windows.length > 1 ? `${options.window} columns, overlapping by ${overlap}` : undefined,
    },
    { label: 'Longest base pair allowed', value: `${options.maxSpan} columns` },
    { label: 'Predicted base pairs', value: structure.length },
  ]
  return { structure, probabilities: probabilities.sort((a, b) => a.i - b.i || a.j - b.j), rows, wiggles, summary }
}
