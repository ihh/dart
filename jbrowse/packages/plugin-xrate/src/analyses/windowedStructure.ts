// Shared by the analyses that predict RNA structure with a phylo-SCFG
// (Pfold, XDecoder): run the grammar in overlapping windows with a limited
// base-pair span, and merge the windows' predicted structures, base-pair
// probabilities and per-column annotations.

import { type Alignment, type Reference, columns } from '../core/alignment'
import { type ColumnPair, pairProbabilities, rowPairs } from '../core/structure'
import { type Window, mergeRows, mergeValues, ownsSpan } from '../core/windows'

import type { RunOutput } from '../core/xrateOutput'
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
  // how many times maxSpan the windows overlap by. Inside values in a
  // window's core are exact at an overlap of maxSpan, but outside values —
  // which is what the pair posteriors are made of — are not, and at an
  // overlap of exactly maxSpan the worst pair probability in a measured
  // Pfold run was 0.557 out, with 17 of 4015 structure columns wrong. Two
  // spans brought that to 0.0095 and nothing wrong. See doc/Windowing.md.
  // XDecoder passes 1, because its non-structural model redraws the frame
  // and rate class at every column and so carries no state between
  // structures; that was measured too, and is the documented exception.
  overlapSpans?: number
  window: number
  // smallest base-pair probability reported
  minProbability: number
  args?: string[]
  label: string
  // where the alignment is in the genome, so windows in view run first
  reference?: Reference
  // the structure so far, while windows are still running
  onPartial?: (partial: WindowedStructure) => void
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
  const overlap = Math.min((options.overlapSpans ?? 2) * options.maxSpan, Math.max(0, options.window - 1))
  const results = await run.windows(
    alignment,
    options.window,
    overlap,
    (windowAlignment) => ({
      alignment: windowAlignment,
      grammar: options.grammar,
      grammarName: options.grammarName,
      args: ['-l', String(options.maxSpan), '-pp', '-mpp', String(options.minProbability), ...(options.args ?? [])],
      wiggle: true,
      label: options.label,
    }),
    {
      reference: options.reference,
      onWindow: options.onPartial ? (done) => options.onPartial!(mergeWindows(done, columns(alignment), overlap, options)) : undefined,
    },
  )
  return mergeWindows(results, columns(alignment), overlap, options)
}

// Merges the outputs of any of the windows (all of them, or those done so
// far): each pair, and each column, comes from the window that owns it.
function mergeWindows(
  results: { window: Window; output: RunOutput }[],
  length: number,
  overlap: number,
  options: WindowedStructureOptions,
): WindowedStructure {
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
