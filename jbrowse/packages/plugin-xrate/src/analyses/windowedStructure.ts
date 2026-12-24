// Shared by the analyses that predict RNA structure with a phylo-SCFG
// (Pfold, XDecoder): run the grammar in overlapping windows with a limited
// base-pair span, and merge the windows' predicted structures, base-pair
// probabilities and per-column annotations.

import { type Alignment, type Reference, columns, sliceColumns } from '../core/alignment'
import { type ColumnPair, pairProbabilities, rowPairs } from '../core/structure'
import { type WindowSafety, bandedScfg, windowSafety, windowSummary } from '../core/mixing'
import { type Window, mergeRows, mergeValues, ownsSpan } from '../core/windows'

import type { RunOutput } from '../core/xrateOutput'
import { TRAINED } from './training'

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
  // how close a windowed run's posteriors should be to a single-window run's.
  // For a grammar with base pairs this fixes the overlap as a multiple of
  // maxSpan: two spans for 0.1, four for 0.01 (core/mixing.ts). Inside values
  // in a window's core are exact at an overlap of maxSpan, but outside values
  // — which is what the pair posteriors are made of — are not, and at an
  // overlap of exactly maxSpan the worst pair probability in a measured
  // Pfold run was 0.557 out, with 17 of 4015 structure columns wrong. Two
  // spans brought that to 0.0095 and nothing wrong. See doc/Windowing.md.
  tolerance: number
  // how many times maxSpan to overlap by, instead of what the tolerance
  // implies, with the reason shown beside it in the summary. XDecoder passes
  // 1, because its non-structural model redraws the frame and rate class at
  // every column and so carries no state between structures; that was
  // measured too, and is the documented exception.
  overlapSpans?: number
  overlapNote?: string
  window: number
  // smallest base-pair probability reported
  minProbability: number
  args?: string[]
  // fit the grammar before annotating, on a sample of the windows rather than
  // on the whole alignment, which at genome scale is beyond an SCFG. Every
  // window is then annotated with the fitted grammar.
  // rows to constrain the run with, by tag, over the whole alignment; each
  // window is given its own columns of them. xrate stops if the grammar has no
  // annotation of that name, so a tag here is a claim about the grammar.
  columnAnnotations?: Record<string, string>
  train?: {
    // how many windows to sample, spread evenly along the alignment
    windows: number
    // the most columns to train on from any one window
    columnLimit: number
    args?: string[]
    label: string
  }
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
  const length = columns(alignment)
  // the grammar has base pairs (that is what pairStates names), so the
  // overlap comes from the band and not from any mixing rate
  const safety = windowSafety(bandedScfg(), {
    length,
    window: options.window,
    tolerance: options.tolerance,
    maxSpan: options.maxSpan,
    bandSpans: options.overlapSpans,
    note: options.overlapNote,
  })
  if (safety.refusal) throw new Error(`This alignment is too long to run in one piece, and ${safety.refusal}`)
  const { size, overlap, stride } = safety.plan

  const trained = options.train ? await trainOnWindows(run, alignment, size, stride, options, options.train) : undefined
  const grammar = trained?.grammar ?? options.grammar
  const grammarName = trained ? options.grammarName.replace(/\.eg$/, '-trained.eg') : options.grammarName

  const results = await run.windows(
    alignment,
    size,
    overlap,
    (windowAlignment, _index, bounds) => ({
      alignment: windowAlignment,
      grammar,
      grammarName,
      columnAnnotations: Object.fromEntries(
        Object.entries(options.columnAnnotations ?? {}).map(([tag, row]) => [tag, row.slice(bounds.start, bounds.end)]),
      ),
      args: ['-l', String(options.maxSpan), '-pp', '-mpp', String(options.minProbability),
        ...Object.keys(options.columnAnnotations ?? {}).flatMap((tag) => ['-cn', tag]),
        ...(options.args ?? [])],
      wiggle: true,
      label: options.label,
    }),
    {
      reference: options.reference,
      stride,
      onWindow: options.onPartial ? (done) => options.onPartial!(mergeWindows(done, length, safety, options, trained)) : undefined,
    },
  )
  return mergeWindows(results, length, safety, options, trained)
}

// Fits the grammar to a sample of the windows. The sample is spread evenly
// along the alignment so that it is not all of one region, and each window is
// cut to the column limit, since training cost grows with the cube of the
// columns for a grammar with base pairs. All of the sample goes to one job,
// because xrate trains on every alignment it is given at once, which is what
// makes the result a model of the whole alignment rather than of one window.
async function trainOnWindows(
  run: AnalysisRun,
  alignment: Alignment,
  size: number,
  stride: number,
  options: WindowedStructureOptions,
  train: NonNullable<WindowedStructureOptions['train']>,
): Promise<{ grammar: string; sampled: { start: number; columns: number }[]; bits?: number }> {
  const length = columns(alignment)
  const starts: number[] = []
  for (let start = 0; start < length; start += stride) starts.push(start)
  // evenly spaced, first and last included, and never the same window twice
  const wanted = Math.max(1, Math.min(train.windows, starts.length))
  const chosen = [...new Set(
    Array.from({ length: wanted }, (_, k) => starts[wanted === 1 ? 0 : Math.round((k * (starts.length - 1)) / (wanted - 1))]!),
  )]
  const pieces = chosen.map((start) => {
    const end = Math.min(start + Math.min(size, train.columnLimit), length)
    return { start, columns: end - start, alignment: sliceColumns(alignment, start, end) }
  })

  run.expect(1)
  const fitted = await run.xrate({
    alignment: pieces[0]!.alignment,
    moreAlignments: pieces.slice(1).map((p) => p.alignment),
    grammar: options.grammar,
    grammarName: options.grammarName,
    args: ['-noa', '-l', String(options.maxSpan), ...(train.args ?? [])],
    train: true,
    label: train.label,
  })
  const grammar = fitted.files[TRAINED]
  if (!grammar) throw new Error('xrate wrote no trained grammar')
  const name = options.grammarName.replace(/\.eg$/, '-trained.eg')
  run.inputs[name] = grammar
  const bits = /\(final-bits\s+(-?[\d.eE+]+)\)/.exec(grammar)?.[1]
  return {
    grammar,
    sampled: pieces.map(({ start, columns: n }) => ({ start, columns: n })),
    bits: bits === undefined ? undefined : Number(bits),
  }
}

// Merges the outputs of any of the windows (all of them, or those done so
// far): each pair, and each column, comes from the window that owns it.
function mergeWindows(
  results: { window: Window; output: RunOutput }[],
  length: number,
  safety: WindowSafety,
  options: WindowedStructureOptions,
  trained?: { sampled: { start: number; columns: number }[]; bits?: number },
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
    ...windowSummary(safety, bandedScfg(), windows.length),
    { label: 'Longest base pair allowed', value: `${options.maxSpan} columns` },
    { label: 'Predicted base pairs', value: structure.length },
  ]
  if (trained) {
    summary.push({
      label: 'Trained on',
      value: `${trained.sampled.length} window${trained.sampled.length === 1 ? '' : 's'}`,
      detail: `columns ${trained.sampled.map(({ start, columns: n }) => `${start + 1}\u2013${start + n}`).join(', ')}; every window was then annotated with the fitted grammar`,
    })
    if (trained.bits !== undefined) {
      summary.push({ label: 'Log-likelihood', value: `${trained.bits.toFixed(2)} bits`, detail: 'of the fitted grammar on the sampled windows' })
    }
  }
  return { structure, probabilities: probabilities.sort((a, b) => a.i - b.i || a.j - b.j), rows, wiggles, summary }
}
