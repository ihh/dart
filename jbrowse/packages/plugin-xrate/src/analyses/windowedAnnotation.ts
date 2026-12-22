// Shared by the analyses that fit a phylo-HMM and then annotate with it
// (conserved and accelerated regions, lineage-specific acceleration, dN/dS
// along a gene): prepare the grammar, work out how much overlap its windows
// need from the grammar itself, annotate, and merge the windows.
//
// The preparation step is what makes the overlap honest. Training with -t,
// or expanding the macros with -x, both give back a grammar that is fully
// explicit and (after training) carries the fitted parameters, which is the
// grammar core/mixing.ts reads the mixing rate out of. Annotating with that
// grammar rather than the template also means every window uses exactly the
// same model: a template whose macros count codon frequencies in "the
// alignment" would otherwise count them separately in each window, and the
// windows would not be comparable.
//
// Both runs were checked against annotating with the template directly: the
// annotation rows and the wiggles are byte for byte the same.

import { type GrammarWindowing, type WindowSafety, grammarWindowing, windowSafety, windowSummary } from '../core/mixing'
import { type Alignment, type Reference, columns } from '../core/alignment'
import { grammarParameters } from '../core/xrateOutput'
import { mergeRows, mergeValues } from '../core/windows'

import type { AnalysisRun } from '../core/run'
import type { SummaryItem } from '../core/results'
import type { Window } from '../core/windows'
import type { RunOutput } from '../core/xrateOutput'

export interface WindowedAnnotationOptions {
  grammar: string
  grammarName: string
  // fit the grammar's free parameters with EM before annotating. Training is
  // one job on the whole alignment: it is linear in the alignment's length
  // for a phylo-HMM, and the posterior counts it needs are over the whole
  // parse, so it is not windowed.
  train: boolean
  trainArgs?: string[]
  annotateArgs?: string[]
  // columns per window, and how close a windowed run's posteriors should be
  // to a single-window run's (core/mixing.ts turns this into the overlap)
  window: number
  tolerance: number
  trainLabel: string
  label: string
  reference?: Reference
  onPartial?: (partial: WindowedAnnotation) => void
}

export interface WindowedAnnotation {
  // per-column annotation rows and wiggles, merged over the windows
  rows: Record<string, string>
  wiggles: Record<string, number[]>
  // the grammar that was annotated with: trained, or just macro-expanded
  grammar: string
  parameters: Record<string, number>
  windowing: GrammarWindowing
  safety: WindowSafety
  windows: number
  // of the training run, in bits, if the grammar was trained
  trainedBits?: number
  summary: SummaryItem[]
}

export async function windowedAnnotation(
  run: AnalysisRun,
  alignment: Alignment,
  options: WindowedAnnotationOptions,
): Promise<WindowedAnnotation> {
  const length = columns(alignment)
  const name = options.grammarName.replace(/\.eg$/, '')

  // one job to prepare the grammar: fitted, or just expanded
  run.expect(1)
  const prepared = await run.xrate({
    alignment,
    grammar: options.grammar,
    grammarName: options.grammarName,
    args: options.train ? ['-noa', ...(options.trainArgs ?? [])] : ['-x', 'expanded.eg', '-noa'],
    train: options.train,
    label: options.trainLabel,
  })
  const grammar = prepared.files[options.train ? 'trained.eg' : 'expanded.eg']
  if (!grammar) throw new Error(`xrate wrote no ${options.train ? 'trained' : 'expanded'} grammar`)
  const grammarFile = `${name}-${options.train ? 'trained' : 'expanded'}.eg`
  run.inputs[grammarFile] = grammar
  const parameters = grammarParameters(grammar)
  // xrate records the log-likelihood it reached in the grammar it writes,
  // which is the only place it appears for a training run with -noa
  const bits = /\(final-bits\s+(-?[\d.eE+]+)\)/.exec(grammar)?.[1]
  const trainedBits = options.train && bits !== undefined ? Number(bits) : undefined

  const windowing = grammarWindowing(grammar)
  const safety = windowSafety(windowing, { length, window: options.window, tolerance: options.tolerance })
  if (safety.refusal) {
    throw new Error(
      `This alignment is ${length} columns, more than the ${options.window}-column window, and ${safety.refusal}`,
    )
  }
  const { size, overlap, stride } = safety.plan

  const merge = (results: { window: Window; output: RunOutput }[]): WindowedAnnotation => {
    const windows = results.map((r) => r.window)
    const rowNames = new Set(results.flatMap(({ output }) => Object.keys(output.rows)))
    const wiggleNames = new Set(results.flatMap(({ output }) => Object.keys(output.wiggles)))
    return {
      rows: Object.fromEntries(
        [...rowNames].map((row) => [row, mergeRows(windows, results.map((r) => r.output.rows[row]), length)]),
      ),
      wiggles: Object.fromEntries(
        [...wiggleNames].map((track) => [track, mergeValues(windows, results.map((r) => r.output.wiggles[track]), length)]),
      ),
      grammar,
      parameters,
      windowing,
      safety,
      windows: windows.length,
      trainedBits,
      summary: [{ label: 'Columns', value: length }, ...windowSummary(safety, windowing, windows.length)],
    }
  }

  const results = await run.windows(
    alignment,
    size,
    overlap,
    (windowAlignment) => ({
      alignment: windowAlignment,
      grammar,
      grammarName: grammarFile,
      args: options.annotateArgs ?? [],
      wiggle: true,
      label: options.label,
    }),
    {
      reference: options.reference,
      stride,
      onWindow: options.onPartial ? (done) => options.onPartial!(merge(done)) : undefined,
    },
  )
  return merge(results)
}

/** The mean length, in emissions, of a run of state k: 1 / (jump (1 - q_k)). */
export function meanSegment(parameters: Record<string, number>, q: string) {
  const jump = parameters.jump
  const frequency = parameters[q]
  if (jump === undefined || frequency === undefined || !(jump * (1 - frequency) > 0)) return undefined
  return 1 / (jump * (1 - frequency))
}
