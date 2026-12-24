// Running xrate for an analysis: building command lines and input files,
// recording what was run (so results can be reproduced with the native
// program), estimating a tree when the alignment has none, and running
// windows of long alignments in parallel.

import jukesCantor from '@grammars/jukescantor.eg?raw'

import { type Alignment, type Reference, columns, referencePositions, sliceColumns, toStockholm } from './alignment'
import { treeSourceFor } from './treeSource'
import { type Window, planWindows } from './windows'
import { type RunOutput, type XrateJob, type XrateResult, parseRun } from './xrateOutput'

import type { AnalysisResult } from './results'

export interface ExecutorOptions {
  onStderr?: (line: string) => void
  // when jobs wait for a worker, the one with the lowest priority runs next;
  // asked each time a worker comes free
  priority?: () => number
}

// Runs one xrate job: in the browser, on a pool of Web Workers; in tests, in
// Node.js.
export type Executor = (job: XrateJob, options?: ExecutorOptions) => Promise<XrateResult>

// A stretch of the genome: 0-based, end exclusive.
export interface GenomeRegion {
  refName: string
  start: number
  end: number
}

export interface Progress {
  done: number
  total: number
  // of the done jobs, how many were answered from the result cache
  cached: number
}

export interface AnalysisContext {
  run: Executor
  // called as jobs finish
  progress?: (progress: Progress) => void
  // xrate's log, line by line
  log?: (line: string) => void
  // logging tags to turn on, passed to every run as '-log TAG'. They go on
  // the command line, so they are part of what the cache key is computed
  // from and a run with logging on does not answer one without it.
  logTags?: string[]
  signal?: AbortSignal
  // the parts of the genome in view now: windows there run first
  focus?: () => GenomeRegion[]
  // results so far, while windows are still running
  partial?: (result: AnalysisResult) => void
}

// How far a window's core is from the regions in view, in bases (0 if it
// overlaps one); Infinity if it has no reference residue or none of the
// regions is on its sequence.
export function distanceFromFocus(span: GenomeRegion | undefined, focus: GenomeRegion[]) {
  let best = Number.POSITIVE_INFINITY
  if (!span) return best
  for (const region of focus) {
    if (region.refName !== span.refName) continue
    best = Math.min(best, Math.max(0, region.start - span.end, span.start - region.end))
  }
  return best
}

export interface RunSpec {
  alignment: Alignment
  // further alignments for the same job, written into the same file after the
  // first. xrate trains on every alignment it is given, so this is how a
  // grammar is fitted to a sample of windows rather than to one of them.
  moreAlignments?: Alignment[]
  // rows to write as #=GC lines of the alignment, by tag. xrate reads a
  // grammar's annotation from the row of that name, so this is how a run is
  // constrained to an annotation that is already known; '.' in the row leaves
  // a column free. They go with `spec.alignment` alone, not with the further
  // alignments of a training job.
  columnAnnotations?: Record<string, string>
  // the grammar's text, or else one of xrate's presets
  grammar?: string
  grammarName?: string // its file name in the commands shown to the user
  preset?: string
  args?: string[]
  // write wiggles and GFF to files (rather than #=GF lines)
  wiggle?: boolean
  gff?: boolean
  // train the grammar (-t) before annotating; the trained grammar is the
  // output's files['trained.eg']
  train?: boolean
  // a name for this run in the list of commands
  label?: string
  // false: always run, never answer from the result cache
  cache?: boolean
}

export interface CommandRecord {
  label: string
  command: string
}

const ALIGNMENT = 'alignment.stk'
const TRAINED = 'trained.eg'
const WIGGLE = 'annotation.wig'
const GFF = 'annotation.gff'

function quote(arg: string) {
  return /^[\w./:=+-]+$/.test(arg) ? arg : `'${arg.replace(/'/g, "'\\''")}'`
}

export class AnalysisRun {
  readonly commands: CommandRecord[] = []
  // input files worth offering for download (grammars, by file name)
  readonly inputs: Record<string, string> = {}
  // the tree estimated by withTree, if it was needed
  estimatedTree?: string
  // the tree source whose topology it was fitted to, if there was one
  treeSourceName?: string
  private done = 0
  private total = 0
  private cached = 0

  constructor(readonly context: AnalysisContext) {}

  private checkCancelled() {
    if (this.context.signal?.aborted) {
      const error = new Error('Cancelled')
      error.name = 'AbortError'
      throw error
    }
  }

  // Declares how many more jobs are coming, for progress reporting.
  expect(jobs: number) {
    this.total += jobs
    this.reportProgress()
  }

  private reportProgress() {
    this.context.progress?.({ done: this.done, total: this.total, cached: this.cached })
  }

  // Results so far, for the view to show while windows are still running.
  partial(result: AnalysisResult) {
    this.context.partial?.(result)
  }

  async xrate(spec: RunSpec, options: { priority?: () => number } = {}): Promise<RunOutput> {
    this.checkCancelled()
    const files: Record<string, string> = {
      [ALIGNMENT]: [toStockholm(spec.alignment, spec.columnAnnotations ?? {}), ...(spec.moreAlignments ?? []).map((a) => toStockholm(a))].join(''),
    }
    const args: string[] = []
    if (spec.grammar !== undefined) {
      const name = spec.grammarName ?? 'grammar.eg'
      files[name] = spec.grammar
      this.inputs[name] = spec.grammar
      args.push('-g', name)
    } else if (spec.preset) {
      args.push('-p', spec.preset)
    }
    for (const tag of this.context.logTags ?? []) args.push('-log', tag)
    if (spec.train) args.push('-t', TRAINED)
    args.push(...(spec.args ?? []))
    if (spec.wiggle) args.push('-wig', WIGGLE)
    if (spec.gff) args.push('-gff', GFF)
    args.push(ALIGNMENT)
    const label = spec.label ?? 'xrate'
    if (!this.commands.some((c) => c.label === label)) {
      this.commands.push({ label, command: `xrate ${args.map(quote).join(' ')}` })
    }
    const result = await this.context.run({ args, files, cache: spec.cache }, { onStderr: this.context.log, priority: options.priority })
    this.done++
    if (result.cached) this.cached++
    this.reportProgress()
    this.checkCancelled()
    return parseRun(result, { wiggle: spec.wiggle ? WIGGLE : undefined, gff: spec.gff ? GFF : undefined })
  }

  /**
   * The alignment with a tree: its own, or one estimated here.
   *
   * The topology comes from a registered tree source if one will take this
   * alignment (core/treeSource.ts), and otherwise from xrate's own
   * neighbor-joining. Either way xrate fits the branch lengths under the
   * Jukes-Cantor model (a regular grammar, so this is quick even for long
   * alignments); a source's own branch lengths come from its own model and are
   * worse than xrate's, so they are never used as they stand.
   */
  async withTree(alignment: Alignment): Promise<Alignment> {
    if (alignment.tree) return alignment
    const source = await treeSourceFor({ alignment, signal: this.context.signal })
    let topology: string | undefined
    if (source) {
      try {
        topology = await source.tree({ alignment, signal: this.context.signal })
        this.treeSourceName = source.name
      } catch (error) {
        // a source that fails is reported and then left out of it: a tree from
        // xrate is better than no analysis
        this.context.log?.(
          `${source.name} could not build a tree, so xrate's own is used: ${error instanceof Error ? error.message : String(error)}`,
        )
      }
    }
    this.expect(1)
    const output = await this.xrate({
      // the topology goes in on the alignment, as a tree xrate is to refit
      alignment: topology ? { ...alignment, tree: topology } : alignment,
      grammar: jukesCantor,
      grammarName: 'jukescantor.eg',
      args: [...(topology ? [] : ['-nj']), '-obl', '-noa'],
      label: topology ? `Fit branch lengths to the ${source!.name} tree` : 'Estimate the tree',
    })
    if (!output.tree) throw new Error('xrate did not estimate a tree')
    this.estimatedTree = output.tree
    return { ...alignment, tree: output.tree }
  }

  // Runs a job on each window of the alignment, in parallel (as many at once
  // as the executor allows), and returns the outputs with their windows, in
  // order. Given the reference, windows in view (context.focus) run first,
  // then the others, nearest first; onWindow sees the windows done so far,
  // in order, each time one finishes.
  async windows(
    alignment: Alignment,
    size: number,
    overlap: number,
    spec: (window: Alignment, index: number, bounds: Window) => RunSpec,
    options: {
      reference?: Reference
      onWindow?: (done: { window: Window; output: RunOutput }[]) => void
      // columns per window start: 3 for a codon grammar, whose windows must
      // fall in frame (core/mixing.ts works this out from the grammar)
      stride?: number
    } = {},
  ): Promise<{ window: Window; output: RunOutput }[]> {
    const windows = planWindows(columns(alignment), size, overlap, options.stride)
    this.expect(windows.length)
    const spans = options.reference ? windowSpans(alignment, options.reference, windows) : []
    const { focus } = this.context
    const priority = (k: number) =>
      focus && options.reference ? () => distanceFromFocus(spans[k], focus()) : () => k
    // the first jobs take free workers straight away, so start them in
    // order of priority as it is now
    const order = windows.map((_, k) => k)
    const now = order.map((k) => priority(k)())
    order.sort((a, b) => now[a]! - now[b]! || a - b)
    const outputs: (RunOutput | undefined)[] = []
    const finished = () =>
      windows.flatMap((window, k) => (outputs[k] ? [{ window, output: outputs[k] }] : []))
    await Promise.all(
      order.map(async (k) => {
        const window = windows[k]!
        outputs[k] = await this.xrate(spec(sliceColumns(alignment, window.start, window.end), k, window), { priority: priority(k) })
        if (options.onWindow && outputs.filter(Boolean).length < windows.length) options.onWindow(finished())
      }),
    )
    return finished()
  }
}

// The genome span of each window's core: the reference residues in it.
function windowSpans(alignment: Alignment, reference: Reference, windows: Window[]): (GenomeRegion | undefined)[] {
  const positions = referencePositions(alignment, reference)
  return windows.map((window) => {
    let start = Number.POSITIVE_INFINITY
    let end = Number.NEGATIVE_INFINITY
    for (let c = window.coreStart; c < window.coreEnd; c++) {
      const p = positions[c]!
      if (p < 0) continue
      start = Math.min(start, p)
      end = Math.max(end, p + 1)
    }
    return end > start ? { refName: reference.refName, start, end } : undefined
  })
}
