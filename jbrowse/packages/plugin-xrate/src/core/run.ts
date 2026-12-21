// Running xrate for an analysis: building command lines and input files,
// recording what was run (so results can be reproduced with the native
// program), estimating a tree when the alignment has none, and running
// windows of long alignments in parallel.

import jukesCantor from '@grammars/jukescantor.eg?raw'

import { type Alignment, columns, sliceColumns, toStockholm } from './alignment'
import { type Window, planWindows } from './windows'
import { type RunOutput, type XrateJob, type XrateResult, parseRun } from './xrateOutput'

// Runs one xrate job: in the browser, on a pool of Web Workers; in tests, in
// Node.js.
export type Executor = (job: XrateJob, options?: { onStderr?: (line: string) => void }) => Promise<XrateResult>

export interface AnalysisContext {
  run: Executor
  // called as jobs finish: done of total jobs so far
  progress?: (done: number, total: number) => void
  // xrate's log, line by line
  log?: (line: string) => void
  signal?: AbortSignal
}

export interface RunSpec {
  alignment: Alignment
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
  private done = 0
  private total = 0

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
    this.context.progress?.(this.done, this.total)
  }

  async xrate(spec: RunSpec): Promise<RunOutput> {
    this.checkCancelled()
    const files: Record<string, string> = { [ALIGNMENT]: toStockholm(spec.alignment) }
    const args: string[] = []
    if (spec.grammar !== undefined) {
      const name = spec.grammarName ?? 'grammar.eg'
      files[name] = spec.grammar
      this.inputs[name] = spec.grammar
      args.push('-g', name)
    } else if (spec.preset) {
      args.push('-p', spec.preset)
    }
    if (spec.train) args.push('-t', TRAINED)
    args.push(...(spec.args ?? []))
    if (spec.wiggle) args.push('-wig', WIGGLE)
    if (spec.gff) args.push('-gff', GFF)
    args.push(ALIGNMENT)
    const label = spec.label ?? 'xrate'
    if (!this.commands.some((c) => c.label === label)) {
      this.commands.push({ label, command: `xrate ${args.map(quote).join(' ')}` })
    }
    const result = await this.context.run({ args, files }, { onStderr: this.context.log })
    this.done++
    this.context.progress?.(this.done, this.total)
    this.checkCancelled()
    return parseRun(result, { wiggle: spec.wiggle ? WIGGLE : undefined, gff: spec.gff ? GFF : undefined })
  }

  // The alignment with a tree: its own, or one estimated by neighbor-joining
  // and branch-length optimization under the Jukes-Cantor model (a regular
  // grammar, so this is quick even for long alignments).
  async withTree(alignment: Alignment): Promise<Alignment> {
    if (alignment.tree) return alignment
    this.expect(1)
    const output = await this.xrate({
      alignment,
      grammar: jukesCantor,
      grammarName: 'jukescantor.eg',
      args: ['-nj', '-obl', '-noa'],
      label: 'Estimate the tree',
    })
    if (!output.tree) throw new Error('xrate did not estimate a tree')
    this.estimatedTree = output.tree
    return { ...alignment, tree: output.tree }
  }

  // Runs a job on each window of the alignment, in parallel (as many at once
  // as the executor allows), and returns the outputs with their windows.
  async windows(
    alignment: Alignment,
    size: number,
    overlap: number,
    spec: (window: Alignment, index: number) => RunSpec,
  ): Promise<{ window: Window; output: RunOutput }[]> {
    const windows = planWindows(columns(alignment), size, overlap)
    this.expect(windows.length)
    return Promise.all(
      windows.map(async (window, k) => ({
        window,
        output: await this.xrate(spec(sliceColumns(alignment, window.start, window.end), k)),
      })),
    )
  }
}
