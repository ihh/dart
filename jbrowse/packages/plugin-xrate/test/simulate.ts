// Shared by the tests that check an analysis against a known answer: simulate
// an alignment from the analysis's own grammar with parameters the test
// chooses, run the analysis on it with its annotation rows removed, and
// measure how much of the truth comes back. This is what
// tests/tools/validate-analysis.pl does for the native program; the numbers
// here are the same kind, on smaller alignments, and they run with the
// WebAssembly build through the plugin's own code.
import fs from 'node:fs'
import path from 'node:path'
import { pathToFileURL } from 'node:url'

import { parseAlignment, toStockholm } from '../src/core/alignment'
import { parseRowName, parseStockholm } from '../src/core/annotations'
import { setDefine } from '../src/core/xrateOutput'
import { XrateRunner } from '../src/xrate/xrate-runner.js'

import type { Alignment, Reference } from '../src/core/alignment'
import type { Executor } from '../src/core/run'
import type { XrateJob, XrateResult } from '../src/core/xrateOutput'

export const repo = path.resolve(__dirname, '../../../..')
export const read = (file: string) => fs.readFileSync(path.join(repo, file), 'utf8')

export function xrateRunner() {
  return new XrateRunner({
    moduleUrl: pathToFileURL(path.join(repo, 'bin/xrate-web.mjs')).href,
    wasmBinary: fs.readFileSync(path.join(repo, 'bin/xrate-web.wasm')),
  })
}

/** An executor that records the jobs it was given, and their command lines. */
export function recordingExecutor(runner: { run: (job: XrateJob) => Promise<XrateResult> }) {
  const jobs: string[][] = []
  const runs: XrateJob[] = []
  const run: Executor = (job) => {
    jobs.push(job.args)
    runs.push(job)
    return runner.run(job)
  }
  return { run, jobs, runs }
}

/** The number of alignment columns in a job's Stockholm input. */
export function jobColumns(job: XrateJob) {
  const text = String(job.files['alignment.stk'] ?? '')
  const widths = new Set(
    text
      .split('\n')
      .filter((line) => line.trim() && !line.startsWith('#') && line !== '//')
      .map((line) => (line.split(/\s+/)[1] ?? '').length),
  )
  if (widths.size !== 1) throw new Error(`the job's rows are not all the same width: ${[...widths].join(', ')}`)
  return [...widths][0]!
}

/** Sets a parameter's value in a grammar, as validate-analysis.pl does. */
export function setParam(grammarText: string, name: string, value: number) {
  const pattern = new RegExp(`\\(${name.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}\\s+[\\d.eE+-]+\\)`)
  if (!pattern.test(grammarText)) throw new Error(`The grammar has no parameter (${name} ...)`)
  return grammarText.replace(pattern, `(${name} ${value})`)
}

export function setDefines(grammarText: string, defines: Record<string, string | number>) {
  return Object.entries(defines).reduce((text, [name, value]) => setDefine(text, name, value), grammarText)
}

export function setParams(grammarText: string, parameters: Record<string, number>) {
  return Object.entries(parameters).reduce((text, [name, value]) => setParam(text, name, value), grammarText)
}

export interface Simulation {
  // the alignment as the analysis sees it: no annotation rows
  alignment: Alignment
  reference: Reference
  // the #=GC rows xrate wrote beside the simulated alignment: the truth
  truth: Record<string, string>
}

/**
 * Simulates an alignment from a grammar with xrate's --simulate, and splits
 * what came back into the alignment and the truth. `expand` first expands the
 * grammar's macros (codon grammars need it, because their rates are built by
 * Scheme and the simulation needs the frequencies set in the expanded form).
 */
export async function simulate(
  runner: { run: (job: XrateJob) => Promise<XrateResult> },
  options: { grammar: string; tree: string; columns: number; seed?: number; expand?: (expanded: string) => string },
): Promise<Simulation> {
  let grammar = options.grammar
  if (options.expand) {
    const expansion = await runner.run({
      args: ['-g', 'grammar.eg', '-x', 'expanded.eg', '-noa'],
      files: { 'grammar.eg': grammar },
    })
    if (expansion.exitCode !== 0) throw new Error(`xrate could not expand the grammar: ${expansion.stderr.slice(-400)}`)
    grammar = options.expand(String(expansion.files['expanded.eg']))
  }
  const result = await runner.run({
    args: [
      '-g', 'grammar.eg',
      '-sim', 'tree.nh',
      '-rndseed', String(options.seed ?? 1),
      '-simmin', String(options.columns),
      '-simmax', String(options.columns),
    ],
    files: { 'grammar.eg': grammar, 'tree.nh': read(options.tree) },
  })
  if (result.exitCode !== 0) throw new Error(`xrate could not simulate an alignment: ${result.stderr.slice(-400)}`)
  const [simulated] = parseStockholm(result.stdout)
  if (!simulated) throw new Error('xrate simulated no alignment')
  const truth = Object.fromEntries(simulated.columnAnnotations)
  // the alignment without the truth, and with a reference row the plugin can
  // place on a genome: the first row, named NAME/1-LENGTH
  const names = [...simulated.rows.keys()]
  const rows = [...simulated.rows.values()]
  const residues = [...rows[0]!].filter((c) => /[a-z]/i.test(c)).length
  const row = `${names[0]}/1-${residues}`
  // the tree's leaf is renamed too: xrate matches rows to the tree by name,
  // exactly as written, and a row the tree does not name changes the fit
  const tree = simulated.fileAnnotations
    .get('NH')
    ?.replace(/\s+/g, '')
    .replace(new RegExp(`(^|[(,])${names[0]!.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}(?=[:,)])`), `$1${row}`)
  const alignment = parseAlignment(toStockholm({ names: [row, ...names.slice(1)], rows, tree }))
  return { alignment, reference: { row, ...parseRowName(row)! }, truth }
}

/** The fraction of positions where two label strings agree, after grouping. */
export function accuracy(truth: string, called: string, group: (label: string) => string = (x) => x) {
  const n = Math.min(truth.length, called.length)
  let right = 0
  for (let i = 0; i < n; i++) if (group(truth[i]!) === group(called[i]!)) right++
  return n ? right / n : 0
}

/** Every third character: the per-codon labels of a codon grammar's row. */
export function perCodon(row: string) {
  let out = ''
  for (let i = 0; i < row.length; i += 3) out += row[i]
  return out
}

/**
 * The area under the ROC curve of a score for a binary truth, by the
 * rank-sum identity: how often a positive scores above a negative.
 */
export function auc(scores: (number | null)[], positive: boolean[]) {
  const usable = scores.flatMap((score, i) => (score === null || !Number.isFinite(score) ? [] : [{ score, positive: positive[i]! }]))
  const positives = usable.filter((x) => x.positive).length
  const negatives = usable.length - positives
  if (!positives || !negatives) return Number.NaN
  const order = [...usable].sort((a, b) => a.score - b.score)
  // average the ranks of ties, so that a constant score gives 0.5
  const ranks = new Array<number>(order.length)
  for (let i = 0; i < order.length; ) {
    let j = i
    while (j + 1 < order.length && order[j + 1]!.score === order[i]!.score) j++
    const rank = (i + j) / 2 + 1
    for (let k = i; k <= j; k++) ranks[k] = rank
    i = j + 1
  }
  const sum = order.reduce((total, x, i) => (x.positive ? total + ranks[i]! : total), 0)
  return (sum - (positives * (positives + 1)) / 2) / (positives * negatives)
}

/** The mean of the values at the positions whose truth label is `label`. */
export function meanWhere(values: (number | null)[], truth: string, label: (character: string) => boolean) {
  let total = 0
  let n = 0
  for (let i = 0; i < Math.min(values.length, truth.length); i++) {
    const value = values[i]
    if (value !== null && Number.isFinite(value) && label(truth[i]!)) {
      total += value
      n++
    }
  }
  return n ? total / n : Number.NaN
}

export const spearmanish = (x: number[], y: number[]) => {
  const n = Math.min(x.length, y.length)
  const mean = (v: number[]) => v.slice(0, n).reduce((a, b) => a + b, 0) / n
  const mx = mean(x)
  const my = mean(y)
  let sxy = 0
  let sxx = 0
  let syy = 0
  for (let i = 0; i < n; i++) {
    sxy += (x[i]! - mx) * (y[i]! - my)
    sxx += (x[i]! - mx) ** 2
    syy += (y[i]! - my) ** 2
  }
  return sxx && syy ? sxy / Math.sqrt(sxx * syy) : Number.NaN
}
