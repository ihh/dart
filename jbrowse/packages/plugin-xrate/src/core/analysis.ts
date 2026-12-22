// The Analysis interface: what an analysis module (src/analyses/) gives the
// shared view and runner. The parameters are declarative, so the view can
// draw the form; the run itself is a function, because analyses differ in
// their steps (train then annotate, compare two fits, run in windows).

import { type Alignment, type Reference, alignmentProblems, referenceIndex, toStockholm } from './alignment'
import { type AnalysisContext, AnalysisRun } from './run'

import type { AnalysisResult } from './results'

export type ParamValue = number | boolean | string
export type Params = Record<string, ParamValue>

export type ParamSpec = {
  key: string
  label: string
  help?: string
} & (
  | { kind: 'number'; default: number; min?: number; max?: number; step?: number }
  | { kind: 'integer'; default: number; min?: number; max?: number }
  | { kind: 'boolean'; default: boolean }
  | { kind: 'choice'; default: string; choices: { value: string; label: string }[] }
  // a grammar's text: the view offers the library (core/grammarLibrary.ts),
  // a file to open, and the text itself to edit
  | { kind: 'grammar'; default: string }
)

export interface AnalysisInput {
  alignment: Alignment
  reference: Reference
}

export interface Analysis {
  id: string
  name: string
  // one or two sentences for the view: what the analysis finds, and how
  description: string
  // what the alignment must contain
  // which residues the analysis expects, so that an alignment of the wrong
  // kind is caught before xrate is run. 'any' is for an analysis that takes
  // the alphabet from the grammar it is given.
  alphabet: 'dna' | 'rna' | 'protein' | 'any'
  params: ParamSpec[]
  // problems that prevent running, e.g. "the alignment is not in frame"
  validate?(input: AnalysisInput, params: Params): string[]
  run(run: AnalysisRun, input: AnalysisInput, params: Params): Promise<AnalysisResult>
}

export function defaultParams(analysis: Analysis): Params {
  return Object.fromEntries(analysis.params.map((p) => [p.key, p.default]))
}

// Parameters as given (e.g. from a saved session), checked against the
// analysis's specification, with defaults for any missing.
export function resolveParams(analysis: Analysis, given: Partial<Params> = {}): Params {
  const params = defaultParams(analysis)
  for (const spec of analysis.params) {
    const value = given[spec.key]
    if (value === undefined) continue
    if (spec.kind === 'boolean') params[spec.key] = Boolean(value)
    else if (spec.kind === 'grammar') {
      if (typeof value !== 'string' || !value.trim()) throw new Error(`${spec.label} is empty`)
      params[spec.key] = value
    } else if (spec.kind === 'choice') {
      if (!spec.choices.some((c) => c.value === value)) throw new Error(`${spec.label}: "${value}" is not one of the choices`)
      params[spec.key] = String(value)
    } else {
      const number = Number(value)
      if (!Number.isFinite(number)) throw new Error(`${spec.label} must be a number`)
      if (spec.kind === 'integer' && !Number.isInteger(number)) throw new Error(`${spec.label} must be a whole number`)
      if (spec.min !== undefined && number < spec.min) throw new Error(`${spec.label} must be at least ${spec.min}`)
      if (spec.max !== undefined && number > spec.max) throw new Error(`${spec.label} must be at most ${spec.max}`)
      params[spec.key] = number
    }
  }
  return params
}

const ALPHABETS = { dna: 'ACGTUN', rna: 'ACGUTN', protein: 'ACDEFGHIKLMNPQRSTVWYXBZJUO' }

// Checks that the alignment looks like the analysis's alphabet (most
// residues are nucleotides, for a nucleotide analysis).
export function alphabetProblems(analysis: Analysis, alignment: Alignment): string[] {
  if (analysis.alphabet === 'protein' || analysis.alphabet === 'any') return []
  let residues = 0
  let nucleotides = 0
  for (const row of alignment.rows) {
    for (const ch of row.toUpperCase()) {
      if (/[A-Z]/.test(ch)) {
        residues++
        if (ALPHABETS[analysis.alphabet].includes(ch)) nucleotides++
      }
    }
  }
  return residues && nucleotides / residues < 0.9 ? [`${analysis.name} needs a nucleotide alignment; this one looks like protein`] : []
}

// Runs an analysis: checks its input and parameters, runs it, and adds the
// alignment (with the tree used) to the files that reproduce it.
export async function runAnalysis(
  analysis: Analysis,
  input: AnalysisInput,
  given: Partial<Params>,
  context: AnalysisContext,
): Promise<AnalysisResult> {
  const params = resolveParams(analysis, given)
  const problems = [...alignmentProblems(input.alignment), ...alphabetProblems(analysis, input.alignment), ...(analysis.validate?.(input, params) ?? [])]
  referenceIndex(input.alignment, input.reference) // throws if the reference row is missing
  if (problems.length) throw new Error(problems.join('; '))
  const run = new AnalysisRun(context)
  const result = await analysis.run(run, input, params)
  const alignment = { ...input.alignment, tree: input.alignment.tree ?? run.estimatedTree }
  return { ...result, files: { 'alignment.stk': toStockholm(alignment), ...result.files } }
}
