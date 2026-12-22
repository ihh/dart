// Reading what one run of xrate wrote: the annotated alignment on standard
// output (#=GC rows, #=GF scores and tree, GFF lines), wiggle and GFF files,
// and a trained grammar's parameters.

import { type GffRecord, parseGff, parseStockholm, parseWiggle } from './annotations'

export interface XrateResult {
  exitCode: number
  stdout: string
  stderr: string
  files: Record<string, string | Uint8Array>
  elapsedMs: number
  // answered from the result cache rather than run
  cached?: boolean
}

export interface XrateJob {
  args: string[]
  files: Record<string, string>
  // false: never answer this job from the result cache (for runs that are
  // not deterministic)
  cache?: boolean
}

// The parts of a run's output that analyses use, all in the alignment's
// columns (0-based, unless a field says otherwise).
export interface RunOutput {
  // #=GC rows, one character per column, by tag
  rows: Record<string, string>
  // wiggle tracks, one value per column, by track name
  wiggles: Record<string, number[]>
  // GFF records (1-based, inclusive columns, as xrate writes them), from the
  // -gff file or, failing that, #=GF GFF lines
  gff: GffRecord[]
  // log-likelihoods in bits, by #=GF tag (SC_sum_GRAMMAR, SC_max_GRAMMAR)
  scores: Record<string, number>
  // the tree xrate used (as given, or estimated)
  tree?: string
  // every #=GF line, by tag (repeated tags joined with newlines)
  fileAnnotations: Record<string, string>
  // the files the run wrote, as text
  files: Record<string, string>
  stdout: string
  stderr: string
}

export function text(content: string | Uint8Array | undefined) {
  if (content === undefined) return ''
  return typeof content === 'string' ? content : new TextDecoder().decode(content)
}

export function xrateError(result: XrateResult) {
  // xrate's error message starts with a line containing ERROR, and may
  // continue on the following lines
  const lines = result.stderr.split('\n').filter((line) => line.trim())
  const first = lines.findIndex((line) => /\berror\b/i.test(line))
  const detail = (first >= 0 ? lines.slice(first, first + 5) : lines.slice(-3)).join('\n')
  return new Error(`xrate failed (exit status ${result.exitCode}): ${detail}`)
}

// #=GF lines with their line structure kept (parseStockholm joins repeated
// tags with spaces, which loses the lines of #=GF WIG and #=GF GFF).
function fileAnnotationLines(stockholm: string) {
  const lines: Record<string, string[]> = {}
  for (const line of stockholm.split(/\r?\n/)) {
    const match = /^#=GF\s+(\S+)\s?(.*)$/.exec(line)
    if (match) (lines[match[1]!] ??= []).push(match[2]!.trim())
    if (line.startsWith('//')) break // the first alignment only
  }
  return lines
}

export function parseRun(result: XrateResult, files: { wiggle?: string; gff?: string } = {}): RunOutput {
  if (result.exitCode !== 0) throw xrateError(result)
  const [alignment] = parseStockholm(result.stdout)
  const gfLines = fileAnnotationLines(result.stdout)
  const scores: Record<string, number> = {}
  for (const [tag, values] of Object.entries(gfLines)) {
    if (tag.startsWith('SC_')) scores[tag] = Number.parseFloat(values[0]!)
  }
  const wiggleText = files.wiggle ? text(result.files[files.wiggle]) : (gfLines.WIG ?? []).join('\n')
  const wiggles: Record<string, number[]> = {}
  parseWiggle(wiggleText).forEach((track, i) => {
    wiggles[track.name || `wiggle${i + 1}`] = track.values
  })
  const gffText = files.gff ? text(result.files[files.gff]) : (gfLines.GFF ?? []).join('\n')
  const textFiles: Record<string, string> = {}
  for (const [name, content] of Object.entries(result.files)) textFiles[name] = text(content)
  return {
    rows: Object.fromEntries(alignment?.columnAnnotations ?? []),
    wiggles,
    gff: parseGff(gffText),
    scores,
    tree: gfLines.NH?.join('').replace(/\s+/g, ''),
    fileAnnotations: Object.fromEntries(Object.entries(gfLines).map(([tag, values]) => [tag, values.join('\n')])),
    files: textFiles,
    stdout: result.stdout,
    stderr: result.stderr,
  }
}

// The log-likelihood of a run, in bits: the Inside score (SC_sum_...) if
// there is one, else the CYK score (SC_max_...).
export function logLikelihood(output: RunOutput) {
  const tags = Object.keys(output.scores)
  const tag = tags.find((t) => t.startsWith('SC_sum_')) ?? tags.find((t) => t.startsWith('SC_max_'))
  return tag === undefined ? undefined : output.scores[tag]
}

// A minimal S-expression reader, enough for xrate's grammar files: lists,
// atoms, "strings" and ; comments.
export type SExpr = string | SExpr[]

export function parseSExprs(source: string): SExpr[] {
  const tokens = source.match(/"(?:[^"\\]|\\.)*"|;[^\n]*|[()]|[^\s()";]+/g) ?? []
  const stack: SExpr[][] = [[]]
  for (const token of tokens) {
    if (token.startsWith(';')) continue
    if (token === '(') {
      stack.push([])
    } else if (token === ')') {
      if (stack.length === 1) throw new Error('Unbalanced parentheses in grammar')
      const list = stack.pop()!
      stack[stack.length - 1]!.push(list)
    } else {
      stack[stack.length - 1]!.push(token)
    }
  }
  if (stack.length !== 1) throw new Error('Unbalanced parentheses in grammar')
  return stack[0]!
}

// The parameters of a (trained) grammar: probability parameters from pgroup
// blocks and rate parameters from rate blocks, by name. Constant versions
// (const, const-pgroup, const-rate) are included; the pseudocounts and
// expected counts a trained grammar also carries are not, because they are
// not the parameter's value (and are written (kappa 0 0.0001), with two
// numbers, which is why only pairs count).
export function grammarParameters(grammarText: string): Record<string, number> {
  const parameters: Record<string, number> = {}
  const visit = (expr: SExpr) => {
    if (!Array.isArray(expr)) return
    const head = expr[0]
    if (head === 'pgroup' || head === 'const-pgroup' || head === 'const' || head === 'params') {
      for (const group of expr.slice(1)) {
        if (Array.isArray(group)) {
          // a group of pairs, or (with the obsolete spellings) a bare pair
          if (!addEntry(group)) for (const entry of group) addEntry(entry)
        }
      }
    } else if (head === 'rate' || head === 'const-rate') {
      for (const entry of expr.slice(1)) addEntry(entry)
    } else {
      expr.forEach(visit)
    }
  }
  const addEntry = (entry: SExpr) => {
    if (!Array.isArray(entry) || entry.length !== 2 || typeof entry[0] !== 'string' || typeof entry[1] !== 'string') return false
    const value = Number(entry[1])
    if (Number.isNaN(value)) return false
    parameters[entry[0]] = value
    return true
  }
  parseSExprs(grammarText).forEach(visit)
  return parameters
}

// Replaces the value of a macro defined with (&define NAME VALUE) in a
// grammar, so that an analysis can set, e.g., the number of rate classes.
export function setDefine(grammarText: string, name: string, value: string | number) {
  const pattern = new RegExp(`\\(&define\\s+${name.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}\\s+[^()\\s]+\\s*\\)`)
  if (!pattern.test(grammarText)) throw new Error(`The grammar has no (&define ${name} ...)`)
  return grammarText.replace(pattern, `(&define ${name} ${value})`)
}
