// Running xrate for an annotation track, and turning its output into
// features on the reference genome.

import {
  type GenomeFeature,
  type ReferenceMapping,
  columnAnnotationFeatures,
  columnPositions,
  gffFeatures,
  parseAnnotationChoice,
  parseGff,
  parseRowName,
  parseStockholm,
  parseWiggle,
  wiggleFeatures,
} from './core/annotations'
import { xrateBaseUrl } from './xrateBase'

export interface XrateResult {
  exitCode: number
  stdout: string
  stderr: string
  files: Record<string, string | Uint8Array>
  elapsedMs: number
}

export interface XrateTrackSettings {
  // the alignment (Stockholm) and the model: a grammar, or else a preset
  alignment: string
  grammar?: string
  preset?: string
  // other command-line arguments
  args?: string[]
  // what to show: see parseAnnotationChoice in annotations.ts
  annotation: string
  // the reference row (default: the first row) and where it lies in the
  // genome (default: from a NAME/START-END row name)
  referenceRow?: string
  refName?: string
  start?: number
  reverse?: boolean
}

const ALIGNMENT_FILE = 'alignment.stk'
const GRAMMAR_FILE = 'grammar.eg'
const WIGGLE_FILE = 'annotation.wig'
const GFF_FILE = 'annotation.gff'

// The xrate command line and input files for a track.
export function xrateJob(settings: XrateTrackSettings) {
  const files: Record<string, string> = { [ALIGNMENT_FILE]: settings.alignment }
  const args: string[] = []
  if (settings.grammar?.trim()) {
    files[GRAMMAR_FILE] = settings.grammar
    args.push('-g', GRAMMAR_FILE)
  } else {
    args.push('-p', settings.preset || 'rev')
  }
  args.push(...(settings.args ?? []))
  const { kind } = parseAnnotationChoice(settings.annotation)
  if (kind === 'wiggle') args.push('-wig', WIGGLE_FILE)
  if (kind === 'gff') args.push('-gff', GFF_FILE)
  args.push(ALIGNMENT_FILE)
  return { args, files }
}

// Where the reference row lies in the genome.
export function referenceMapping(settings: XrateTrackSettings): { row: string; sequence: string; mapping: ReferenceMapping } {
  const [alignment] = parseStockholm(settings.alignment)
  if (!alignment || alignment.rows.size === 0) throw new Error('The alignment has no sequences (is it in Stockholm format?)')
  const row = settings.referenceRow || alignment.rows.keys().next().value!
  const sequence = alignment.rows.get(row)
  if (sequence === undefined) {
    throw new Error(`The alignment has no row called "${row}" (it has ${[...alignment.rows.keys()].join(', ')})`)
  }
  const fromName = parseRowName(row)
  const refName = settings.refName || fromName?.refName
  const start = settings.start || fromName?.start
  if (!refName || !start) {
    throw new Error(`Say where the reference row "${row}" is in the genome (refName and start), or name it NAME/START-END`)
  }
  const reverse = settings.refName || settings.start ? Boolean(settings.reverse) : Boolean(fromName?.reverse)
  return { row, sequence, mapping: { refName, start, reverse } }
}

export function xrateError(result: XrateResult) {
  // xrate's error message starts with a line containing ERROR, and may
  // continue on the following lines
  const lines = result.stderr.split('\n').filter((line) => line.trim())
  const first = lines.findIndex((line) => /\berror\b/i.test(line))
  const detail = (first >= 0 ? lines.slice(first, first + 5) : lines.slice(-3)).join('\n')
  return new Error(`xrate failed (exit status ${result.exitCode}): ${detail}`)
}

// The features of a finished xrate run, on the reference genome.
export function trackFeatures(settings: XrateTrackSettings, result: XrateResult, idPrefix: string) {
  if (result.exitCode !== 0) throw xrateError(result)
  const { sequence, mapping } = referenceMapping(settings)
  const positions = columnPositions(sequence, mapping)
  const { kind, name } = parseAnnotationChoice(settings.annotation)
  let features: GenomeFeature[]
  if (kind === 'wiggle') {
    const tracks = parseWiggle(text(result.files[WIGGLE_FILE]))
    const track = name ? tracks.find((t) => t.name === name) : tracks[0]
    if (!track) {
      throw new Error(name
        ? `xrate wrote no wiggle track called "${name}" (it wrote ${tracks.map((t) => t.name).join(', ') || 'none'})`
        : 'xrate wrote no wiggle track: the grammar must define one')
    }
    features = wiggleFeatures(track.values, positions, mapping.refName, idPrefix, track.name || 'wiggle')
  } else if (kind === 'gc') {
    const [annotated] = parseStockholm(result.stdout)
    const line = annotated?.columnAnnotations.get(name)
    if (line === undefined) {
      const tags = annotated ? [...annotated.columnAnnotations.keys()] : []
      throw new Error(`xrate wrote no #=GC ${name} line (it wrote ${tags.join(', ') || 'none'})`)
    }
    features = columnAnnotationFeatures(line, positions, mapping.refName, name, idPrefix, mapping.reverse)
  } else {
    const records = parseGff(text(result.files[GFF_FILE]))
    features = gffFeatures(name ? records.filter((r) => r.type === name) : records, positions, mapping.refName,
                           idPrefix, mapping.reverse)
  }
  return { refName: mapping.refName, features }
}

function text(content: string | Uint8Array | undefined) {
  if (content === undefined) return ''
  return typeof content === 'string' ? content : new TextDecoder().decode(content)
}

// Runs xrate in the current thread (in a worker, e.g. JBrowse's RPC worker).
let runner: Promise<{ run: (job: { args: string[]; files: Record<string, string> }) => Promise<XrateResult> }> | undefined

export function runXrateHere(job: { args: string[]; files: Record<string, string> }): Promise<XrateResult> {
  if (!runner) {
    runner = import('./xrate/xrate-runner.js').then(({ XrateRunner }) => {
      const base = xrateBaseUrl()
      return new XrateRunner({ moduleUrl: `${base}xrate-web.mjs`, wasmUrl: `${base}xrate-web.wasm` })
    })
    runner.catch(() => { runner = undefined })
  }
  return runner.then((r) => r.run(job))
}
