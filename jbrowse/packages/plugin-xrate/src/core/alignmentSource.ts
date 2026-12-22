// Where an alignment comes from.
//
// The analyses take a reference-anchored multiple alignment and, where there
// is one, a tree. An AlignmentSource produces one for a region: from a file,
// from a MAF track, or by aligning sequences in the browser. Stockholm and
// aligned FASTA are the interchange formats, so a source can be anything that
// writes them, in the browser or on a server.

import type { Alignment, Reference } from './alignment'
import type { GenomeRegion } from './run'

// A sequence offered to a source, by name.
export interface NamedSequence {
  name: string
  // unaligned residues, no gaps
  sequence: string
}

export interface AlignmentRequest {
  // The region the view is showing. A source may align only this much, or
  // align whole sequences and cut this out of them.
  region: GenomeRegion
  // The reference the result must be anchored on: the region's own sequence.
  reference: NamedSequence
  // The sequences to align to it.
  sequences: NamedSequence[]
  // The genome annotation for the reference, GFF3, when the view has one.
  // A source that understands coding sequence uses it to place indels on
  // codon boundaries by preference.
  annotations?: string
  // Abandon the work when this aborts.
  signal?: AbortSignal
}

// What a source did, for the cache key and the track metadata. Two requests
// with the same `key` must have produced the same alignment, so everything
// that changes the result belongs in it.
export interface Provenance {
  sourceId: string
  // Human-readable, for the track description.
  description: string
  key: string
}

export interface AlignmentResult {
  alignment: Alignment
  reference: Reference
  provenance: Provenance
  // Sequences the source would not align, and why. A source reports these
  // rather than failing, so one unalignable sequence does not lose the rest.
  rejected?: { name: string; reason: string }[]
  // Anything the user should know about sequences that were aligned.
  warnings?: { name: string; reason: string }[]
}

export interface AlignmentSource {
  // Stable; it goes in the cache key.
  readonly id: string
  // Shown in the menu.
  readonly name: string
  // Why someone would pick this one.
  readonly description: string
  // Whether this source can answer for the request at all, which is how a
  // source that needs an annotation, or that only knows one organism, declines
  // without erroring.
  accepts?(request: AlignmentRequest): boolean
  align(request: AlignmentRequest): Promise<AlignmentResult>
}

const sources = new Map<string, AlignmentSource>()

// Registered at plugin install; later registrations of the same id replace
// earlier ones, so a plugin can substitute a source.
export function registerAlignmentSource(source: AlignmentSource) {
  sources.set(source.id, source)
}

export function alignmentSources(): AlignmentSource[] {
  return [...sources.values()]
}

export function alignmentSource(id: string) {
  return sources.get(id)
}

// Those that will answer for this request.
export function sourcesFor(request: AlignmentRequest) {
  return alignmentSources().filter(source => source.accepts?.(request) ?? true)
}
