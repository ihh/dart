// What a feature says about its structure: the structure itself, its
// sequence, pair probabilities and RNAcentral identifier, read from the
// feature's attributes. Pure functions on serialized features (plain
// objects), so they can be tested without JBrowse.

import { parseStructure, structureFromPairs } from './notation'
import { hasGaps, toRna } from './sequence'

import type { Pair, Structure } from './notation'

export const DEFAULT_STRUCTURE_ATTRIBUTES = ['structure', 'secondary_structure', 'dot_bracket', 'ss', 'SS_cons']
export const SEQUENCE_ATTRIBUTES = ['sequence', 'seq']
export const PROBABILITY_ATTRIBUTES = ['pair_probabilities', 'pair_probability', 'pairprob']
const URS_ATTRIBUTES = ['name', 'id', 'dbxref', 'db_xref', 'rnacentral', 'urs', 'alias']
const URS = /URS[0-9A-F]{10}(?:_\d+)?/i
const GAP = /[-.~_]/

export type FeatureLike = Record<string, unknown>

/**
 * An attribute's value as text, numbers as strings. GFF3 readers split values
 * at commas (which WUSS structures and probability lists contain), so
 * several values are joined again with commas.
 */
function text(value: unknown): string | undefined {
  if (Array.isArray(value)) {
    const parts = value.map(text).filter((v): v is string => v !== undefined)
    return parts.length ? parts.join(',') : undefined
  }
  if (typeof value === 'string') {
    return value
  }
  return typeof value === 'number' ? String(value) : undefined
}

/**
 * The first of the named attributes that the feature has (names compared
 * ignoring case); `split` if its value came as several values.
 */
export function findAttribute(
  feature: FeatureLike,
  names: string[],
): { name: string; value: string; split?: boolean } | undefined {
  const keys = Object.keys(feature)
  for (const wanted of names) {
    const lower = wanted.toLowerCase()
    const key = keys.find((k) => k.toLowerCase() === lower)
    const raw = key === undefined ? undefined : feature[key]
    const value = text(raw)?.trim()
    if (key !== undefined && value) {
      return Array.isArray(raw) && raw.length > 1 ? { name: key, value, split: true } : { name: key, value }
    }
  }
  return undefined
}

export function structureAttribute(feature: FeatureLike, names = DEFAULT_STRUCTURE_ATTRIBUTES) {
  return findAttribute(feature, names)
}

/** Comma- (or space-) separated numbers. */
export function parseProbabilities(value: string): number[] | undefined {
  const values = value
    .split(/[\s,]+/)
    .filter(Boolean)
    .map(Number)
  return values.length && values.every((v) => Number.isFinite(v)) ? values : undefined
}

/** An RNAcentral identifier (URS...) in the feature's name, ID, Dbxref or similar attributes. */
export function findUrs(feature: FeatureLike): string | undefined {
  for (const [key, value] of Object.entries(feature)) {
    if (!URS_ATTRIBUTES.includes(key.toLowerCase())) {
      continue
    }
    for (const v of Array.isArray(value) ? value : [value]) {
      const m = typeof v === 'string' ? URS.exec(v) : null
      if (m) {
        return m[0].toUpperCase()
      }
    }
  }
  return undefined
}

/** Everything needed to draw a structure, as stored in a view or read from a feature. */
export interface StructureSource {
  name?: string
  structure: string
  /** the sequence, if known: any case, DNA or RNA, possibly with gaps aligned to the structure */
  sequence?: string
  probabilities?: number[]
  urs?: string
  /** where the structure is in the genome */
  location?: GenomeLocation
  /**
   * the structure came as several comma-separated values (as GFF3 readers
   * split them), so repeated commas in it may have been lost
   */
  splitAtCommas?: boolean
}

export interface GenomeLocation {
  assemblyName?: string
  refName: string
  /** 0-based, half-open, as in JBrowse features */
  start: number
  end: number
  strand: 1 | -1
}

/** What a feature carries, apart from a sequence taken from the genome. */
export function sourceFromFeature(
  feature: FeatureLike,
  structureNames = DEFAULT_STRUCTURE_ATTRIBUTES,
  assemblyName?: string,
): StructureSource | undefined {
  const structure = structureAttribute(feature, structureNames)
  if (!structure) {
    return undefined
  }
  const probabilities = findAttribute(feature, PROBABILITY_ATTRIBUTES)
  const name = text(feature.name) ?? text(feature.id) ?? text(feature.Name) ?? text(feature.ID)
  const start = feature.start
  const end = feature.end
  const refName = feature.refName
  return {
    name,
    structure: structure.value,
    sequence: findAttribute(feature, SEQUENCE_ATTRIBUTES)?.value,
    probabilities: probabilities ? parseProbabilities(probabilities.value) : undefined,
    urs: findUrs(feature),
    ...(structure.split ? { splitAtCommas: true } : {}),
    location:
      typeof start === 'number' && typeof end === 'number' && typeof refName === 'string'
        ? { assemblyName, refName, start, end, strand: feature.strand === -1 ? -1 : 1 }
        : undefined,
  }
}

const SPLIT_HINT =
  'The structure was read as several comma-separated values, which loses repeated commas: in a GFF3 file, write each comma in it as %2C.'

/** A structure ready to draw. */
export interface PreparedStructure {
  structure: Structure
  /** RNA letters, one per position, or undefined if the sequence is unknown or does not fit */
  sequence?: string
  probabilities?: number[]
  /** genome coordinate (1-based) of the structure's first base, and the direction of numbering */
  genome?: { refName: string; first: number; strand: 1 | -1 }
  warnings: string[]
}

/**
 * Parse the structure and check the sequence and probabilities against it.
 * A sequence aligned to the structure (with gaps, the same length) is
 * ungapped, dropping the pairs that involve gaps. Length mismatches are
 * warnings: the structure is drawn without letters.
 */
export function prepareStructure(source: StructureSource): PreparedStructure {
  let structure = parseStructure(source.structure)
  const warnings: string[] = []
  let sequence = source.sequence?.replace(/\s+/g, '')
  let probabilities = source.probabilities
  if (sequence && hasGaps(sequence) && sequence.length === structure.length) {
    const aligned = sequence
    const { structure: ungapped, dropped } = ungap(structure, aligned)
    structure = ungapped
    sequence = aligned.replace(/[-.~_]/g, '')
    if (probabilities?.length === aligned.length) {
      probabilities = probabilities.filter((_, k) => !GAP.test(aligned[k]!))
    }
    if (dropped) {
      warnings.push(`${dropped} base pair${dropped > 1 ? 's' : ''} with a gap in the sequence ${dropped > 1 ? 'are' : 'is'} not shown.`)
    }
  }
  if (sequence !== undefined && sequence.length !== structure.length) {
    warnings.push(
      `The structure has ${structure.length} positions but the sequence has ${sequence.length} bases, so bases are not labelled.` +
        (source.splitAtCommas ? ` ${SPLIT_HINT}` : ''),
    )
    sequence = undefined
  }
  if (probabilities && probabilities.length !== structure.length) {
    warnings.push(
      `There are ${probabilities.length} pair probabilities for ${structure.length} positions; they are not shown.`,
    )
    probabilities = undefined
  }
  const loc = source.location
  return {
    structure,
    sequence: sequence === undefined ? undefined : toRna(sequence),
    probabilities,
    genome: loc
      ? { refName: loc.refName, strand: loc.strand, first: loc.strand === -1 ? loc.end : loc.start + 1 }
      : undefined,
    warnings,
  }
}

/** Remove the columns where the sequence has gaps, and the pairs that involve them. */
function ungap(structure: Structure, sequence: string): { structure: Structure; dropped: number } {
  const newIndex: number[] = []
  let kept = 0
  for (const c of sequence) {
    newIndex.push(GAP.test(c) ? -1 : kept++)
  }
  // removing columns keeps nested pairs nested, and crossing pairs crossing
  let dropped = 0
  const keep = (pairs: Pair[]) =>
    pairs.flatMap(({ i, j }) => {
      const a = newIndex[i]!
      const b = newIndex[j]!
      if (a < 0 || b < 0) {
        dropped++
        return []
      }
      return [{ i: a, j: b }]
    })
  const pseudoknots = keep(structure.pseudoknots)
  const pk = new Set(structure.pseudoknots.map(({ i }) => i))
  const nested = keep(structure.pairs.filter(({ i }) => !pk.has(i)))
  return { structure: structureFromPairs(kept, nested, pseudoknots, structure.notation), dropped }
}
