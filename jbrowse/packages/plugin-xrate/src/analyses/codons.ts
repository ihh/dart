// Getting an alignment into frame for the codon grammars.
//
// A codon grammar reads the alignment three columns at a time, so it needs a
// multiple of three columns starting at the first position of a codon, and
// stop codons are not states of the chain: a stop codon in a sequence makes
// the likelihood (nearly) zero, so stop codons are replaced with gaps, which
// the chain reads as missing data.

import { type Alignment, type Reference, columns, referenceResidues } from '../core/alignment'

const GAPS = '-._'
const STOPS = new Set(['taa', 'tag', 'tga'])

const base = (character: string) => (character === 'u' || character === 'U' ? 't' : character.toLowerCase())

/** The codon at columns 3k..3k+2 of a row, in lower case, or '' if it has a gap. */
export function codonAt(row: string, codon: number) {
  let triplet = ''
  for (let offset = 0; offset < 3; offset++) {
    const character = row[codon * 3 + offset]
    if (character === undefined || GAPS.includes(character)) return ''
    triplet += base(character)
  }
  return triplet
}

export const isStop = (codon: string) => STOPS.has(codon)

export interface InFrame {
  alignment: Alignment
  reference: Reference
  // columns dropped from the start and the end to get into frame
  trimmedStart: number
  trimmedEnd: number
  // codons replaced with gaps because they were stop codons, by row name
  stops: Record<string, number>
  // codons that are part gap and part residue: a sign that the alignment was
  // not made codon by codon. xrate reads these as missing data rather than
  // failing, so they are reported, not refused.
  partial: number
}

/**
 * Trims the alignment so that column `frame` is the first position of the
 * first codon and the length is a multiple of three, replaces stop codons
 * with gaps, and moves the reference's start over the columns dropped from
 * the front.
 */
export function inFrame(alignment: Alignment, reference: Reference, frame: number): InFrame {
  const length = columns(alignment)
  const trimmedStart = frame
  const kept = Math.max(0, Math.floor((length - trimmedStart) / 3) * 3)
  const trimmedEnd = length - trimmedStart - kept
  const dropped = referenceResidues(alignment, reference, 0, trimmedStart).length
  const stops: Record<string, number> = {}
  let partial = 0
  const rows = alignment.rows.map((row, index) => {
    const characters = [...row.slice(trimmedStart, trimmedStart + kept)]
    while (characters.length < kept) characters.push('-')
    let replaced = 0
    for (let codon = 0; codon < kept / 3; codon++) {
      const triplet = characters.slice(codon * 3, codon * 3 + 3)
      const gaps = triplet.filter((character) => GAPS.includes(character)).length
      if (gaps === 3) continue
      if (gaps) {
        partial++
        continue
      }
      if (isStop(triplet.map(base).join(''))) {
        for (let offset = 0; offset < 3; offset++) characters[codon * 3 + offset] = '-'
        replaced++
      }
    }
    if (replaced) stops[alignment.names[index]!] = replaced
    return characters.join('')
  })
  return {
    alignment: { ...alignment, rows },
    reference: {
      ...reference,
      start: reference.reverse ? reference.start - dropped : reference.start + dropped,
      // a spliced reference carries a position per column, so the columns
      // trimmed here come off it too
      ...(reference.positions ? { positions: reference.positions.slice(trimmedStart, trimmedStart + kept) } : {}),
    },
    trimmedStart,
    trimmedEnd,
    stops,
    partial,
  }
}

/**
 * What is wrong with this alignment as a coding sequence, given the frame the
 * user chose: the reference row's own stop codons, which say the frame or the
 * region is wrong (a stop at the end is a normal terminator and is allowed).
 */
export function frameProblems(alignment: Alignment, reference: Reference, frame: number): string[] {
  const problems: string[] = []
  const length = columns(alignment)
  const codons = Math.floor((length - frame) / 3)
  if (codons < 2) {
    problems.push(`A coding analysis needs at least 2 codons; this alignment has ${length} columns, which is ${codons} in frame ${frame}`)
    return problems
  }
  const index = alignment.names.indexOf(reference.row)
  const row = alignment.rows[index]?.slice(frame) ?? ''
  const internal = [...Array(codons).keys()].filter((codon) => codon < codons - 1 && isStop(codonAt(row, codon)))
  if (internal.length) {
    problems.push(
      `The reference row ${reference.row} has a stop codon at codon ${internal
        .slice(0, 5)
        .map((codon) => codon + 1)
        .join(', ')}${internal.length > 5 ? ` and ${internal.length - 5} more` : ''}, so the alignment is not a coding sequence in this frame. ` +
        'Choose another frame, or a region that is one coding sequence.',
    )
  }
  return problems
}

/** A sentence about what getting into frame did, for the run summary. */
export function frameSummary(frame: InFrame) {
  const notes: string[] = []
  if (frame.trimmedStart || frame.trimmedEnd) {
    notes.push(`${frame.trimmedStart} columns trimmed from the start and ${frame.trimmedEnd} from the end to get a whole number of codons`)
  }
  const stops = Object.entries(frame.stops)
  if (stops.length) {
    notes.push(
      `${stops.reduce((total, [, count]) => total + count, 0)} stop codons replaced with gaps (${stops
        .slice(0, 4)
        .map(([name, count]) => `${name} ${count}`)
        .join(', ')}${stops.length > 4 ? `, and ${stops.length - 4} more rows` : ''})`,
    )
  }
  if (frame.partial) {
    notes.push(
      `${frame.partial} codons are part gap and part residue, which means the alignment was not made codon by codon; xrate reads them as missing data`,
    )
  }
  return notes.join('; ')
}
