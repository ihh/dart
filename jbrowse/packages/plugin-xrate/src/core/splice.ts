// Splicing a coding sequence out of its introns.
//
// A codon analysis reads the alignment three columns at a time, which only
// means anything if consecutive columns are consecutive bases of the coding
// sequence. For a gene of one exon that is true of the alignment as it
// stands; for a spliced gene it is not, and an unspliced run reads intron
// columns as coding and loses the frame at every exon boundary.
//
// Given the CDS parts of one transcript, this gathers the columns those parts
// cover, in transcript order, and hands back an alignment the codon grammars
// can read along with the genome position of each of its columns. The results
// map back through those positions, and because a feature is broken wherever
// the positions stop being consecutive (core/annotations.ts), a result that
// spans an exon boundary comes out as one feature per exon.

import { type Alignment, type Reference, columns, referencePositions, reverseComplement } from './alignment'

import type { CodingRegion } from './annotations'

export interface SplicedCds {
  alignment: Alignment
  // carries the genome position of every column
  reference: Reference
  // the CDS parts used, in transcript order
  parts: CodingRegion[]
  // the strand the coding sequence is read on
  strand: 1 | -1
  // the column the first whole codon starts at, from the first part's phase
  frame: number
  // columns of the original alignment that no part covers: introns, and
  // anything outside the gene
  dropped: number
  // columns where the reference is gapped. They have no genome position, so
  // no part covers them, and an insertion relative to the reference cannot be
  // part of its reading frame.
  insertions: number
}

/** Whether these parts need splicing at all: more than one, or a minus strand. */
export function needsSplicing(parts: CodingRegion[]) {
  return parts.length > 1 || parts.some((part) => (part.strand ?? 1) < 0)
}

/**
 * The coding sequence of one transcript, as an alignment of its codons.
 *
 * The parts are put in transcript order, lowest coordinate first on the plus
 * strand and highest first on the minus strand, and a minus-strand gene is
 * reverse-complemented, so that the first column is the first base of the
 * start codon and the sequence reads 5' to 3' however it lies in the genome.
 *
 * Parts that overlap contribute their columns once: a column belongs to the
 * first part in transcript order that covers it.
 */
export function spliceCds(alignment: Alignment, reference: Reference, cdsParts: CodingRegion[]): SplicedCds {
  if (!cdsParts.length) throw new Error('A spliced analysis needs at least one coding sequence part')
  const strand: 1 | -1 = cdsParts.some((part) => (part.strand ?? 1) < 0) ? -1 : 1
  // transcript order: along the coding strand
  const parts = [...cdsParts].sort((a, b) => (strand < 0 ? b.start - a.start : a.start - b.start))

  const positions = referencePositions(alignment, reference)
  let insertions = 0
  for (let c = 0; c < positions.length; c++) if (positions[c]! < 0) insertions++

  // Gather in genome order first, whatever the strand, and flip at the end
  // with the alignment's own reverse-complement. The columns of one part are
  // consecutive in the genome, so sorting the columns by position puts the
  // whole coding sequence in genome order.
  const byPosition = [...positions.keys()].filter((c) => positions[c]! >= 0).sort((a, b) => positions[a]! - positions[b]!)
  const taken = new Set<number>()
  const order: number[] = []
  // which part each gathered column came from, to read the frame off the one
  // the sequence actually starts in
  const partOf = new Map<number, CodingRegion>()
  // the parts in genome order, so the gathered columns are too
  for (const part of [...parts].sort((a, b) => a.start - b.start)) {
    for (const column of byPosition) {
      const position = positions[column]!
      if (position < part.start || position >= part.end || taken.has(column)) continue
      taken.add(column)
      order.push(column)
      partOf.set(column, part)
    }
  }
  // the parts this alignment holds any of, in transcript order: a gene can run
  // past the region the alignment covers
  const present = parts.filter((part) => order.some((column) => partOf.get(column) === part))

  const spliced: Alignment = {
    ...alignment,
    rows: alignment.rows.map((text) => order.map((column) => text[column] ?? '-').join('')),
  }
  const splicedPositions = Int32Array.from(order, (column) => positions[column]!)
  let result: { alignment: Alignment; reference: Reference } = {
    alignment: spliced,
    reference: { ...reference, reverse: false, start: (splicedPositions[0] ?? 0) + 1, positions: splicedPositions },
  }
  if (strand < 0) {
    result = reverseComplement(spliced, { ...reference, reverse: false, start: (splicedPositions[0] ?? 0) + 1 })
    result.reference = { ...result.reference, positions: splicedPositions.slice().reverse() }
  }

  // Where the first whole codon starts. The phase of a part is the codon
  // position of its own first base, so the position of the first base of the
  // spliced sequence is that plus however far into the part it lies -- the
  // alignment may begin partway through an exon, or miss earlier exons
  // altogether -- and what is left of that codon is dropped.
  const firstColumn = strand < 0 ? order[order.length - 1] : order[0]
  const firstPart = firstColumn === undefined ? undefined : partOf.get(firstColumn)
  let frame = 0
  if (firstPart && firstColumn !== undefined) {
    const position = positions[firstColumn]!
    const into = strand < 0 ? firstPart.end - 1 - position : position - firstPart.start
    frame = (3 - (((firstPart.phase ?? 0) + into) % 3)) % 3
  }
  return {
    ...result,
    parts: present,
    strand,
    frame,
    dropped: columns(alignment) - order.length - insertions,
    insertions,
  }
}

/** What is wrong with these parts as one transcript's coding sequence. */
export function spliceProblems(alignment: Alignment, reference: Reference, parts: CodingRegion[]): string[] {
  if (!parts.length) return ['That track holds no coding sequence here']
  const strands = new Set(parts.map((part) => ((part.strand ?? 1) < 0 ? -1 : 1)))
  if (strands.size > 1) {
    return ['Those coding sequence parts are on both strands, so they are not one transcript']
  }
  const positions = referencePositions(alignment, reference)
  let covered = 0
  for (let c = 0; c < positions.length; c++) {
    const position = positions[c]!
    if (position >= 0 && parts.some((part) => position >= part.start && position < part.end)) covered++
  }
  if (covered < 6) {
    return [`The coding sequence covers ${covered} columns of this alignment, which is fewer than the two codons an analysis needs`]
  }
  return []
}

/** A sentence about what splicing did, for the run summary. */
export function spliceSummary(spliced: SplicedCds) {
  const notes = [
    `${spliced.parts.length} coding ${spliced.parts.length === 1 ? 'part' : 'parts'} on the ${spliced.strand < 0 ? 'minus' : 'plus'} strand`,
  ]
  if (spliced.dropped) notes.push(`${spliced.dropped} columns outside the coding sequence left out`)
  if (spliced.insertions) {
    notes.push(`${spliced.insertions} columns are gaps in the reference, which has no position to place them in the gene, so they are left out too`)
  }
  return notes.join('; ')
}
