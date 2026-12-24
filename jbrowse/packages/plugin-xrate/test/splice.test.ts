import { describe, expect, it } from 'vitest'

import { referencePositions } from '../src/core/alignment'
import { needsSplicing, spliceCds, spliceProblems, spliceSummary } from '../src/core/splice'

import type { Alignment, Reference } from '../src/core/alignment'
import type { CodingRegion } from '../src/core/annotations'

// A reference row of 12 bases at genome 100..111, and one other row.
//                        100   104   108
//                          |     |     |
const alignment: Alignment = {
  names: ['ref', 'other'],
  rows: ['AAACCCGGGTTT', 'AAACCCGGGTTA'],
}
const reference: Reference = { row: 'ref', refName: 'chr1', start: 101, reverse: false }

// Two exons: genome 100..103 and 106..112, so 103..106 is an intron.
const exons: CodingRegion[] = [
  { start: 100, end: 103, phase: 0, strand: 1 },
  { start: 106, end: 112, phase: 0, strand: 1 },
]

describe('splicing a coding sequence out of its introns', () => {
  it('knows when there is nothing to splice', () => {
    expect(needsSplicing([{ start: 100, end: 112, strand: 1 }])).toBe(false)
    expect(needsSplicing(exons)).toBe(true)
    // a single exon on the minus strand still has to be turned round
    expect(needsSplicing([{ start: 100, end: 112, strand: -1 }])).toBe(true)
  })

  it('keeps the exon columns and leaves the intron out', () => {
    const spliced = spliceCds(alignment, reference, exons)
    expect(spliced.alignment.rows).toEqual(['AAAGGGTTT', 'AAAGGGTTA'])
    expect([...referencePositions(spliced.alignment, spliced.reference)]).toEqual([100, 101, 102, 106, 107, 108, 109, 110, 111])
    expect(spliced.strand).toBe(1)
    expect(spliced.dropped).toBe(3)
    expect(spliced.insertions).toBe(0)
  })

  it('reads a minus-strand gene on its own strand, 5\u2032 to 3\u2032', () => {
    const minus = exons.map((part) => ({ ...part, strand: -1 as const }))
    const spliced = spliceCds(alignment, reference, minus)
    // the plus-strand spliced sequence is AAAGGGTTT, so the coding sequence is
    // its reverse complement
    expect(spliced.alignment.rows[0]).toBe('AAACCCTTT')
    expect(spliced.alignment.rows[1]).toBe('TAACCCTTT')
    // and the positions run the other way
    expect([...referencePositions(spliced.alignment, spliced.reference)]).toEqual([111, 110, 109, 108, 107, 106, 102, 101, 100])
    expect(spliced.strand).toBe(-1)
    expect(spliced.reference.reverse).toBe(true)
  })

  it('puts the parts in transcript order, not genome order', () => {
    // given back to front, a plus-strand gene still reads along the genome
    const spliced = spliceCds(alignment, reference, [exons[1]!, exons[0]!])
    expect(spliced.parts.map((part) => part.start)).toEqual([100, 106])
    expect(spliced.alignment.rows[0]).toBe('AAAGGGTTT')
    // and a minus-strand one starts at its own first codon, the far end
    const minus = spliceCds(alignment, reference, exons.map((part) => ({ ...part, strand: -1 as const })))
    expect(minus.parts.map((part) => part.start)).toEqual([106, 100])
  })

  it('takes the frame from the phase of the first part of the transcript', () => {
    // phase here is the codon position of the part's first base, so what is
    // left of that codon is trimmed
    expect(spliceCds(alignment, reference, exons).frame).toBe(0)
    expect(spliceCds(alignment, reference, [{ ...exons[0]!, phase: 1 }, exons[1]!]).frame).toBe(2)
    expect(spliceCds(alignment, reference, [{ ...exons[0]!, phase: 2 }, exons[1]!]).frame).toBe(1)
    // on the minus strand the first part of the transcript is the last one
    // along the genome, and it is that one's phase that counts
    const minus = exons.map((part) => ({ ...part, strand: -1 as const }))
    expect(spliceCds(alignment, reference, [minus[0]!, { ...minus[1]!, phase: 2 }]).frame).toBe(1)
  })

  it('takes the frame from the first exon the alignment actually holds', () => {
    // the gene starts at 90, before this alignment: exon 1 contributes nothing,
    // so the frame is exon 2's, not exon 1's
    const earlier: CodingRegion[] = [
      { start: 90, end: 97, phase: 0, strand: 1 },
      { start: 106, end: 112, phase: 2, strand: 1 },
    ]
    const spliced = spliceCds(alignment, reference, earlier)
    expect(spliced.parts.map((part) => part.start)).toEqual([106])
    expect(spliced.frame).toBe(1)
    expect(spliced.alignment.rows[0]).toBe('GGGTTT')
  })

  it('counts how far into an exon the alignment starts', () => {
    // the exon begins at 98, two bases before the alignment, so its first base
    // here is two further along the codon than the exon's own phase says
    const spliced = spliceCds(alignment, reference, [{ start: 98, end: 112, phase: 0, strand: 1 }])
    expect(spliced.frame).toBe(1)
    // and on the minus strand the sequence starts at the far end instead
    const minus = spliceCds(alignment, reference, [{ start: 100, end: 114, phase: 0, strand: -1 }])
    expect(minus.frame).toBe(1)
  })

  it('leaves out a column the reference is gapped in', () => {
    const gapped: Alignment = { names: ['ref', 'other'], rows: ['AAAC-CCGGGTTT', 'AAACTCCGGGTTA'] }
    // the reference's 13 columns are still 12 bases at 100..111
    const spliced = spliceCds(gapped, reference, exons)
    expect(spliced.alignment.rows[0]).toBe('AAAGGGTTT')
    // an insertion relative to the reference has no position in the gene
    expect(spliced.insertions).toBe(1)
    expect(spliceSummary(spliced)).toMatch(/1 columns are gaps in the reference/)
  })

  it('gives a column to one part only, where two overlap', () => {
    const overlapping: CodingRegion[] = [
      { start: 100, end: 106, phase: 0, strand: 1 },
      { start: 103, end: 112, phase: 0, strand: 1 },
    ]
    const spliced = spliceCds(alignment, reference, overlapping)
    expect(spliced.alignment.rows[0]).toBe('AAACCCGGGTTT')
    expect([...referencePositions(spliced.alignment, spliced.reference)]).toHaveLength(12)
  })

  it('says what cannot be one transcript', () => {
    expect(spliceProblems(alignment, reference, [])).toEqual(['That track holds no coding sequence here'])
    expect(spliceProblems(alignment, reference, [{ start: 100, end: 103, strand: 1 }, { start: 106, end: 112, strand: -1 }])[0]).toMatch(
      /on both strands/,
    )
    expect(spliceProblems(alignment, reference, [{ start: 100, end: 103, strand: 1 }])[0]).toMatch(/fewer than the two codons/)
    expect(spliceProblems(alignment, reference, exons)).toEqual([])
    expect(() => spliceCds(alignment, reference, [])).toThrow(/at least one coding sequence part/)
  })

  it('reports what it did', () => {
    expect(spliceSummary(spliceCds(alignment, reference, exons))).toBe(
      '2 coding parts on the plus strand; 3 columns outside the coding sequence left out',
    )
    expect(spliceSummary(spliceCds(alignment, reference, [{ start: 100, end: 112, strand: -1 }]))).toBe(
      '1 coding part on the minus strand',
    )
  })
})
