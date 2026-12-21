import { describe, expect, it } from 'vitest'

import { HAIRPIN, TRNA } from './fixtures'
import {
  findAttribute,
  findUrs,
  parseProbabilities,
  prepareStructure,
  sourceFromFeature,
  structureAttribute,
} from '../src/feature'
import { pairKind, plainFeature, reverseComplement, sequenceFromFeatures, toRna } from '../src/sequence'

describe('sequences', () => {
  it('reverse-complements DNA, keeping case and IUPAC codes', () => {
    expect(reverseComplement('ACGTNacgu')).toBe('acgtNACGT')
    expect(reverseComplement('RYKM')).toBe('KMRY')
  })

  it('shows sequences as RNA', () => {
    expect(toRna('acgt TT\n')).toBe('ACGUUU')
  })

  it('classifies base pairs', () => {
    expect(pairKind('G', 'C')).toBe('canonical')
    expect(pairKind('a', 'T')).toBe('canonical')
    expect(pairKind('G', 'U')).toBe('wobble')
    expect(pairKind('A', 'G')).toBe('other')
    expect(pairKind('N', 'G')).toBe('unknown')
    expect(pairKind(undefined, 'G')).toBe('unknown')
  })
})

describe('reading features', () => {
  const feature = {
    uniqueId: 'f1',
    refName: 'chrT',
    start: 100,
    end: 114,
    strand: -1,
    name: 'hp1',
    ss_cons: HAIRPIN.dotBracket,
    dbxref: ['GeneID:1', 'RNAcentral:URS0000759CF4_9606'],
    pair_probabilities: '0.1, 0.9,0.95,0.9 0.8',
  }

  it('finds structure attributes whatever their case, in order of preference', () => {
    expect(structureAttribute(feature)).toEqual({ name: 'ss_cons', value: HAIRPIN.dotBracket })
    expect(structureAttribute({ structure: '((..))', SS: '....' })?.name).toBe('structure')
    expect(structureAttribute({ fold: '((..))' })).toBeUndefined()
    expect(structureAttribute({ fold: '((..))' }, ['fold'])?.value).toBe('((..))')
    expect(structureAttribute({ structure: '' })).toBeUndefined()
    expect(findAttribute({ Seq: 'ACGU' }, ['sequence', 'seq'])).toEqual({ name: 'Seq', value: 'ACGU' })
  })

  it('joins values that a GFF3 reader split at commas', () => {
    // SS_cons=(((,,<<__>>,))) and pair_probabilities=0.5,0.9 as JBrowse's GFF3 adapter gives them
    const gff = { SS_cons: ['(((', '', '<<__>>', ')))'], pair_probabilities: ['0.5', '0.9'], start: 0, end: 14 }
    expect(structureAttribute(gff)?.value).toBe('(((,,<<__>>,)))')
    expect(findAttribute(gff, ['pair_probabilities'])?.value).toBe('0.5,0.9')
    expect(sourceFromFeature(gff, ['SS_cons'], 'a')?.structure).toBe('(((,,<<__>>,)))')
    expect(sourceFromFeature(gff, ['SS_cons'], 'a')?.splitAtCommas).toBe(true)
    expect(sourceFromFeature({ SS_cons: '((..))' }, ['SS_cons'])?.splitAtCommas).toBeUndefined()
  })

  it('explains a length mismatch in a structure that was split at commas', () => {
    // '((,,..))' read as two values loses a comma: 7 positions for 8 bases
    const split = prepareStructure({ structure: '((,..))', sequence: 'GGAAAACC', splitAtCommas: true })
    expect(split.warnings[0]).toMatch(/write each comma in it as %2C/)
    expect(prepareStructure({ structure: '((,..))', sequence: 'GGAAAACC' }).warnings[0]).not.toMatch(/%2C/)
  })

  it('finds RNAcentral identifiers in names and cross-references', () => {
    expect(findUrs(feature)).toBe('URS0000759CF4_9606')
    expect(findUrs({ name: 'urs000075a546' })).toBe('URS000075A546')
    expect(findUrs({ note: 'URS000075A546' })).toBeUndefined()
  })

  it('reads probabilities', () => {
    expect(parseProbabilities('0.1, 0.9,0.95,0.9 0.8')).toEqual([0.1, 0.9, 0.95, 0.9, 0.8])
    expect(parseProbabilities('0.1,x')).toBeUndefined()
  })

  it('gathers what a feature says', () => {
    const source = sourceFromFeature(feature, undefined, 'demo')!
    expect(source.name).toBe('hp1')
    expect(source.structure).toBe(HAIRPIN.dotBracket)
    expect(source.sequence).toBeUndefined()
    expect(source.urs).toBe('URS0000759CF4_9606')
    expect(source.location).toEqual({ assemblyName: 'demo', refName: 'chrT', start: 100, end: 114, strand: -1 })
    expect(sourceFromFeature({ name: 'x' })).toBeUndefined()
  })
})

describe('preparing a structure', () => {
  it('labels bases with the sequence, as RNA', () => {
    const p = prepareStructure({ structure: TRNA.wuss, sequence: TRNA.sequence.replace(/U/g, 't') })
    expect(p.sequence).toBe(TRNA.sequence)
    expect(p.structure.pairs).toHaveLength(21)
    expect(p.warnings).toEqual([])
  })

  it('numbers genome coordinates along the strand', () => {
    const plus = prepareStructure({ structure: '((..))', location: { refName: 'c', start: 99, end: 105, strand: 1 } })
    expect(plus.genome).toEqual({ refName: 'c', first: 100, strand: 1 })
    const minus = prepareStructure({ structure: '((..))', location: { refName: 'c', start: 99, end: 105, strand: -1 } })
    expect(minus.genome).toEqual({ refName: 'c', first: 105, strand: -1 })
  })

  it('warns about a sequence of the wrong length, and draws without letters', () => {
    const p = prepareStructure({ structure: '((..))', sequence: 'GGAAC' })
    expect(p.sequence).toBeUndefined()
    expect(p.warnings).toEqual([
      'The structure has 6 positions but the sequence has 5 bases, so bases are not labelled.',
    ])
  })

  it('warns about probabilities of the wrong length', () => {
    const p = prepareStructure({ structure: '((..))', probabilities: [1, 1] })
    expect(p.probabilities).toBeUndefined()
    expect(p.warnings[0]).toMatch(/2 pair probabilities for 6 positions/)
  })

  it('removes gap columns of an aligned sequence, and the pairs they break', () => {
    const p = prepareStructure({
      structure: '<<<-.--->>>',
      sequence: 'GG-AAAAACCC',
      probabilities: [1, 1, 0.5, 0, 0, 0, 0, 0, 1, 1, 1],
    })
    expect(p.sequence).toBe('GGAAAAACCC')
    expect(p.structure.length).toBe(10)
    expect(p.structure.pairs.map(({ i, j }) => [i, j])).toEqual([
      [0, 9],
      [1, 8],
    ])
    expect(p.probabilities).toEqual([1, 1, 0, 0, 0, 0, 0, 1, 1, 1])
    expect(p.warnings).toEqual(['1 base pair with a gap in the sequence is not shown.'])
  })

  it('keeps pseudoknots when removing gaps', () => {
    const p = prepareStructure({ structure: '((..[[..))..]]', sequence: 'GG-.CCAACC..GG' })
    expect(p.structure.pseudoknots).toHaveLength(2)
    expect(p.structure.dotBracket).toBe('(([[..))]]')
  })

  it('throws on structures that cannot be read', () => {
    expect(() => prepareStructure({ structure: '((..)' })).toThrow(/Unbalanced/)
  })
})

describe('sequence from sequence features', () => {
  it('joins and trims the pieces that cover a region', () => {
    const features = [
      { start: 10, end: 20, seq: 'KLMNOPQRST' },
      { start: 0, end: 10, seq: 'ABCDEFGHIJ' },
    ]
    expect(sequenceFromFeatures(features, 5, 15)).toBe('FGHIJKLMNO')
    expect(sequenceFromFeatures(features, 0, 20)).toBe('ABCDEFGHIJKLMNOPQRST')
    expect(sequenceFromFeatures(features, 15, 25)).toBeUndefined()
    expect(sequenceFromFeatures([{ start: 3, end: 8, seq: 'DEFGH' }], 0, 5)).toBeUndefined()
  })
})

describe('plainFeature', () => {
  it('reads plain objects and JBrowse-style features with get()', () => {
    class FakeFeature {
      private data: Record<string, unknown>
      constructor(data: Record<string, unknown>) {
        this.data = data
      }
      get(key: string): unknown {
        return this.data[key]
      }
    }
    expect(plainFeature({ start: 3, end: 6, seq: 'ACG' })).toEqual({ start: 3, end: 6, seq: 'ACG' })
    const feature = new FakeFeature({ start: 10, end: 14, seq: 'GGCC', refName: 'chr1' })
    expect(plainFeature(feature)).toEqual({ start: 10, end: 14, seq: 'GGCC' })
    expect(sequenceFromFeatures([plainFeature(feature)], 11, 13)).toBe('GC')
    expect(plainFeature({ start: '2', end: '4' })).toEqual({ start: 2, end: 4, seq: undefined })
  })
})
