import { describe, expect, it } from 'vitest'

import { TRNA } from './fixtures'
import { detectNotation, findHelices, parseStructure, StructureError, tryParseStructure } from '../src/notation'
import { splitRecord } from '../src/record'

const pairsOf = (s: string) => parseStructure(s).pairs.map(({ i, j }) => [i, j])

describe('dot-bracket', () => {
  it('reads a hairpin', () => {
    const s = parseStructure('.((((....)))).')
    expect(s.length).toBe(14)
    expect(s.pairs).toHaveLength(4)
    expect(s.pairTable[1]).toBe(12)
    expect(s.pairTable[12]).toBe(1)
    expect(s.pairTable[0]).toBe(-1)
    expect(s.pseudoknots).toHaveLength(0)
    expect(s.dotBracket).toBe('.((((....)))).')
    expect(s.helices).toEqual([{ i: 1, j: 12, length: 4, pseudoknot: false }])
    expect(s.notation).toBe('dot-bracket')
  })

  it('reads the tRNA cloverleaf', () => {
    const s = parseStructure(TRNA.dotBracket)
    expect(s.length).toBe(76)
    expect(s.pairs).toHaveLength(21)
    expect(s.helices.map((h) => h.length)).toEqual([7, 4, 5, 5])
  })

  it('finds pseudoknots written with square brackets', () => {
    const s = parseStructure('((((..[[[[..))))..]]]]')
    expect(s.pairs).toHaveLength(8)
    expect(s.pseudoknots.map(({ i, j }) => [i, j])).toEqual([
      [6, 21],
      [7, 20],
      [8, 19],
      [9, 18],
    ])
    expect(s.nestedTable[6]).toBe(-1)
    expect(s.pairTable[6]).toBe(21)
    expect(s.dotBracket).toBe('((((..[[[[..))))..]]]]')
    expect(s.helices.filter((h) => h.pseudoknot)).toEqual([{ i: 6, j: 21, length: 4, pseudoknot: true }])
  })

  it('keeps brackets that do not cross in the nested part, whatever their kind', () => {
    const s = parseStructure('[[..]]{{..}}')
    expect(s.pseudoknots).toHaveLength(0)
    expect(s.dotBracket).toBe('((..))((..))')
  })

  it('gives crossing pseudoknots their own levels', () => {
    const s = parseStructure('((..[[..{{..))..]]..}}')
    expect(s.pseudoknots).toHaveLength(4)
    expect(s.dotBracket).toBe('((..[[..{{..))..]]..}}')
  })

  it('ignores whitespace', () => {
    expect(parseStructure(' ((..\n))\t').length).toBe(6)
  })
})

describe('WUSS', () => {
  it('reads Rfam-style structures as the same pairs as dot-bracket', () => {
    const wuss = parseStructure(TRNA.wuss)
    expect(wuss.notation).toBe('WUSS')
    expect(wuss.pairTable).toEqual(parseStructure(TRNA.dotBracket).pairTable)
    expect(wuss.dotBracket).toBe(TRNA.dotBracket)
  })

  it('reads letter pseudoknots', () => {
    const s = parseStructure('<<<AAA...>>>aaa')
    expect(s.pairs).toHaveLength(6)
    expect(s.pseudoknots.map(({ i, j }) => [i, j])).toEqual([
      [3, 14],
      [4, 13],
      [5, 12],
    ])
    expect(s.dotBracket).toBe('((([[[...)))]]]')
  })

  it('treats : , _ - ~ . as unpaired', () => {
    const s = parseStructure('::<<--__~~..,,>>::')
    expect(pairsOf('::<<--__~~..,,>>::')).toEqual([
      [2, 15],
      [3, 14],
    ])
    expect(s.notation).toBe('WUSS')
    expect(detectNotation('((,,..))')).toBe('WUSS')
  })
})

describe('xrate annotation rows', () => {
  it('reads < > with . _ , - for unpaired', () => {
    expect(pairsOf(',,<<<---->>>,,')).toEqual([
      [2, 11],
      [3, 10],
      [4, 9],
    ])
    expect(pairsOf('<<..__>>')).toEqual([
      [0, 7],
      [1, 6],
    ])
    expect(detectNotation(',,<<<---->>>,,')).toBe('xrate')
    expect(detectNotation('<<....>>')).toBe('xrate')
  })
})

describe('errors', () => {
  it('reports an unmatched closing bracket with its position', () => {
    expect(() => parseStructure('(..))')).toThrow("Unbalanced structure: ')' at position 5 has no matching '('")
  })

  it('reports an unmatched opening bracket with its position', () => {
    expect(() => parseStructure('((..)')).toThrow("Unbalanced structure: '(' at position 1 has no matching ')'")
    expect(() => parseStructure('<<<..>')).toThrow("(2 unmatched '<' in all)")
  })

  it('does not match different kinds of bracket', () => {
    expect(() => parseStructure('(..]')).toThrow(/']' at position 4 has no matching '\['/)
  })

  it('reports unmatched pseudoknot letters', () => {
    expect(() => parseStructure('A..((..))')).toThrow("'A' at position 1 has no matching 'a'")
    expect(() => parseStructure('((..))..b')).toThrow("'b' at position 9 has no matching 'B'")
  })

  it('reports unexpected characters', () => {
    const r = tryParseStructure('((#))')
    expect(r.error).toBe("Unexpected character '#' at position 3")
    try {
      parseStructure('((#))')
    } catch (e) {
      expect(e).toBeInstanceOf(StructureError)
      expect((e as StructureError).position).toBe(3)
    }
  })
})

describe('helices', () => {
  it('splits at bulges', () => {
    const s = parseStructure('((.((...)).))')
    expect(findHelices(s.nestedTable)).toEqual([
      { i: 0, j: 12, length: 2, pseudoknot: false },
      { i: 3, j: 9, length: 2, pseudoknot: false },
    ])
  })
})

describe('pasted records', () => {
  it('reads FASTA with a Vienna structure line', () => {
    expect(splitRecord('>hairpin\nGGGAAACCC\n(((...))) (-3.40)\n')).toEqual({
      name: 'hairpin',
      sequence: 'GGGAAACCC',
      structure: '(((...)))',
    })
  })

  it('keeps gapped sequence lines as sequence', () => {
    expect(splitRecord('ACG-U.A\n<<...>>')).toEqual({ name: undefined, sequence: 'ACG-U.A', structure: '<<...>>' })
  })
})
