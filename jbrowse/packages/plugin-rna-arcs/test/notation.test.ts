import fs from 'node:fs'
import path from 'node:path'

import { describe, expect, it } from 'vitest'

import { parseStructure, structureGenomePairs } from '../src/notation'

const repo = path.resolve(__dirname, '../../../..')

describe('parseStructure', () => {
  it('reads dot-bracket', () => {
    expect(parseStructure('((..))')).toEqual([
      [0, 5],
      [1, 4],
    ])
    expect(parseStructure('....')).toEqual([])
  })

  it('reads pseudoknots in extended dot-bracket', () => {
    expect(parseStructure('((..[[..))..]]')).toEqual([
      [0, 9],
      [1, 8],
      [4, 13],
      [5, 12],
    ])
    expect(parseStructure('{(<.>)}')).toEqual([
      [0, 6],
      [1, 5],
      [2, 4],
    ])
  })

  it('reads WUSS, with Aa pseudoknots and every unpaired character', () => {
    expect(parseStructure('::<<<__AA__>>>--aa~,,')).toEqual([
      [2, 13],
      [3, 12],
      [4, 11],
      [7, 17],
      [8, 16],
    ])
    // letter pseudoknots are matched by letter, not with each other
    expect(parseStructure('AB..ba')).toEqual([
      [0, 5],
      [1, 4],
    ])
  })

  it("reads Rfam's SS_cons for the purine riboswitch", () => {
    const stockholm = fs.readFileSync(path.join(repo, 'data/xrate/Purine.stock'), 'utf8')
    const ss = /^#=GC SS_cons\s+(\S+)/m.exec(stockholm)![1]!
    const pairs = parseStructure(ss)
    expect(pairs).toHaveLength(22)
    // the outermost pair (P1) closes the whole structure
    expect(pairs[0]).toEqual([ss.indexOf('<'), ss.lastIndexOf('>')])
    for (const [k, l] of pairs) {
      expect(ss[k]).toBe('<')
      expect(ss[l]).toBe('>')
    }
  })

  it("reads xrate's annotation rows", () => {
    expect(parseStructure(',,<<<-_->>>..')).toEqual([
      [2, 10],
      [3, 9],
      [4, 8],
    ])
  })

  it('ignores surrounding whitespace', () => {
    expect(parseStructure(' (.)\n')).toEqual([[0, 2]])
  })

  it('says where unbalanced or unexpected characters are', () => {
    expect(() => parseStructure('((.)')).toThrow("unmatched '(' at position 1 of the structure")
    expect(() => parseStructure('(.))')).toThrow("unmatched ')' at position 4 of the structure")
    expect(() => parseStructure('(]')).toThrow("unmatched ']' at position 2 of the structure")
    expect(() => parseStructure('<<..>>a')).toThrow("unmatched 'a' at position 7 of the structure")
    expect(() => parseStructure('(.*)')).toThrow("unexpected character '*' at position 3 of the structure")
  })
})

describe('structureGenomePairs', () => {
  it('maps a plus-strand structure from the feature start', () => {
    expect(structureGenomePairs('((..))..', 100, 108, 1)).toEqual([
      [100, 105],
      [101, 104],
    ])
    // no strand reads as plus
    expect(structureGenomePairs('((..))..', 100, 108)).toEqual([
      [100, 105],
      [101, 104],
    ])
  })

  it('maps a minus-strand structure from the feature end', () => {
    // character k is position 107 - k
    expect(structureGenomePairs('((..))..', 100, 108, -1)).toEqual([
      [102, 107],
      [103, 106],
    ])
  })

  it('needs the structure to cover the feature', () => {
    expect(() => structureGenomePairs('((..))', 100, 108, 1)).toThrow(
      'the structure has 6 characters, but the feature is 8 bases long',
    )
  })
})
