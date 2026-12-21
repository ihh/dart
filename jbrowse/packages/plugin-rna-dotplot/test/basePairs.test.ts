// The parsing and binning behind BasePairProbabilityAdapter, without JBrowse.
import { describe, expect, it } from 'vitest'

import { PairIndex, chooseResolution, contactRecords, parseBedpe, parseDotPlot, readPairs } from '../src/basePairs'

describe('the shared pairs contract', () => {
  it('reads [i, j] and [i, j, p], a pair without p counting as 1', () => {
    expect(readPairs([[100, 140, 0.98], [101, 139]])).toEqual([
      { i: 100, j: 140, p: 0.98 },
      { i: 101, j: 139, p: 1 },
    ])
    expect(readPairs(undefined)).toEqual([])
  })

  it('swaps i > j, since a pair is unordered', () => {
    expect(readPairs([[140, 100, 0.5]])).toEqual([{ i: 100, j: 140, p: 0.5 }])
  })

  it('rejects what is not a pair, with an error saying which and why', () => {
    expect(() => readPairs([[5, 5]])).toThrow('pairs[0]: a base cannot pair with itself (i = j = 5)')
    expect(() => readPairs([[1, 2], [3, 4, 1.5]])).toThrow('pairs[1][2]: 1.5 is not a probability')
    expect(() => readPairs([[1.5, 4]])).toThrow('pairs[0][0]: 1.5 is not a 0-based genome position')
    expect(() => readPairs([[-1, 4]])).toThrow('pairs[0][0]: -1 is not a 0-based genome position')
    expect(() => readPairs([[1, 2, 0.5, 7]])).toThrow('pairs[0]: [1,2,0.5,7] is not [i, j] or [i, j, p]')
    expect(() => readPairs({ i: 1, j: 2 })).toThrow('pairs must be an array')
  })
})

describe('BEDPE', () => {
  const bedpe = [
    '# a comment',
    'track name=pairs',
    'chrT\t100\t101\tchrT\t140\t141\tp1\t0.98',
    'chrT\t101\t102\tchrT\t139\t140\tp2\t.',
    'chrT\t102\t103\tchrT\t138\t139',
    'chrU 5 6 chrU 9 10 hand-written 0.25',
    'chrT\t1\t2\tchrU\t3\t4\tbetween-chromosomes\t0.5',
    '.\t-1\t-1\tchrT\t7\t8\tunpaired\t0.5',
    'chrT\t160\t161\tchrT\t150\t151\treversed\t0.5',
    '',
  ].join('\n')

  it('reads pairs per chromosome, with the score as probability (1 if absent)', () => {
    const byRef = parseBedpe(bedpe)
    expect([...byRef.keys()]).toEqual(['chrT', 'chrU'])
    expect(byRef.get('chrT')).toEqual([
      { i: 100, j: 140, p: 0.98 },
      { i: 101, j: 139, p: 1 },
      { i: 102, j: 138, p: 1 },
      { i: 150, j: 160, p: 0.5 },
    ])
    expect(byRef.get('chrU')).toEqual([{ i: 5, j: 9, p: 0.25 }])
  })

  it('reports bad lines by number', () => {
    expect(() => parseBedpe('chrT\t1\t2\tchrT\t5')).toThrow('BEDPE line 1: expected at least 6 columns')
    expect(() => parseBedpe('\nchrT\t1\t2\tchrT\t5\t6\tx\t950')).toThrow('BEDPE line 2, score: 950 is not a probability')
    expect(() => parseBedpe('chrT\tone\t2\tchrT\t5\t6')).toThrow('BEDPE line 1, start1: "one" is not a 0-based genome position')
  })
})

describe('ViennaRNA dot plots', () => {
  const dotPlot = [
    '%!PS-Adobe-3.0 EPSF-3.0',
    '/sequence { (\\',
    'GGGAAACCC\\',
    ') } def',
    '%start of base pair probability data',
    '1 9 0.9 ubox',
    '2 8 0.5 ubox',
    '1 9 0.95 lbox',
    'showpage',
  ].join('\n')

  it('reads the ubox lines, squaring sqrt(p), and places the sequence on the genome', () => {
    const pairs = parseDotPlot(dotPlot, 1000)
    expect(pairs).toHaveLength(2)
    expect(pairs[0]).toMatchObject({ i: 1000, j: 1008 })
    expect(pairs[0]!.p).toBeCloseTo(0.81)
    expect(pairs[1]).toMatchObject({ i: 1001, j: 1007, p: 0.25 })
  })
})

describe('resolutions', () => {
  it('uses 1 bp bins at high zoom and bins of at most 2 pixels when zoomed out', () => {
    expect(chooseResolution(0.05)).toBe(1)
    expect(chooseResolution(0.6)).toBe(1)
    expect(chooseResolution(1)).toBe(2)
    expect(chooseResolution(3)).toBe(5)
    expect(chooseResolution(30)).toBe(50)
    expect(chooseResolution(3, 4)).toBe(20)
    expect(chooseResolution(1e9)).toBe(1000000)
  })
})

describe('contact records', () => {
  const byRef = new Map([
    [
      'chrT',
      new PairIndex([
        { i: 100, j: 140, p: 0.98 },
        { i: 101, j: 139, p: 0.3 },
        { i: 102, j: 138, p: 0.9 },
        { i: 104, j: 112, p: 0.05 },
        { i: 120, j: 300, p: 0.7 },
      ]),
    ],
  ])

  it('makes one record per pair at 1 bp, for pairs with both bases in view', () => {
    const records = contactRecords(byRef, [{ refName: 'chrT', start: 90, end: 200 }], 1)
    expect(records).toHaveLength(4)
    expect(records).toContainEqual({ bin1: 100, bin2: 140, counts: 0.98, region1Idx: 0, region2Idx: 0 })
    expect(records).toContainEqual({ bin1: 104, bin2: 112, counts: 0.05, region1Idx: 0, region2Idx: 0 })
  })

  it('bins by the maximum probability, not the sum, at coarser resolutions', () => {
    const records = contactRecords(byRef, [{ refName: 'chrT', start: 0, end: 1000 }], 10)
    expect(records).toHaveLength(4)
    // 101-139 (0.3) and 102-138 (0.9) share the bin (10, 13)
    expect(records).toContainEqual({ bin1: 10, bin2: 13, counts: 0.9, region1Idx: 0, region2Idx: 0 })
    expect(records).toContainEqual({ bin1: 10, bin2: 14, counts: 0.98, region1Idx: 0, region2Idx: 0 })
    expect(records).toContainEqual({ bin1: 10, bin2: 11, counts: 0.05, region1Idx: 0, region2Idx: 0 })
    expect(records).toContainEqual({ bin1: 12, bin2: 30, counts: 0.7, region1Idx: 0, region2Idx: 0 })
    const coarse = contactRecords(byRef, [{ refName: 'chrT', start: 0, end: 1000 }], 100)
    expect(coarse).toEqual([
      { bin1: 1, bin2: 1, counts: 0.98, region1Idx: 0, region2Idx: 0 },
      { bin1: 1, bin2: 3, counts: 0.7, region1Idx: 0, region2Idx: 0 },
    ])
  })

  it('ignores other reference sequences', () => {
    expect(contactRecords(byRef, [{ refName: 'chrU', start: 0, end: 1000 }], 1)).toEqual([])
  })

  it('puts pairs between two displayed regions below the diagonal, whichever region is on the left', () => {
    const left = { refName: 'chrT', start: 0, end: 110 }
    const right = { refName: 'chrT', start: 130, end: 200 }
    const records = contactRecords(byRef, [left, right], 1)
    expect(records).toHaveLength(3)
    expect(records).toContainEqual({ bin1: 100, bin2: 140, counts: 0.98, region1Idx: 0, region2Idx: 1 })
    // the same regions in the other order: the right one is now first
    const swapped = contactRecords(byRef, [right, left], 1)
    expect(swapped).toContainEqual({ bin1: 140, bin2: 100, counts: 0.98, region1Idx: 0, region2Idx: 1 })
  })
})
