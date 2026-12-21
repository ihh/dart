import { describe, expect, it } from 'vitest'

import {
  columnAnnotationFeatures,
  columnPositions,
  gffFeatures,
  parseAnnotationChoice,
  parseGff,
  parseRowName,
  parseStockholm,
  parseWiggle,
  wiggleFeatures,
} from '../src/core/annotations'

describe('parseStockholm', () => {
  it('joins wrapped blocks and reads #=GC and #=GF lines', () => {
    const [alignment] = parseStockholm(
      '# STOCKHOLM 1.0\n#=GF ID test\n#=GF NH (a:1,b:1);\na ac-g\nb acgg\n#=GC SS_cons <<..\n\na tt\nb tt\n#=GC SS_cons >>\n//\n',
    )
    expect(alignment!.name).toBe('test')
    expect(alignment!.rows.get('a')).toBe('ac-gtt')
    expect([...alignment!.rows.keys()]).toEqual(['a', 'b'])
    expect(alignment!.columnAnnotations.get('SS_cons')).toBe('<<..>>')
    expect(alignment!.fileAnnotations.get('NH')).toBe('(a:1,b:1);')
  })

  it('reads several alignments', () => {
    const alignments = parseStockholm('# STOCKHOLM 1.0\nx a\n//\n# STOCKHOLM 1.0\ny c\n//\n')
    expect(alignments.map((a) => [...a.rows.keys()])).toEqual([['x'], ['y']])
  })
})

describe('parseRowName', () => {
  it('reads forward and reverse coordinates', () => {
    expect(parseRowName('chr1/101-200')).toEqual({ refName: 'chr1', start: 101, reverse: false })
    expect(parseRowName('AE001799.1/20444-20268')).toEqual({ refName: 'AE001799.1', start: 20444, reverse: true })
    expect(parseRowName('human')).toBeUndefined()
  })
})

describe('columnPositions', () => {
  it('maps residues to 0-based positions, gaps to -1', () => {
    expect([...columnPositions('a-c.g', { refName: 'x', start: 11, reverse: false })]).toEqual([10, -1, 11, -1, 12])
    expect([...columnPositions('a-cg', { refName: 'x', start: 11, reverse: true })]).toEqual([10, -1, 9, 8])
  })
})

describe('features', () => {
  const positions = columnPositions('ac-gt', { refName: 'chr1', start: 101, reverse: false })

  it('makes one wiggle feature per reference position', () => {
    const features = wiggleFeatures([1, 2, 3, 4, 5], positions, 'chr1', 'w')
    expect(features.map((f) => [f.start, f.end, f.score])).toEqual([
      [100, 101, 1],
      [101, 102, 2],
      [102, 103, 4],
      [103, 104, 5],
    ])
  })

  it('makes features from runs in a #=GC line, across reference gaps', () => {
    const features = columnAnnotationFeatures('88811', positions, 'chr1', 'CONSERVATION', 'g')
    expect(features.map((f) => [f.start, f.end, f.name, f.score])).toEqual([
      [100, 102, '8', 8],
      [102, 104, '1', 1],
    ])
  })

  it('skips gap characters and gives reverse-strand runs strand -1', () => {
    const reverse = columnPositions('acgt', { refName: 'chr1', start: 104, reverse: true })
    const features = columnAnnotationFeatures('<<..', reverse, 'chr1', 'SS_cons', 'g', true, '.')
    expect(features).toHaveLength(1)
    expect(features[0]).toMatchObject({ start: 102, end: 104, strand: -1, name: '<' })
  })

  it('maps GFF columns to the genome', () => {
    const records = parseGff('Alignment1\txrate\tstem\t2\t4\t-1.5\t+\t.\tID=1;Name=s1\n')
    expect(records[0]).toMatchObject({ type: 'stem', start: 2, end: 4, score: -1.5 })
    const [feature] = gffFeatures(records, positions, 'chr1', 'f')
    expect(feature).toMatchObject({ start: 101, end: 103, strand: 1, name: 's1', type: 'stem' })
  })
})

describe('parseWiggle', () => {
  it('reads xrate wiggle tracks', () => {
    const tracks = parseWiggle('track type=wiggle_0 name=Conservation\nfixedStep chrom=A1 start=0 step=1\n0.5\n1.5\n')
    expect(tracks).toEqual([{ name: 'Conservation', chrom: 'A1', values: [0.5, 1.5] }])
  })
})

describe('parseAnnotationChoice', () => {
  it('accepts the documented forms', () => {
    expect(parseAnnotationChoice('wiggle')).toEqual({ kind: 'wiggle', name: '' })
    expect(parseAnnotationChoice('gc:SS_cons')).toEqual({ kind: 'gc', name: 'SS_cons' })
    expect(parseAnnotationChoice('gff:stem')).toEqual({ kind: 'gff', name: 'stem' })
    expect(() => parseAnnotationChoice('gc')).toThrow()
    expect(() => parseAnnotationChoice('bigwig')).toThrow()
  })
})
