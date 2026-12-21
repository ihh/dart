import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import zlib from 'node:zlib'

import { BaseFeatureDataAdapter } from '@jbrowse/core/data_adapters/BaseAdapter'
import { SimpleFeature } from '@jbrowse/core/util'
import { ObservableCreate } from '@jbrowse/core/util/rxjs'
import { describe, expect, it } from 'vitest'

import BasePairAdapter from '../src/BasePairAdapter/BasePairAdapter'
import configSchema from '../src/BasePairAdapter/configSchema'
import { basePairColor, DEFAULT_ARC_COLOR, probabilityColor } from '../src/color'
import { parseBedpe } from '../src/pairs'

import type { Feature, Region } from '@jbrowse/core/util'

// a feature adapter serving fixed features, as the subadapter
class FixedAdapter extends BaseFeatureDataAdapter {
  constructor(private features: Feature[]) {
    super()
  }

  async getRefNames() {
    return [...new Set(this.features.map((f) => f.get('refName')))]
  }

  getFeatures(query: Region) {
    return ObservableCreate<Feature>(async (observer) => {
      for (const f of this.features) {
        if (f.get('refName') === query.refName && f.get('start') < query.end && f.get('end') > query.start) {
          observer.next(f)
        }
      }
      observer.complete()
    })
  }
}

function adapter(config: Record<string, unknown>, sub?: BaseFeatureDataAdapter) {
  const getSubAdapter = sub ? async () => ({ dataAdapter: sub, sessionIds: new Set<string>() }) : undefined
  return new BasePairAdapter(configSchema.create(config), getSubAdapter)
}

async function features(a: BasePairAdapter, refName = 'chrT', start = 0, end = 100_000) {
  const found: Feature[] = []
  await new Promise<void>((resolve, reject) => {
    a.getFeatures({ assemblyName: 'demo', refName, start, end }).subscribe({
      next: (f) => found.push(f),
      error: reject,
      complete: resolve,
    })
  })
  return found
}

const spans = (fs: Feature[]) => fs.map((f) => [f.get('start'), f.get('end')]).sort((a, b) => a[0] - b[0])

function tempFile(name: string, content: string | Buffer) {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'rna-arcs-'))
  const file = path.join(dir, name)
  fs.writeFileSync(file, content)
  return { localPath: file, locationType: 'LocalPathLocation' }
}

describe('BasePairAdapter with inline pairs', () => {
  const config = {
    refName: 'chrT',
    pairs: [
      [100, 140, 0.98],
      [101, 139],
      [150, 145, 0.2],
    ],
  }

  it('makes one feature per pair, spanning both bases, with a mate', async () => {
    const a = adapter(config)
    expect(await a.getRefNames()).toEqual(['chrT'])
    const [first, second, third] = await features(a)
    expect(first!.toJSON()).toMatchObject({
      refName: 'chrT',
      start: 100,
      end: 141,
      type: 'base_pair',
      name: 'base pair 101–141, p = 0.98',
      left_base: 101,
      right_base: 141,
      score: 0.98,
      mate: { refName: 'chrT', start: 140, end: 141 },
    })
    expect(second!.get('score')).toBeUndefined()
    expect(second!.get('name')).toBe('base pair 102–140')
    // a pair given as [j, i] is read as [i, j]
    expect([third!.get('start'), third!.get('end')]).toEqual([145, 151])
    expect(new Set([first, second, third].map((f) => f!.id())).size).toBe(3)
  })

  it('serves the pairs whose arcs cross the region', async () => {
    const a = adapter(config)
    expect(spans(await features(a, 'chrT', 120, 121))).toEqual([
      [100, 141],
      [101, 140],
    ])
    expect(spans(await features(a, 'chrT', 140, 141))).toEqual([[100, 141]])
    expect(await features(a, 'chrT', 141, 145)).toEqual([])
    expect(await features(a, 'chrX', 0, 1000)).toEqual([])
  })

  it('leaves out pairs below minProbability, but keeps pairs without one', async () => {
    const a = adapter({ ...config, minProbability: 0.5 })
    expect(spans(await features(a))).toEqual([
      [100, 141],
      [101, 140],
    ])
  })

  it('reports bad pairs clearly', async () => {
    await expect(features(adapter({ refName: 'chrT', pairs: [[1, 2], [3, 4, 1.5]] }))).rejects.toThrow(
      'pairs[1]: the probability must be a number from 0 to 1, not 1.5',
    )
    await expect(features(adapter({ refName: 'chrT', pairs: [[1, 2.5]] }))).rejects.toThrow(
      'positions must be 0-based integers',
    )
    await expect(features(adapter({ refName: 'chrT', pairs: [[3, 3]] }))).rejects.toThrow('cannot pair with itself')
    await expect(features(adapter({ pairs: [[1, 2]] }))).rejects.toThrow('pairs needs a refName')
  })
})

describe('BasePairAdapter with a BEDPE file', () => {
  const bedpe = [
    '#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore',
    'chrT\t300\t301\tchrT\t340\t341\tP1\t0.9',
    'chrT\t341\t342\tchrT\t299\t300\tP1\t0.4',
    'chrT\t305\t306\tchrT\t320\t321',
    'chrU\t5\t6\tchrU\t9\t10\t.\t.',
    '',
  ].join('\n')

  it('reads one pair per line, the score as the probability', async () => {
    const a = adapter({ pairsLocation: tempFile('pairs.bedpe', bedpe) })
    expect((await a.getRefNames()).sort()).toEqual(['chrT', 'chrU'])
    const found = await features(a)
    expect(spans(found)).toEqual([
      [299, 342],
      [300, 341],
      [305, 321],
    ])
    const p1 = found.find((f) => f.get('start') === 300)!
    expect(p1.get('score')).toBe(0.9)
    expect(p1.get('name')).toBe('P1: 301–341, p = 0.9')
    expect(p1.get('mate')).toEqual({ refName: 'chrT', start: 340, end: 341 })
    expect(found.find((f) => f.get('start') === 305)!.get('score')).toBeUndefined()
    const [u] = await features(a, 'chrU')
    expect([u!.get('start'), u!.get('end'), u!.get('score')]).toEqual([5, 10, undefined])
  })

  it('reads gzipped files and applies minProbability', async () => {
    const a = adapter({ pairsLocation: tempFile('pairs.bedpe.gz', zlib.gzipSync(bedpe)), minProbability: 0.5 })
    expect(spans(await features(a))).toEqual([
      [300, 341],
      [305, 321],
    ])
  })

  it('reports bad lines clearly', () => {
    expect(() => parseBedpe('chrT\t1\t2\tchrU\t5\t6')).toThrow('BEDPE line 1: the two bases are on different sequences')
    expect(() => parseBedpe('\nchrT\t1\t3\tchrT\t5\t6')).toThrow('BEDPE line 2: each end of a base pair must be one base')
    expect(() => parseBedpe('chrT\t1\t2\tchrT\t5\t6\tx\t500')).toThrow(
      'BEDPE line 1 (score): the probability must be a number from 0 to 1',
    )
    expect(() => parseBedpe('chrT\t1\t2\tchrT')).toThrow('BEDPE line 1: expected at least 6 columns')
  })
})

describe('BasePairAdapter with a subadapter', () => {
  const sub = new FixedAdapter([
    new SimpleFeature({
      uniqueId: 'plus',
      refName: 'chrT',
      start: 100,
      end: 108,
      strand: 1,
      name: 'hairpin',
      structure: '((..)).:',
    }),
    // as a GFF3 parser leaves it: attribute names lower case, and the WUSS
    // string split at its commas
    new SimpleFeature({
      uniqueId: 'minus',
      refName: 'chrT',
      start: 200,
      end: 210,
      strand: -1,
      name: 'reverse',
      ss_cons: ['<<<', '__>>>', ''],
    }),
    // a structure on a subfeature
    new SimpleFeature({
      uniqueId: 'gene',
      refName: 'chrT',
      start: 300,
      end: 320,
      name: 'gene',
      subfeatures: [{ uniqueId: 'rna', refName: 'chrT', start: 305, end: 311, name: 'rna', dot_bracket: 'A<..>a' }],
    }),
    new SimpleFeature({ uniqueId: 'plain', refName: 'chrT', start: 400, end: 410, name: 'no structure' }),
  ])

  it('makes the pairs of each structure, on either strand', async () => {
    const a = adapter({ subadapter: { type: 'FixedAdapter' } }, sub)
    expect(await a.getRefNames()).toEqual(['chrT'])
    const found = await features(a)
    expect(spans(found)).toEqual([
      // plus strand: character k is position 100 + k
      [100, 106],
      [101, 105],
      // minus strand: '<<<,__>>>,' read from position 209 down
      [201, 210],
      [202, 209],
      [203, 208],
      // the subfeature
      [305, 311],
      [306, 310],
    ])
    const hairpin = found.find((f) => f.get('start') === 100)!
    expect(hairpin.get('name')).toBe('hairpin: 101–106')
    expect(hairpin.get('strand')).toBe(1)
    expect(found.find((f) => f.get('start') === 201)!.get('strand')).toBe(-1)
  })

  it('serves only pairs that cross the region', async () => {
    const a = adapter({ subadapter: { type: 'FixedAdapter' } }, sub)
    expect(spans(await features(a, 'chrT', 103, 104))).toEqual([
      [100, 106],
      [101, 105],
    ])
  })

  it('can be limited to some attributes', async () => {
    const a = adapter({ subadapter: { type: 'FixedAdapter' }, structureAttributes: ['structure'] }, sub)
    expect(spans(await features(a))).toEqual([
      [100, 106],
      [101, 105],
    ])
  })

  it('combines with inline pairs', async () => {
    const config = { subadapter: { type: 'FixedAdapter' }, refName: 'chrT', pairs: [[500, 510, 0.3]] }
    expect(await features(adapter(config, sub))).toHaveLength(8)
    expect(await features(adapter({ ...config, minProbability: 0.5 }, sub))).toHaveLength(7)
  })

  it('names the feature whose structure is bad', async () => {
    const bad = new FixedAdapter([
      new SimpleFeature({ uniqueId: 'bad', refName: 'chrT', start: 0, end: 6, name: 'broken', structure: '((..).' }),
    ])
    await expect(features(adapter({ subadapter: { type: 'FixedAdapter' } }, bad))).rejects.toThrow(
      "broken (chrT:1-6): unmatched '(' at position 1 of the structure",
    )
  })
})

describe('basePairColor', () => {
  const feature = (data: Record<string, unknown>) => new SimpleFeature({ uniqueId: 'x', refName: 'chrT', start: 0, end: 2, ...data })

  it('shades arcs from light (improbable) to dark (certain)', () => {
    expect(probabilityColor(0)).toBe('rgb(204,227,253)')
    expect(probabilityColor(1)).toBe('rgb(14,61,126)')
    expect(basePairColor(feature({ score: 1 }))).toBe(probabilityColor(1))
    expect(basePairColor(feature({ score: 0.5 }))).toBe(probabilityColor(0.5))
  })

  it('uses the default, or the given, color for pairs without a probability', () => {
    expect(basePairColor(feature({}))).toBe(DEFAULT_ARC_COLOR)
    expect(basePairColor(feature({}), 'darkred')).toBe('darkred')
  })
})
