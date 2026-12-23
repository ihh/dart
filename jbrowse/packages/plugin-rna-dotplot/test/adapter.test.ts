// BasePairProbabilityAdapter as JBrowse's Hi-C track uses it, and the track
// configuration that goes with it.
import fs from 'node:fs'
import os from 'node:os'
import path from 'node:path'

import { firstValueFrom } from 'rxjs'
import { toArray } from 'rxjs/operators'
import { describe, expect, it } from 'vitest'

import BasePairProbabilityAdapter from '../src/BasePairProbabilityAdapter/BasePairProbabilityAdapter'
import configSchema from '../src/BasePairProbabilityAdapter/configSchema'
import { PROBABILITY_COLOR, withProbabilityDisplay } from '../src/trackConfig'
import { FLANK, demo } from './purine.mjs'

import type { Region } from '@jbrowse/core/util/types'

function adapter(config: Record<string, unknown>) {
  return new BasePairProbabilityAdapter(configSchema.create({ type: 'BasePairProbabilityAdapter', ...config }))
}

function tempFile(name: string, text: string) {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'rna-dotplot-'))
  const file = path.join(dir, name)
  fs.writeFileSync(file, text)
  return { localPath: file, locationType: 'LocalPathLocation' }
}

// the contacts of every matrix the adapter returns, one object each
async function contacts(a: BasePairProbabilityAdapter, region: Region, resolution = 1) {
  const { pairs, numContacts } = await a.getMultiRegionContactRecords([region], { resolution })
  const found = pairs.flatMap(({ region1Idx, region2Idx, bin1, bin2, counts }) =>
    [...bin1].map((bin, k) => ({ bin1: bin, bin2: bin2[k]!, counts: Math.round(counts[k]! * 1000) / 1000, region1Idx, region2Idx })),
  )
  expect(numContacts).toBe(found.length)
  return found
}

const chrT = (start: number, end: number) => ({ refName: 'chrT', start, end, assemblyName: 'demo' })

describe('BasePairProbabilityAdapter', () => {
  const inline = { refName: 'chrT', pairs: [[100, 140, 0.98], [101, 139, 0.95], [102, 138], [104, 112, 0.05]] }

  it('serves inline pairs as 1 bp contact records at high zoom', async () => {
    const a = adapter(inline)
    expect(await a.getRefNames()).toEqual(['chrT'])
    const records = await contacts(a, chrT(0, 200))
    expect(records).toHaveLength(4)
    expect(records).toContainEqual({ bin1: 100, bin2: 140, counts: 0.98, region1Idx: 0, region2Idx: 0 })
    expect(records).toContainEqual({ bin1: 102, bin2: 138, counts: 1, region1Idx: 0, region2Idx: 0 })
  })

  it('offers the Hi-C display its bin sizes, and no normalization', async () => {
    const { norms, resolutions } = await adapter(inline).getHeader()
    expect(norms).toEqual(['NONE'])
    expect(resolutions.slice(0, 3)).toEqual([1, 5, 10])
  })

  it('bins by the maximum at the bin size the display picks', async () => {
    const a = adapter(inline)
    const records = await contacts(a, chrT(0, 3000), 5)
    // 101-139 (0.95) and 102-138 (1) share the bin (20, 27)
    expect(records).toHaveLength(3)
    expect(records).toEqual(
      expect.arrayContaining([
        { bin1: 20, bin2: 28, counts: 0.98, region1Idx: 0, region2Idx: 0 },
        { bin1: 20, bin2: 27, counts: 1, region1Idx: 0, region2Idx: 0 },
        { bin1: 20, bin2: 22, counts: 0.05, region1Idx: 0, region2Idx: 0 },
      ]),
    )
    expect(await contacts(a, chrT(0, 3000), 100)).toEqual([{ bin1: 1, bin2: 1, counts: 1, region1Idx: 0, region2Idx: 0 }])
  })

  it('leaves out pairs below minProbability', async () => {
    const records = await contacts(adapter({ ...inline, minProbability: 0.96 }), chrT(0, 200))
    expect(records.map((r) => r.counts).sort()).toEqual([0.98, 1])
  })

  it('ignores other reference sequences', async () => {
    const a = adapter(inline)
    expect(await contacts(a, { ...chrT(0, 200), refName: 'chrU' })).toEqual([])
    expect(await firstValueFrom(a.getFeatures({ ...chrT(0, 200), refName: 'chrU' }).pipe(toArray()))).toEqual([])
  })

  it('normalizes i > j and rejects i = j, with a clear error', async () => {
    const swapped = await contacts(adapter({ refName: 'chrT', pairs: [[140, 100, 0.5]] }), chrT(0, 200))
    expect(swapped).toEqual([{ bin1: 100, bin2: 140, counts: 0.5, region1Idx: 0, region2Idx: 0 }])
    await expect(adapter({ refName: 'chrT', pairs: [[7, 7]] }).getRefNames()).rejects.toThrow('a base cannot pair with itself')
    await expect(adapter({ pairs: [[1, 7]] }).getRefNames()).rejects.toThrow('set refName')
  })

  it('reads BEDPE files, keeping only refName if it is set', async () => {
    const pairsLocation = tempFile('pairs.bedpe', 'chrT\t100\t101\tchrT\t140\t141\tp\t0.9\nchrU\t5\t6\tchrU\t9\t10\tq\t0.4\n')
    const both = adapter({ pairsLocation })
    expect((await both.getRefNames()).sort()).toEqual(['chrT', 'chrU'])
    expect(await contacts(both, { ...chrT(0, 20), refName: 'chrU' })).toEqual([
      { bin1: 5, bin2: 9, counts: 0.4, region1Idx: 0, region2Idx: 0 },
    ])
    const one = adapter({ pairsLocation, refName: 'chrT' })
    expect(await one.getRefNames()).toEqual(['chrT'])
  })

  it('reads ViennaRNA dot plots, placed on the genome by start', async () => {
    const dotPlotLocation = tempFile('rna_dp.ps', '%!PS\n1 9 0.9 ubox\n2 8 0.5 ubox\n1 9 0.95 lbox\n')
    const records = await contacts(adapter({ refName: 'chrT', start: 1001, dotPlotLocation }), chrT(900, 1100))
    expect(records.map(({ bin1, bin2 }) => [bin1, bin2])).toEqual([[1000, 1008], [1001, 1007]])
    expect(records[0]!.counts).toBeCloseTo(0.81)
  })

  it('serves each pair as a feature too', async () => {
    const features = await firstValueFrom(adapter(inline).getFeatures(chrT(110, 120)).pipe(toArray()))
    expect(features.map((f) => [f.get('start'), f.get('end'), f.get('score')])).toEqual([
      [100, 141, 0.98],
      [101, 140, 0.95],
      [102, 139, 1],
      [104, 113, 0.05],
    ])
  })

  it('serves the demo riboswitch, binned when zoomed out', async () => {
    const { sequence, pairs } = demo()
    const a = adapter({ refName: 'chrT', pairs })
    const riboswitch = chrT(FLANK, FLANK + 100)
    expect(await contacts(a, riboswitch)).toHaveLength(pairs.length)
    const zoomedOut = await contacts(a, chrT(0, sequence.length), 10)
    expect(zoomedOut.length).toBeLessThan(pairs.length / 2)
    expect(Math.max(...zoomedOut.map((r) => r.counts))).toBe(Math.max(...pairs.map(([, , p]) => p)))
  })
})

describe('track configuration', () => {
  it('gives base-pair probability tracks the probability color', () => {
    const minimal = { type: 'HicTrack', trackId: 't', adapter: { type: 'BasePairProbabilityAdapter' } }
    expect(withProbabilityDisplay(minimal)).toEqual({
      ...minimal,
      displays: [{ type: 'LinearHicDisplay', legend: { show: true }, encoding: { color: PROBABILITY_COLOR } }],
    })
  })

  it("leaves a setting the track's displayDefaults gives for JBrowse to fold in", () => {
    const track = {
      type: 'HicTrack',
      trackId: 't',
      adapter: { type: 'BasePairProbabilityAdapter' },
      displayDefaults: { height: 500, legend: { show: false }, encoding: { color: { scale: { type: 'symlog', scheme: 'viridis' } } } },
    }
    expect(withProbabilityDisplay(track).displays).toEqual([{ type: 'LinearHicDisplay' }])
    const some = { ...track, displayDefaults: { height: 500 } }
    expect(withProbabilityDisplay(some).displays).toEqual([
      { type: 'LinearHicDisplay', legend: { show: true }, encoding: { color: PROBABILITY_COLOR } },
    ])
  })

  it('keeps display settings and a color given in the config, and leaves .hic tracks alone', () => {
    const custom = {
      type: 'HicTrack',
      trackId: 't',
      adapter: { type: 'BasePairProbabilityAdapter' },
      displays: [{ type: 'LinearHicDisplay', displayId: 't-1', height: 500, legend: { show: false }, encoding: { color: { scale: { scheme: 'viridis' } } } }],
    }
    expect(withProbabilityDisplay(custom)).toEqual(custom)
    const height = { ...custom, displays: [{ type: 'LinearHicDisplay', displayId: 't-1', height: 500 }] }
    expect(withProbabilityDisplay(height).displays).toEqual([
      { type: 'LinearHicDisplay', displayId: 't-1', height: 500, legend: { show: true }, encoding: { color: PROBABILITY_COLOR } },
    ])
    const hic = { type: 'HicTrack', trackId: 'h', adapter: { type: 'HicAdapter', uri: 'x.hic' } }
    expect(withProbabilityDisplay(hic)).toBe(hic)
  })
})
