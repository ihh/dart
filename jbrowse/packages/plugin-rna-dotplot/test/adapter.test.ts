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
import { PROBABILITY_COLOR, basePairProbabilityTrack, withProbabilityDisplay } from '../src/trackConfig'
import { FLANK, demo } from './purine.mjs'

function adapter(config: Record<string, unknown>) {
  return new BasePairProbabilityAdapter(configSchema.create({ type: 'BasePairProbabilityAdapter', ...config }))
}

function tempFile(name: string, text: string) {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'rna-dotplot-'))
  const file = path.join(dir, name)
  fs.writeFileSync(file, text)
  return { localPath: file, locationType: 'LocalPathLocation' }
}

const chrT = (start: number, end: number) => ({ refName: 'chrT', start, end, assemblyName: 'demo' })

describe('BasePairProbabilityAdapter', () => {
  const inline = { refName: 'chrT', pairs: [[100, 140, 0.98], [101, 139, 0.95], [102, 138], [104, 112, 0.05]] }

  it('serves inline pairs as 1 bp contact records at high zoom', async () => {
    const a = adapter(inline)
    expect(await a.getRefNames()).toEqual(['chrT'])
    expect(await a.getResolution(0.1)).toBe(1)
    const records = await a.getMultiRegionContactRecords([chrT(0, 200)], { bpPerPx: 0.1, resolution: 1 })
    expect(records).toHaveLength(4)
    expect(records).toContainEqual({ bin1: 100, bin2: 140, counts: 0.98, region1Idx: 0, region2Idx: 0 })
    expect(records).toContainEqual({ bin1: 102, bin2: 138, counts: 1, region1Idx: 0, region2Idx: 0 })
  })

  it('bins by the maximum when zoomed out, at the resolution the renderer is told', async () => {
    const a = adapter(inline)
    // 3 bp per pixel: 5 bp bins
    expect(await a.getResolution(3)).toBe(5)
    const records = await a.getMultiRegionContactRecords([chrT(0, 3000)], { bpPerPx: 3, resolution: 1 })
    // 101-139 (0.95) and 102-138 (1) share the bin (20, 27)
    expect(records).toHaveLength(3)
    expect(records).toEqual(
      expect.arrayContaining([
        { bin1: 20, bin2: 28, counts: 0.98, region1Idx: 0, region2Idx: 0 },
        { bin1: 20, bin2: 27, counts: 1, region1Idx: 0, region2Idx: 0 },
        { bin1: 20, bin2: 22, counts: 0.05, region1Idx: 0, region2Idx: 0 },
      ]),
    )
    // each "Coarser resolution" in the display's menu halves its resolution
    // setting: here 100 bp bins
    expect(await a.getMultiRegionContactRecords([chrT(0, 3000)], { bpPerPx: 3, resolution: 1 / 32 })).toEqual([
      { bin1: 1, bin2: 1, counts: 1, region1Idx: 0, region2Idx: 0 },
    ])
  })

  it('leaves out pairs below minProbability', async () => {
    const records = await adapter({ ...inline, minProbability: 0.96 }).getMultiRegionContactRecords([chrT(0, 200)], { bpPerPx: 0.1 })
    expect(records.map((r) => r.counts).sort()).toEqual([0.98, 1])
  })

  it('ignores other reference sequences', async () => {
    const a = adapter(inline)
    expect(await a.getMultiRegionContactRecords([{ refName: 'chrU', start: 0, end: 200 }], { bpPerPx: 0.1 })).toEqual([])
    expect(await firstValueFrom(a.getFeatures({ refName: 'chrU', start: 0, end: 200 }).pipe(toArray()))).toEqual([])
  })

  it('normalizes i > j and rejects i = j, with a clear error', async () => {
    const swapped = await adapter({ refName: 'chrT', pairs: [[140, 100, 0.5]] }).getMultiRegionContactRecords([chrT(0, 200)], { bpPerPx: 0.1 })
    expect(swapped).toEqual([{ bin1: 100, bin2: 140, counts: 0.5, region1Idx: 0, region2Idx: 0 }])
    await expect(adapter({ refName: 'chrT', pairs: [[7, 7]] }).getRefNames()).rejects.toThrow('a base cannot pair with itself')
    await expect(adapter({ pairs: [[1, 7]] }).getRefNames()).rejects.toThrow('set refName')
  })

  it('reads BEDPE files, keeping only refName if it is set', async () => {
    const pairsLocation = tempFile('pairs.bedpe', 'chrT\t100\t101\tchrT\t140\t141\tp\t0.9\nchrU\t5\t6\tchrU\t9\t10\tq\t0.4\n')
    const both = adapter({ pairsLocation })
    expect((await both.getRefNames()).sort()).toEqual(['chrT', 'chrU'])
    expect(await both.getMultiRegionContactRecords([{ refName: 'chrU', start: 0, end: 20 }], { bpPerPx: 0.1 })).toEqual([
      { bin1: 5, bin2: 9, counts: 0.4, region1Idx: 0, region2Idx: 0 },
    ])
    const one = adapter({ pairsLocation, refName: 'chrT' })
    expect(await one.getRefNames()).toEqual(['chrT'])
    expect(await one.getHeader()).toEqual({ basePairs: 1, refNames: ['chrT'] })
  })

  it('reads ViennaRNA dot plots, placed on the genome by start', async () => {
    const dotPlotLocation = tempFile('rna_dp.ps', '%!PS\n1 9 0.9 ubox\n2 8 0.5 ubox\n1 9 0.95 lbox\n')
    const records = await adapter({ refName: 'chrT', start: 1001, dotPlotLocation }).getMultiRegionContactRecords([chrT(900, 1100)], { bpPerPx: 0.1 })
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

  it('reports no feature density, so that the Hi-C display never refuses to draw', async () => {
    expect(await adapter(inline).getMultiRegionFeatureDensityStats([chrT(0, 1e6)])).toEqual({ featureDensity: 0 })
  })

  it('serves the demo riboswitch, binned when zoomed out', async () => {
    const { sequence, pairs } = demo()
    const a = adapter({ refName: 'chrT', pairs })
    const riboswitch = chrT(FLANK, FLANK + 100)
    expect(await a.getMultiRegionContactRecords([riboswitch], { bpPerPx: 0.1 })).toHaveLength(pairs.length)
    const zoomedOut = await a.getMultiRegionContactRecords([chrT(0, sequence.length)], { bpPerPx: 5 })
    expect(zoomedOut.length).toBeLessThan(pairs.length / 2)
    expect(Math.max(...zoomedOut.map((r) => r.counts))).toBe(Math.max(...pairs.map(([, , p]) => p)))
  })
})

describe('track configuration', () => {
  it('gives base-pair probability tracks the probability color', () => {
    const track = basePairProbabilityTrack({ trackId: 't', name: 'T', assemblyName: 'demo', refName: 'chrT', pairs: [[1, 9, 0.5]] })
    expect(track).toEqual({
      type: 'HicTrack',
      trackId: 't',
      name: 'T',
      assemblyNames: ['demo'],
      adapter: { type: 'BasePairProbabilityAdapter', refName: 'chrT', pairs: [[1, 9, 0.5]] },
      displays: [{ type: 'LinearHicDisplay', renderer: { type: 'HicRenderer', color: PROBABILITY_COLOR } }],
    })
    const minimal = { type: 'HicTrack', trackId: 't', adapter: { type: 'BasePairProbabilityAdapter' } }
    expect(withProbabilityDisplay(minimal)).toEqual({ ...minimal, displays: track.displays })
  })

  it('keeps display settings and a color given in the config, and leaves .hic tracks alone', () => {
    const custom = {
      type: 'HicTrack',
      trackId: 't',
      adapter: { type: 'BasePairProbabilityAdapter' },
      displays: [{ type: 'LinearHicDisplay', displayId: 't-1', height: 500, renderer: { type: 'HicRenderer', color: 'blue' } }],
    }
    expect(withProbabilityDisplay(custom)).toEqual(custom)
    const height = { ...custom, displays: [{ type: 'LinearHicDisplay', displayId: 't-1', height: 500 }] }
    expect(withProbabilityDisplay(height).displays).toEqual([
      { type: 'LinearHicDisplay', displayId: 't-1', height: 500, renderer: { type: 'HicRenderer', color: PROBABILITY_COLOR } },
    ])
    const hic = { type: 'HicTrack', trackId: 'h', adapter: { type: 'HicAdapter', uri: 'x.hic' } }
    expect(withProbabilityDisplay(hic)).toBe(hic)
  })
})
