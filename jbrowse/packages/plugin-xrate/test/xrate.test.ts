// Runs the WebAssembly build of xrate (bin/xrate-web.wasm, from 'make wasm')
// as the adapter does, and checks the features of each kind of annotation.
import fs from 'node:fs'
import path from 'node:path'
import { pathToFileURL } from 'node:url'

import { describe, expect, it } from 'vitest'

import { XrateRunner } from '../src/xrate/xrate-runner.js'
import { type XrateTrackSettings, trackFeatures, xrateJob } from '../src/xrate'

const repo = path.resolve(__dirname, '../../../..')
const read = (file: string) => fs.readFileSync(path.join(repo, file), 'utf8')
const runner = new XrateRunner({
  moduleUrl: pathToFileURL(path.join(repo, 'bin/xrate-web.mjs')).href,
  wasmBinary: fs.readFileSync(path.join(repo, 'bin/xrate-web.wasm')),
})

async function features(settings: XrateTrackSettings) {
  const result = await runner.run(xrateJob(settings))
  return trackFeatures(settings, result, 'test')
}

describe('xrate annotations on the genome', () => {
  const mammals = read('tests/data/tree.stk')
  const conservation = read('grammars/conservation_phylohmm.eg')

  it('maps a wiggle track through the reference row', async () => {
    const { refName, features: f } = await features({
      alignment: mammals,
      grammar: conservation,
      annotation: 'wiggle',
      referenceRow: 'mouse',
      refName: 'chrT',
      start: 1001,
    })
    expect(refName).toBe('chrT')
    expect(f).toHaveLength(46)
    expect(f[0]).toMatchObject({ refName: 'chrT', start: 1000, end: 1001, type: 'Conservation' })
    expect(f[45]).toMatchObject({ start: 1045, end: 1046 })
    expect(f.every((x) => typeof x.score === 'number' && x.score > 0)).toBe(true)
  }, 30000)

  it('maps a #=GC annotation', async () => {
    const { features: f } = await features({
      alignment: mammals,
      grammar: conservation,
      annotation: 'gc:CONSERVATION',
      refName: 'chrT',
      start: 1,
    })
    expect(f.length).toBeGreaterThan(0)
    expect(f[0]).toMatchObject({ refName: 'chrT', start: 0, type: 'CONSERVATION' })
    expect(f.reduce((n, x) => n + x.end - x.start, 0)).toBe(46)
  }, 30000)

  it('reads coordinates from NAME/START-END row names, on either strand', async () => {
    const purine = read('data/xrate/Purine.stock')
    const { refName, features: f } = await features({
      alignment: purine,
      preset: 'pfold',
      annotation: 'gc:SS_cons',
      referenceRow: 'X83878.1/168-267',
    })
    expect(refName).toBe('X83878.1')
    expect(f.length).toBeGreaterThan(0)
    expect(Math.min(...f.map((x) => x.start))).toBeGreaterThanOrEqual(167)
    expect(Math.max(...f.map((x) => x.end))).toBeLessThanOrEqual(267)
    expect(new Set(f.map((x) => x.name))).toEqual(new Set(['<', '>']))
  }, 30000)

  it('reports xrate errors', async () => {
    await expect(
      features({ alignment: mammals, grammar: '(&scheme (car 5))', annotation: 'wiggle', refName: 'x', start: 1 }),
    ).rejects.toThrow(/car: not a pair/)
    await expect(
      features({ alignment: mammals, preset: 'rev', annotation: 'wiggle', refName: 'x', start: 1 }),
    ).rejects.toThrow(/xrate failed|wiggle/)
  }, 30000)
})
