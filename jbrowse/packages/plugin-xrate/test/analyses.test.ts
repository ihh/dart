// The built-in analyses, run on real alignments with the WebAssembly build of
// xrate (bin/xrate-web.wasm, from 'make wasm'), as the plugin runs them.
import fs from 'node:fs'
import path from 'node:path'
import { pathToFileURL } from 'node:url'

import { describe, expect, it } from 'vitest'

import { findAnalysis } from '../src/analyses'
import { parseAlignment, referencePositions, toStockholm } from '../src/core/alignment'
import { parseRowName } from '../src/core/annotations'
import { runAnalysis } from '../src/core/analysis'
import { MemoryStore, cachedExecutor } from '../src/core/cache'
import { rowPairs } from '../src/core/structure'
import { XrateRunner } from '../src/xrate/xrate-runner.js'

import type { Reference } from '../src/core/alignment'
import type { Executor, Progress } from '../src/core/run'
import type { AnalysisResult, ResultTrack } from '../src/core/results'

const repo = path.resolve(__dirname, '../../../..')
const read = (file: string) => fs.readFileSync(path.join(repo, file), 'utf8')
const runner = new XrateRunner({
  moduleUrl: pathToFileURL(path.join(repo, 'bin/xrate-web.mjs')).href,
  wasmBinary: fs.readFileSync(path.join(repo, 'bin/xrate-web.wasm')),
})
const jobs: string[][] = []
const run: Executor = (job) => {
  jobs.push(job.args)
  return runner.run(job)
}

function referenceFor(alignment: ReturnType<typeof parseAlignment>): Reference {
  const row = alignment.names[0]!
  return { row, ...parseRowName(row)! }
}

function track(result: AnalysisResult, id: string): ResultTrack {
  const found = result.tracks.find((t) => t.id === id)
  if (!found) throw new Error(`no track ${id}`)
  return found
}

describe('RNA secondary structure (Pfold)', async () => {
  const analysis = await findAnalysis('rna-structure').load()
  const purine = parseAlignment(read('data/xrate/Purine.stock'))
  const reference = referenceFor(purine)

  it('predicts the structure the native program predicts', async () => {
    jobs.length = 0
    const result = await runAnalysis(analysis, { alignment: purine, reference }, {}, { run })
    // one job: the alignment has a tree and fits in one window
    expect(jobs).toHaveLength(1)
    expect(jobs[0]).toEqual(['-g', 'pfold.eg', '-l', '200', '-pp', '-mpp', '0.05', '-wig', 'annotation.wig', 'alignment.stk'])
    const native = await runner.run({
      args: ['-g', 'pfold.eg', 'alignment.stk'],
      files: { 'pfold.eg': read('grammars/pfold.eg'), 'alignment.stk': toStockholm(purine) },
    })
    const nativeRow = /#=GC PFOLD\s+(\S+)/.exec(native.stdout)![1]!
    const arcs = track(result, 'pairs')
    if (arcs.kind !== 'basePairs') throw new Error('expected base pairs')
    expect(arcs.pairs.length).toBe(rowPairs(nativeRow).length)
    expect(arcs.pairs.length).toBeGreaterThanOrEqual(15)
    // the reference row is X83878.1/168-267
    expect(arcs.refName).toBe('X83878.1')
    for (const [i, j, p] of arcs.pairs) {
      expect(i).toBeLessThan(j)
      expect(i).toBeGreaterThanOrEqual(167)
      expect(j).toBeLessThan(267)
      expect(p).toBeGreaterThan(0)
      expect(p).toBeLessThanOrEqual(1)
    }
    // most of the predicted pairs are confident
    expect(arcs.pairs.filter(([, , p]) => p! > 0.5).length).toBeGreaterThan(arcs.pairs.length / 2)
  })

  it('gives base-pair probabilities, pairing probabilities and structured regions', async () => {
    const result = await runAnalysis(analysis, { alignment: purine, reference }, {}, { run })
    const probabilities = track(result, 'pair-probabilities')
    if (probabilities.kind !== 'basePairs') throw new Error('expected base pairs')
    expect(probabilities.show).toBe('probabilities')
    expect(probabilities.pairs.every(([, , p]) => p! >= 0.05 && p! <= 1)).toBe(true)
    const paired = track(result, 'paired')
    if (paired.kind !== 'values') throw new Error('expected values')
    expect(paired.values.every((v) => v === null || (v >= 0 && v <= 1))).toBe(true)
    const structures = track(result, 'structures')
    if (structures.kind !== 'features') throw new Error('expected features')
    expect(structures.features.length).toBeGreaterThanOrEqual(1)
    const [region] = structures.features
    expect(region!.structure).toMatch(/^[.()]+$/)
    expect((region!.structure as string).length).toBe((region!.sequence as string).length)
    expect(region!.strand).toBe(1)
    expect(result.files['alignment.stk']).toMatch(/^# STOCKHOLM/)
    expect(result.commands[0]!.command).toMatch(/^xrate -g pfold.eg -l 200 -pp/)
  })

  it('analyses the reverse complement on request', async () => {
    const result = await runAnalysis(analysis, { alignment: purine, reference }, { strand: 'reverse' }, { run })
    const structures = track(result, 'structures')
    if (structures.kind !== 'features') throw new Error('expected features')
    // the reverse complement of a riboswitch has no conserved structure to
    // speak of, but whatever is found is on the other strand
    for (const feature of structures.features) expect(feature.strand).toBe(-1)
  })

  it('estimates a tree when the alignment has none', async () => {
    jobs.length = 0
    const noTree = { ...purine, tree: undefined }
    const result = await runAnalysis(analysis, { alignment: noTree, reference }, {}, { run })
    expect(jobs).toHaveLength(2)
    expect(jobs[0]).toEqual(['-g', 'jukescantor.eg', '-nj', '-obl', '-noa', 'alignment.stk'])
    expect(result.files['alignment.stk']).toMatch(/#=GF NH/)
  })

  it('agrees, in windows, with a run on the whole alignment', async () => {
    const lysine = parseAlignment(read('data/xrate/Lysine.stock'))
    const lysineReference = referenceFor(lysine)
    const whole = await runAnalysis(analysis, { alignment: lysine, reference: lysineReference }, { maxSpan: 30 }, { run })
    jobs.length = 0
    const windowed = await runAnalysis(analysis, { alignment: lysine, reference: lysineReference }, { maxSpan: 30, window: 100 }, { run })
    expect(jobs.length).toBeGreaterThan(1)
    const pairs = (result: AnalysisResult) => {
      const t = track(result, 'pairs')
      if (t.kind !== 'basePairs') throw new Error('expected base pairs')
      return new Set(t.pairs.map(([i, j]) => `${i}:${j}`))
    }
    const a = pairs(whole)
    const b = pairs(windowed)
    const shared = [...a].filter((p) => b.has(p)).length
    expect(a.size).toBeGreaterThan(10)
    // windows see less context, so they need not agree exactly
    expect(shared / Math.max(a.size, b.size)).toBeGreaterThan(0.7)
  })

  it('shows windows as they finish, and reuses saved results', async () => {
    const lysine = parseAlignment(read('data/xrate/Lysine.stock'))
    const input = { alignment: lysine, reference: referenceFor(lysine) }
    const params = { maxSpan: 30, window: 100 }
    const store = new MemoryStore()
    const cached = cachedExecutor(run, store, { build: 'test' })
    const partials: AnalysisResult[] = []
    let progress: Progress = { done: 0, total: 0, cached: 0 }
    const first = await runAnalysis(analysis, input, params, {
      run: cached,
      partial: (result) => partials.push(result),
      progress: (p) => (progress = p),
    })
    const pairKeys = (result: AnalysisResult) => {
      const t = track(result, 'pairs')
      if (t.kind !== 'basePairs') throw new Error('expected base pairs')
      return t.pairs.map(([i, j]) => `${i}:${j}`)
    }
    // a partial result after every window but the last, each with the pairs
    // of the final result that the windows done so far own
    expect(progress).toEqual({ done: progress.total, total: progress.total, cached: 0 })
    expect(partials).toHaveLength(progress.total - 1)
    const final = new Set(pairKeys(first))
    let previous = 0
    for (const partial of partials) {
      const keys = pairKeys(partial)
      expect(keys.every((key) => final.has(key))).toBe(true)
      expect(keys.length).toBeGreaterThanOrEqual(previous)
      previous = keys.length
    }
    // the same analysis again: every job comes from the store
    const before = jobs.length
    const second = await runAnalysis(analysis, input, params, { run: cached, progress: (p) => (progress = p) })
    expect(jobs.length).toBe(before)
    expect(progress.cached).toBe(progress.total)
    expect(second.tracks).toEqual(first.tracks)
    // a changed parameter reruns every window (its command line differs)
    await runAnalysis(analysis, input, { ...params, minProbability: 0.1 }, { run: cached })
    expect(jobs.length).toBe(before + progress.total)
  })
})

describe('RNA structure in coding regions (XDecoder)', async () => {
  const analysis = await findAnalysis('xdecoder').load()
  const purine = parseAlignment(read('data/xrate/Purine.stock'))
  const reference = referenceFor(purine)

  it('annotates structure, reading frame and rate class', async () => {
    const result = await runAnalysis(analysis, { alignment: purine, reference }, { maxSpan: 30 }, { run })
    const ids = result.tracks.map((t) => t.id)
    expect(ids).toEqual(['pairs', 'pair-probabilities', 'structures', 'pairing', 'frame', 'rate'])
    const frame = track(result, 'frame')
    if (frame.kind !== 'features') throw new Error('expected features')
    expect(frame.features.length).toBeGreaterThan(0)
    for (const f of frame.features) expect(['frame 0', 'frame 1', 'frame 2']).toContain(f.name)
    const rate = track(result, 'rate')
    if (rate.kind !== 'values') throw new Error('expected values')
    expect(rate.values.every((v) => v === null || [1, 2, 3, 4].includes(v))).toBe(true)
    const pairing = track(result, 'pairing')
    if (pairing.kind !== 'values') throw new Error('expected values')
    expect(pairing.values.filter((v) => v !== null).length).toBeGreaterThan(90)
  })

  it('annotates what the program annotates when run directly', async () => {
    jobs.length = 0
    const result = await runAnalysis(analysis, { alignment: purine, reference }, { maxSpan: 30 }, { run })
    // one window, so the merged result has to be the whole-alignment result
    expect(jobs).toHaveLength(1)
    const direct = await runner.run({
      args: jobs[0]!.filter((a) => a !== '-wig' && a !== 'annotation.wig'),
      files: { 'XDecoder.eg': read('grammars/XDecoder.eg'), 'alignment.stk': toStockholm(purine) },
    })
    const row = (tag: string) => new RegExp(`#=GC ${tag}\\s+(\\S+)`).exec(direct.stdout)?.[1] ?? ''
    // the genome position of each alignment column, which is not the column
    // number: the reference row has gaps
    const position = referencePositions(purine, reference)
    // every pair of the directly-run structure, and no other
    const arcs = track(result, 'pairs')
    if (arcs.kind !== 'basePairs') throw new Error('expected base pairs')
    expect(arcs.pairs.length).toBeGreaterThan(0)
    expect(arcs.pairs.map(([i, j]) => `${i}-${j}`).sort()).toEqual(
      rowPairs(row('SS_cons')).map(({ i, j }) => `${position[i]}-${position[j]}`).sort(),
    )
    // and, at every column, the reading frame that the program's codon
    // positions give: the frame is the phase of the codon's first base, so a
    // column holding the xth base of a codon at position p is in frame p - x
    const codon = row('RdFrame')
    expect(codon).not.toBe('')
    const frame = track(result, 'frame')
    if (frame.kind !== 'features') throw new Error('expected features')
    expect(frame.features.length).toBeGreaterThan(0)
    let checked = 0
    for (const f of frame.features)
      for (let c = f.firstColumn - 1; c < f.lastColumn; c++) {
        // a column where the reference is gapped carries no genome position, so
        // it is in no frame; a run of one frame may span one
        if (position[c]! < 0 || codon[c] === '.') continue
        expect(`frame ${(((position[c]! - Number(codon[c])) % 3) + 3) % 3}`).toBe(f.name)
        checked++
      }
    expect(checked).toBeGreaterThan(90)
  })

  it('holds the reading frame to a coding region it is given', async () => {
    jobs.length = 0
    // a coding region over the first 30 positions of the reference, starting on
    // the first base of a codon: every column of it is then in frame 167 mod 3
    const result = await runAnalysis(
      analysis,
      { alignment: purine, reference, codingRegions: [{ start: 167, end: 197 }] },
      { maxSpan: 30 },
      { run },
    )
    // xrate is told to read the frame from the row, and stops if it is missing
    expect(jobs[0]).toContain('-cn')
    expect(jobs[0]).toContain('RdFrame')
    const frame = track(result, 'frame')
    if (frame.kind !== 'features') throw new Error('expected features')
    const inRegion = frame.features.filter((f) => f.start >= 167 && f.end <= 197)
    expect(inRegion.length).toBeGreaterThan(0)
    for (const f of inRegion) expect(f.name).toBe(`frame ${167 % 3}`)
    // and the frame outside it is still the grammar's own
    expect(frame.features.some((f) => f.start >= 197 && f.name !== `frame ${167 % 3}`)).toBe(true)
  })

  it('fits the rate classes before annotating, when asked', async () => {
    const result = await runAnalysis(
      analysis,
      { alignment: purine, reference },
      { maxSpan: 20, train: true, trainWindows: 1, trainColumns: 60 },
      { run },
    )
    // the fitted grammar is among the run's files, and the summary says what
    // it was fitted on
    const trained = Object.keys(result.files ?? {}).find((f) => f.endsWith('-trained.eg'))
    expect(trained).toBeDefined()
    const summary = result.summary.find((item) => item.label === 'Trained on')
    expect(summary?.value).toBe('1 window')
    // the four rate-class multipliers are what moves; the 16 pairing
    // probabilities are a const-pgroup and stay as RNA-Decoder published them
    const grammar = result.files![trained!]!
    const multipliers = [...grammar.matchAll(/\(rateClassMul\d\s+([\d.eE+-]+)\)/g)].map((m) => Number(m[1]))
    expect(multipliers.length).toBe(4)
    expect(multipliers.some((v, i) => v !== [3, 0.2, 1, 1][i])).toBe(true)
    const pairing2 = [...grammar.matchAll(/\(PP([acgu]{2})\s+([\d.eE+-]+)\)/g)].slice(0, 16).map((m) => Number(m[2]))
    expect(pairing2.reduce((a, b) => a + b, 0)).toBeCloseTo(1, 3)
    // and it still annotates
    expect(result.tracks.map((t) => t.id)).toEqual(['pairs', 'pair-probabilities', 'structures', 'pairing', 'frame', 'rate'])
  })
})
