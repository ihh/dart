// Conserved and accelerated regions, on an alignment simulated from the
// analysis's own grammar: the truth is the #=GC RATE row xrate wrote beside
// the simulation, and the test measures how much of it comes back.
import { describe, expect, it } from 'vitest'

import { findAnalysis } from '../src/analyses'
import { runAnalysis } from '../src/core/analysis'
import { grammarParameters } from '../src/core/xrateOutput'
import {
  accuracy,
  auc,
  meanWhere,
  read,
  recordingExecutor,
  setDefines,
  setParams,
  simulate,
  xrateRunner,
} from './simulate'

import type { AnalysisResult, ResultTrack } from '../src/core/results'

const runner = xrateRunner()
const { run, jobs } = recordingExecutor(runner)

function track(result: AnalysisResult, id: string): ResultTrack {
  const found = result.tracks.find((t) => t.id === id)
  if (!found) throw new Error(`no track ${id}`)
  return found
}
const values = (result: AnalysisResult, id: string) => {
  const found = track(result, id)
  if (found.kind !== 'values') throw new Error(`track ${id} is not values`)
  return found.values
}

// Which of the five classes are conserved, neutral and accelerated: the
// grammar's rates are 0.1, 0.3, 1, 3 and 10, with class 3 neutral.
const GROUP: Record<string, string> = { 1: 'C', 2: 'C', 3: 'N', 4: 'A', 5: 'A' }

describe('Conserved and accelerated regions', async () => {
  const analysis = await findAnalysis('conservation').load()
  // 1,000 columns of 12 sequences, simulated with a neutral model and
  // transition probabilities that differ from the grammar's starting values,
  // as tests/tools/validate-analysis.pl does
  const truth = { PI_A: 0.3, PI_C: 0.2, PI_G: 0.2, PI_T: 0.3, KAPPA: 4, MU: 1, STAY: 0.97, EXPECTED_LENGTH: 1000 }
  const q = { q1: 0.1, q2: 0.2, q3: 0.4, q4: 0.2, q5: 0.1 }
  const simulation = await simulate(runner, {
    grammar: setParams(setDefines(read('grammars/analyses/conservation-acceleration.eg'), truth), q),
    tree: 'tests/data/tree12.nh',
    columns: 1000,
    seed: 1,
  })
  const trueRate = simulation.truth.RATE!
  const result = await runAnalysis(analysis, simulation, {}, { run })
  const item = (r: AnalysisResult, label: string) => r.summary.find((x) => x.label === label)!
  // the class of each column, rebuilt from the features, which are runs of one
  const rateRow = (r: AnalysisResult) => {
    const rate = track(r, 'rate')
    if (rate.kind !== 'features') throw new Error('expected features')
    const called = new Array<string>(1000).fill('.')
    for (const feature of rate.features) {
      for (let p = feature.start; p < feature.end; p++) called[p] = String(feature.label)
    }
    return called.join('')
  }

  it('simulated an alignment whose columns are in known rate classes', () => {
    expect(trueRate).toHaveLength(1000)
    expect(new Set(trueRate)).toEqual(new Set(['1', '2', '3', '4', '5']))
  })

  it('runs the two stages and annotates, in that order', () => {
    expect(jobs.map((args) => args.filter((a) => a.endsWith('.eg')))).toEqual([
      ['neutral-hky85.eg', 'trained.eg'],
      ['conservation-acceleration.eg', 'trained.eg'],
      ['conservation-acceleration-trained.eg'],
    ])
    // the whole alignment fits in one window, so the annotation is exact
    expect(result.summary[1]).toEqual({ label: 'Windows', value: 1, detail: 'exact: the whole alignment was run in one piece' })
  })

  it('recovers the class of almost every column', () => {
    const rate = track(result, 'rate')
    if (rate.kind !== 'features') throw new Error('expected features')
    const row = rateRow(result)
    // native xrate on this alignment: 0.952 by class, 0.981 by group
    expect(accuracy(trueRate, row)).toBeGreaterThan(0.9)
    expect(accuracy(trueRate, row, (label) => GROUP[label] ?? label)).toBeGreaterThan(0.95)
    expect(rate.features.every((f) => ['1', '2', '3', '4', '5'].includes(String(f.label)))).toBe(true)
    // the slowest and fastest classes are not always told apart from their
    // neighbours (native xrate confuses 1 with 2 here too), but conserved,
    // neutral and accelerated segments all appear, named by their rate
    expect(rate.features.some((f) => /^Conserved/.test(String(f.name)))).toBe(true)
    expect(rate.features.some((f) => /^Neutral/.test(String(f.name)))).toBe(true)
    expect(rate.features.some((f) => /^Accelerated/.test(String(f.name)))).toBe(true)
  })

  it('separates the classes with its Conserved and Accelerated tracks', () => {
    const conserved = values(result, 'conserved')
    const accelerated = values(result, 'accelerated')
    expect(conserved).toHaveLength(1000)
    expect(conserved.every((v) => v === null || (v >= 0 && v <= 1.05))).toBe(true)
    expect(auc(conserved, [...trueRate].map((c) => GROUP[c] === 'C'))).toBeGreaterThan(0.95)
    expect(auc(accelerated, [...trueRate].map((c) => GROUP[c] === 'A'))).toBeGreaterThan(0.95)
  })

  it('gives a posterior mean rate that follows the true rate', () => {
    const mean = values(result, 'mean-rate')
    const byClass = [1, 2, 3, 4, 5].map((k) => meanWhere(mean, trueRate, (c) => c === String(k)))
    // the true rates are 0.1 0.3 1 3 10; the posterior mean is pulled towards
    // the middle, but it is monotonic and the ends are far apart
    expect(byClass.every((x, k) => k === 0 || x > byClass[k - 1]!)).toBe(true)
    expect(byClass[0]!).toBeLessThan(0.6)
    expect(byClass[2]!).toBeGreaterThan(0.7)
    expect(byClass[2]!).toBeLessThan(1.5)
    expect(byClass[4]!).toBeGreaterThan(6)
  })

  it('fits the probability of staying in a class, and says so', () => {
    const trained = result.files['conservation-acceleration-trained.eg']!
    const stay = grammarParameters(trained).stay!
    // the truth is 0.97, and the grammar's starting value 0.98
    expect(stay).toBeGreaterThan(0.95)
    expect(stay).toBeLessThan(0.99)
    expect(stay).not.toBe(0.98)
    const labels = result.summary.map((item) => item.label)
    expect(labels).toContain('Neutral model')
    expect(labels).toContain('Class frequencies')
    expect(labels).toContain('Staying in a class')
    expect(labels).toContain('Log-likelihood')
    expect(String(result.summary.find((i) => i.label === 'Most likely class')!.value)).toMatch(/conserved.*neutral.*accelerated/)
  })

  it('offers the grammars and the alignment it used for download', () => {
    expect(result.files['neutral-hky85.eg']).toMatch(/NeutralHKY85/)
    expect(result.files['neutral-hky85-trained.eg']).toMatch(/\(kappa /)
    expect(result.files['conservation-acceleration.eg']).toMatch(/&define KAPPA/)
    expect(result.files['alignment.stk']).toMatch(/^# STOCKHOLM/)
    expect(result.commands.map((c) => c.label)).toEqual(['Fit the neutral model', 'Fit the rate classes', 'Annotate the rate classes'])
  })

  it('sizes its windows from the grammar it fitted, and says what they are worth', async () => {
    // a window smaller than the alignment: the overlap comes from the fitted
    // mixing rate, which is near 0.979 here, so the context for 0.01 is
    // ln(100)/ln(1/0.979) = about 217 columns each side, and 800 columns is
    // wide enough to hold both of those and a core
    const windowed = await runAnalysis(analysis, simulation, { window: 900 }, { run })
    const windows = item(windowed, 'Windows')
    const tolerance = item(windowed, 'Window tolerance')
    expect(Number(windows.value)).toBeGreaterThan(1)
    expect(windows.detail).toMatch(/columns of context/)
    expect(Number(tolerance.value)).toBeLessThanOrEqual(0.0125)
    expect(tolerance.detail).toMatch(/from the grammar's mixing rate 0\.9[0-9]+ \(the fitted 'stay' parameter\)/)

    // a window too small to hold the overlap that tolerance implies: the
    // summary says what the overlap achieves, not what was asked for
    const cramped = await runAnalysis(analysis, simulation, { window: 500 }, { run })
    expect(Number(item(cramped, 'Window tolerance').value)).toBeGreaterThan(0.01)
    expect(item(cramped, 'Windows').detail).toMatch(/overlapping by 250/)
    // and the answer is still right
    const conserved = values(windowed, 'conserved')
    expect(auc(conserved, [...trueRate].map((c) => GROUP[c] === 'C'))).toBeGreaterThan(0.95)
    expect(conserved.filter((v) => v === null).length).toBe(0)
  })

  it('takes a neutral model fitted elsewhere, and answers from it alone', async () => {
    // the file this analysis offers for download is the file it reads back: a
    // run over a wider region gives the model for every run over a part of it
    const fitted = result.files['neutral-hky85-trained.eg']!
    jobs.length = 0
    const supplied = await runAnalysis(
      analysis,
      simulation,
      { neutralModel: 'elsewhere', neutralGrammar: fitted },
      { run },
    )
    // nothing is fitted to this region: the first of the three jobs is gone
    expect(jobs.map((args) => args.filter((a) => a.endsWith('.eg')))).toEqual([
      ['conservation-acceleration.eg', 'trained.eg'],
      ['conservation-acceleration-trained.eg'],
    ])
    expect(supplied.commands.map((c) => c.label)).toEqual(['Fit the rate classes', 'Annotate the rate classes'])
    // and the answer is the one that model gave when it was fitted here, since
    // the template holds these parameters fixed either way
    expect(rateRow(supplied)).toEqual(rateRow(result))
    expect(supplied.files['neutral-hky85-supplied.eg']).toBe(fitted)
    expect(supplied.files['neutral-hky85-trained.eg']).toBeUndefined()
    expect(String(item(supplied, 'Neutral model').detail)).toMatch(/fitted elsewhere/)
  })

  it('says what is wrong with a model it cannot use', async () => {
    const asked = (params: Record<string, unknown>) => runAnalysis(analysis, simulation, params, { run })
    // the option chosen and no file given
    await expect(asked({ neutralModel: 'elsewhere' })).rejects.toThrow(/needs its grammar/)
    // the template it is fitted from, whose parameters are macro names
    await expect(asked({ neutralModel: 'elsewhere', neutralGrammar: read('grammars/analyses/neutral-hky85.eg') })).rejects.toThrow(
      /has no piA, piC, piG, piT, kappa, mu/,
    )
    // a grammar of the wrong model: it has rates, but not these
    await expect(asked({ neutralModel: 'elsewhere', neutralGrammar: read('grammars/jukescantor.eg') })).rejects.toThrow(/has no piA/)
  })
})
