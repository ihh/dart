// Lineage-specific acceleration, on an alignment simulated from the
// analysis's own grammar: the truth is which branch, if any, each column was
// accelerated on, and the test measures how often the right branch comes back.
import { describe, expect, it } from 'vitest'

import { findAnalysis } from '../src/analyses'
import { runAnalysis } from '../src/core/analysis'
import { grammarParameters } from '../src/core/xrateOutput'
import { accuracy, auc, read, recordingExecutor, setDefines, simulate, xrateRunner } from './simulate'

import type { AnalysisResult, ResultTrack } from '../src/core/results'
import type { Simulation } from './simulate'

const runner = xrateRunner()
const { run } = recordingExecutor(runner)

function track(result: AnalysisResult, id: string): ResultTrack {
  const found = result.tracks.find((t) => t.id === id)
  if (!found) throw new Error(`no track ${id}: there are ${result.tracks.map((t) => t.id).join(', ')}`)
  return found
}
const values = (result: AnalysisResult, id: string) => {
  const found = track(result, id)
  if (found.kind !== 'values') throw new Error(`track ${id} is not values`)
  return found.values
}
const features = (result: AnalysisResult, id: string) => {
  const found = track(result, id)
  if (found.kind !== 'features') throw new Error(`track ${id} is not features`)
  return found.features
}

// The branch each column was accelerated on, from the simulated ACC_ rows
// ('' where the column is conserved or neutral), as
// tests/tools/validate-analysis.pl reads them.
function trueBranches(simulation: Simulation, length: number) {
  const branches = new Array<string>(length).fill('')
  for (const [row, called] of Object.entries(simulation.truth)) {
    if (!row.startsWith('ACC_')) continue
    for (let column = 0; column < length; column++) if (called[column] === '1') branches[column] = row.slice(4)
  }
  return branches
}

// The per-column branch the analysis called, read back from the features of
// its headline track (which is what a reader of the browser sees).
function calledBranches(result: AnalysisResult, length: number) {
  const branches = new Array<string>(length).fill('')
  for (const feature of features(result, 'branch')) {
    for (let p = feature.start; p < feature.end; p++) branches[p] = String(feature.name)
  }
  return branches
}

describe('Lineage-specific acceleration', async () => {
  const analysis = await findAnalysis('lineage').load()
  // 1,000 columns of 12 sequences, as tests/tools/validate-analysis.pl's
  // small run does: the truth puts a fifth of the columns on some branch
  const simulation = await simulate(runner, {
    grammar: setDefines(read('grammars/analyses/lineage-acceleration.eg'), {
      PI_A: 0.3, PI_C: 0.2, PI_G: 0.2, PI_T: 0.3, KAPPA: 4, MU: 1, QC: 0.35, QN: 0.45, QA: 0.2, STAY: 0.97, EXPECTED_LENGTH: 1000,
    }),
    tree: 'tests/data/tree12.nh',
    columns: 1000,
    seed: 1,
  })
  const trueClass = simulation.truth.CLASS!
  const truth = trueBranches(simulation, 1000)
  const accelerated = truth.flatMap((branch, column) => (branch ? [column] : []))
  const result = await runAnalysis(analysis, simulation, {}, { run })

  it('simulated acceleration on a handful of the 22 branches', () => {
    expect(trueClass).toHaveLength(1000)
    expect(accelerated.length).toBeGreaterThan(200)
    expect(new Set(accelerated.map((column) => truth[column]!)).size).toBeGreaterThanOrEqual(3)
  })

  it('recovers which state each column is in', () => {
    const called = features(result, 'class')
    const row = new Array<string>(1000).fill('.')
    for (const feature of called) for (let p = feature.start; p < feature.end; p++) row[p] = String(feature.label)
    // native xrate on this alignment: 0.930
    expect(accuracy(trueClass, row.join(''))).toBeGreaterThan(0.85)
    expect(new Set(called.map((f) => String(f.name)))).toEqual(new Set(['Conserved', 'Neutral', 'Accelerated on a branch']))
  })

  it('puts most accelerated columns on the branch they were simulated on', () => {
    const called = calledBranches(result, 1000)
    const right = accelerated.filter((column) => called[column] === truth[column]!).length
    const found = accelerated.filter((column) => called[column] !== '').length
    // native xrate on this alignment: sensitivity 0.979, right branch 0.949
    expect(found / accelerated.length).toBeGreaterThan(0.8)
    expect(right / accelerated.length).toBeGreaterThan(0.5)
  })

  it('names the branch on the segments it draws, rather than leaving it to 22 tracks', () => {
    const drawn = features(result, 'branch')
    expect(drawn.length).toBeGreaterThan(0)
    const names = new Set(drawn.map((f) => String(f.name)))
    // every segment is named for a node of tests/data/tree12.nh, and the
    // branches the simulation used are among them
    const nodes = new Set(read('tests/data/tree12.nh').match(/[A-Za-z]\w*/g) ?? [])
    for (const name of names) expect(nodes.has(name)).toBe(true)
    expect([...new Set(accelerated.map((c) => truth[c]!))].filter((node) => names.has(node)).length).toBeGreaterThanOrEqual(3)
    // each segment has its own color, so one can be told from another
    expect(new Set(drawn.map((f) => f.color)).size).toBe(names.size)
    const summary = result.summary.find((item) => item.label === 'Accelerated branches')!
    expect(String(summary.value)).toMatch(/^\w+ \(\d+\)/)
    for (const name of names) expect(String(summary.value)).toContain(name)
  })

  it('shows a wiggle only for the branches it called something on', () => {
    const wiggles = result.tracks.filter((t) => t.id.startsWith('acc-'))
    const called = new Set(calledBranches(result, 1000).filter(Boolean))
    expect(wiggles.map((t) => t.id).sort()).toEqual([...called].map((node) => `acc-${node}`).sort())
    // far fewer than the 22 the grammar writes
    expect(wiggles.length).toBeLessThan(10)
    expect(wiggles.length).toBeGreaterThan(0)
  })

  it('separates accelerated columns with its Accelerated track', async () => {
    const value = values(result, 'accelerated')
    // native xrate on this alignment: AUC 0.996
    expect(auc(value, truth.map((branch) => branch !== ''))).toBeGreaterThan(0.9)
    const conserved = values(result, 'conserved')
    expect(auc(conserved, [...trueClass].map((c) => c === 'c'))).toBeGreaterThan(0.8)
  })

  it('fits the three rates and reports them in order', () => {
    const parameters = grammarParameters(result.files['lineage-acceleration-trained.eg']!)
    expect(parameters.rho_accelerated!).toBeGreaterThan(parameters.rho_conserved!)
    const rates = result.summary.find((item) => item.label === 'Rates')!
    expect(String(rates.value)).toMatch(/conserved [\d.]+, neutral [\d.]+, accelerated [\d.]+/)
    expect(rates.detail).toMatch(/as the analysis assumes/)
    expect(result.commands.map((c) => c.label)).toEqual([
      'Train the neutral model',
      'Fit the rates and states',
      'Annotate the accelerated branches',
    ])
  })

  it('can show every branch, or none', async () => {
    const all = await runAnalysis(analysis, simulation, { branchTracks: 'all' }, { run })
    expect(all.tracks.filter((t) => t.id.startsWith('acc-')).length).toBe(22)
    const none = await runAnalysis(analysis, simulation, { branchTracks: 'none' }, { run })
    expect(none.tracks.filter((t) => t.id.startsWith('acc-')).length).toBe(0)
    expect(none.tracks.map((t) => t.id)).toEqual(['branch', 'class', 'conserved', 'accelerated'])
  })

  it('accelerates a whole clade on request', async () => {
    const clade = await runAnalysis(analysis, simulation, { select: 'clade' }, { run })
    expect(clade.files['lineage-acceleration.eg']).toMatch(/\(&define SELECT :\)/)
    expect(track(clade, 'branch').name).toBe('Accelerated clade')
  })

  it('needs more than two sequences', async () => {
    const pair = {
      alignment: { names: ['a/1-4', 'b'], rows: ['acgt', 'acgt'], tree: '(a/1-4:0.1,b:0.1);' },
      reference: simulation.reference,
    }
    await expect(runAnalysis(analysis, { ...pair, reference: { ...pair.reference, row: 'a/1-4' } }, {}, { run })).rejects.toThrow(
      /at least three sequences/,
    )
  })
})
