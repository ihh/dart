// Training a grammar, end to end through the WebAssembly build: the rounds
// the view tabulates come from xrate's own log and its -tlog file, so this
// checks them against a real run rather than a fixture.
import { describe, expect, it } from 'vitest'

import { findAnalysis } from '../src/analyses'
import { runAnalysis } from '../src/core/analysis'
import { parseAlignment } from '../src/core/alignment'
import { grammarParameters } from '../src/core/xrateOutput'
import { read, recordingExecutor, xrateRunner } from './simulate'

import type { AnalysisResult, ResultTable } from '../src/core/results'

const runner = xrateRunner()
const { run, jobs } = recordingExecutor(runner)

function table(result: AnalysisResult, id: string): ResultTable {
  const found = (result.tables ?? []).find((t) => t.id === id)
  if (!found) throw new Error(`no table ${id} (there are ${(result.tables ?? []).map((t) => t.id).join(', ')})`)
  return found
}

describe('training a grammar', () => {
  const alignment = parseAlignment(read('tests/data/tree.stk'))
  const reference = { row: alignment.names[0]!, refName: 'chrT', start: 1, reverse: false }
  const analysis = findAnalysis('training')
  let result: AnalysisResult

  it('runs xrate once, with the training options it was given', async () => {
    result = await runAnalysis(
      await analysis.load(),
      { alignment, reference },
      { grammar: read('grammars/hky85.eg'), maxRounds: 4, minIncrease: 0.001, forgive: 1 },
      { run },
    )
    // the tree comes first, then the training run
    const training = jobs.at(-1)!
    expect(training).toContain('-t')
    expect(training).toContain('-tlog')
    expect(training.slice(training.indexOf('-mr'), training.indexOf('-mr') + 2)).toEqual(['-mr', '4'])
    expect(training.slice(training.indexOf('-f'), training.indexOf('-f') + 2)).toEqual(['-f', '1'])
  })

  it('tabulates a round per EM iteration, each with a log-likelihood in bits', () => {
    const rounds = table(result, 'rounds')
    expect(rounds.rows.length).toBeGreaterThan(0)
    expect(rounds.rows.length).toBeLessThanOrEqual(4)
    expect(rounds.rows.map((row) => row.round)).toEqual(rounds.rows.map((_, i) => i + 1))
    for (const row of rounds.rows) expect(typeof row.logLikelihood).toBe('number')
    // EM on this alignment improves, so the last round is not the first
    expect(Number(rounds.rows.at(-1)!.logLikelihood)).toBeGreaterThan(Number(rounds.rows[0]!.logLikelihood))
  })

  it('tabulates the parameters that moved, read from the grammar of each round', () => {
    const parameters = table(result, 'parameters')
    expect(parameters.rows.length).toBeGreaterThan(0)
    // hky85 fits a transition and a transversion rate and the base frequencies
    expect(parameters.rows.map((row) => row.name)).toEqual(expect.arrayContaining(['alpha', 'beta']))
    for (const row of parameters.rows) expect(row.from).not.toBe(row.to)
  })

  it('offers the trained grammar and the log of every round', () => {
    const trained = result.files!['trained.eg']!
    expect(trained).toMatch(/\(grammar/)
    // the trained grammar's parameters are the last round's
    // the Trained column holds trained.eg's values, which are one M-step
    // beyond the last grammar in the log
    const last = grammarParameters(trained)
    const rounds = table(result, 'rounds')
    const parameters = table(result, 'parameters')
    for (const row of parameters.rows) expect(last[String(row.name)]).toBeCloseTo(Number(row.to), 6)
    expect(result.files!['training-log.eg']!.match(/^\(grammar/gm)).toHaveLength(rounds.rows.length)
  })

  it('reports the best log-likelihood and why it stopped', () => {
    const item = (label: string) => result.summary.find((x) => x.label === label)
    expect(Number(item('Log-likelihood')!.value)).toBeLessThan(0)
    expect(item('Rounds')!.detail).toMatch(/stopping/)
    expect(Number(item('Rounds')!.value)).toBe(table(result, 'rounds').rows.length)
  })

  it('takes a protein alignment, because the alphabet comes from the grammar', async () => {
    const protein = {
      names: ['a', 'b'],
      rows: ['MKWVTFISLLLLFSSAYS', 'MKWVTFISLLFLFSSAYS'],
      tree: '(a:0.1,b:0.1);',
    }
    const result = await runAnalysis(
      await analysis.load(),
      { alignment: protein, reference: { row: 'a', refName: 'chrT', start: 1, reverse: false } },
      { grammar: read('grammars/prot3.eg'), maxRounds: 2 },
      { run },
    )
    expect(table(result, 'rounds').rows.length).toBeGreaterThan(0)
  })

  it('refuses a grammar with base pairs on an alignment too long to train', async () => {
    const pfold = await analysis.load()
    const long = { names: ['a', 'b'], rows: ['A'.repeat(600), 'A'.repeat(600)], tree: '(a:0.1,b:0.1);' }
    await expect(
      runAnalysis(
        pfold,
        { alignment: long, reference: { row: 'a', refName: 'chrT', start: 1, reverse: false } },
        { grammar: read('grammars/pfold.eg'), maxRounds: 1 },
        { run },
      ),
    ).rejects.toThrow(/base-pairing rules/)
  })
})
