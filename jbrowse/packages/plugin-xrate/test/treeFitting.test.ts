// How a tree source's topology reaches xrate. Its branch lengths come from
// its own model, not from the grammar the analysis is about to run, so xrate
// refits them: the topology is what a source is asked for.
import { describe, expect, it } from 'vitest'

import { findAnalysis } from '../src/analyses'
import { runAnalysis } from '../src/core/analysis'
import { registerTreeSource } from '../src/core/treeSource'
import { recordingExecutor, xrateRunner } from './simulate'

import type { Alignment, Reference } from '../src/core/alignment'

const runner = xrateRunner()
const { run, runs } = recordingExecutor(runner)

// four sequences, so a source is worth asking, and no tree of its own
const alignment: Alignment = {
  names: ['a', 'b', 'c', 'd'],
  rows: [
    'ACGTACGTACGTACGTACGTACGTACGTACGT',
    'ACGTACGTACGTACGTACGTACGTACGTACGA',
    'ACGTACGTACGAACGTACGTACGTACGTACGT',
    'ACGTACGTACGTACGTACGAACGTACGTACGT',
  ],
}
const reference: Reference = { row: 'a', refName: 'chr1', start: 1, reverse: false }

const TOPOLOGY = '((a:0.3,b:0.3):0.3,(c:0.3,d:0.3):0.3);'

describe('fitting branch lengths to a source\u2019s topology', async () => {
  let asked = 0
  registerTreeSource({
    id: 'test-source',
    name: 'Test tree source',
    accepts: async () => true,
    tree: async () => {
      asked++
      return TOPOLOGY
    },
  })

  const analysis = await findAnalysis('rna-structure').load()
  runs.length = 0
  const result = await runAnalysis(analysis, { alignment, reference }, {}, { run })
  const fitting = runs[0]!

  it('asks the source, and gives xrate its topology to refit', () => {
    expect(asked).toBe(1)
    // the topology goes in on the alignment, as a tree xrate is to work from
    expect(String(fitting.files['alignment.stk'])).toContain(`#=GF NH ${TOPOLOGY}`)
    expect(fitting.args).toContain('-obl')
    // and xrate is not asked to build one of its own instead
    expect(fitting.args).not.toContain('-nj')
  })

  it('uses the refitted lengths, not the source\u2019s own', () => {
    const used = runs.slice(1).map((job) => String(job.files['alignment.stk'] ?? '')).find((text) => text.includes('#=GF NH'))
    expect(used).toBeDefined()
    const tree = /#=GF NH (.*)/.exec(used!)![1]!
    // the same four leaves and the same shape, with lengths xrate chose
    expect(tree).toMatch(/^\(\(a:[\d.e-]+,b:[\d.e-]+\):[\d.e-]+,\(c:[\d.e-]+,d:[\d.e-]+\):[\d.e-]+\)/)
    expect(tree).not.toBe(TOPOLOGY)
  })

  it('says in the summary whose topology it is', () => {
    const item = result.summary.find((x) => x.label === 'Tree')
    expect(item?.value).toBe('Test tree source')
    expect(String(item?.detail)).toMatch(/branch lengths are fitted by xrate/)
  })
})
