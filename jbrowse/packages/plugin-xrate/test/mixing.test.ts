// Working the window overlap out from a grammar: the classification of
// doc/Windowing.md, the mixing rate of a regular grammar's transition matrix,
// and the overlap and tolerance that follow.
//
// The grammars are macro-expanded by xrate itself (the WebAssembly build, as
// the plugin runs it), so these are the same grammars the plugin would see,
// and the numbers can be checked against tests/tools/window-overlap.pl.
import fs from 'node:fs'
import path from 'node:path'
import { pathToFileURL } from 'node:url'

import { describe, expect, it } from 'vitest'

import {
  type GrammarWindowing,
  bandOverlapSpans,
  bandedScfg,
  contextColumns,
  declaredParameters,
  evaluate,
  grammarWindowing,
  secondEigenvalue,
  toleranceOfContext,
  windowSafety,
  windowSummary,
} from '../src/core/mixing'
import { parseSExprs } from '../src/core/xrateOutput'
import { toStockholm } from '../src/core/alignment'
import { XrateRunner } from '../src/xrate/xrate-runner.js'

const repo = path.resolve(__dirname, '../../../..')
const read = (file: string) => fs.readFileSync(path.join(repo, file), 'utf8')
const runner = new XrateRunner({
  moduleUrl: pathToFileURL(path.join(repo, 'bin/xrate-web.mjs')).href,
  wasmBinary: fs.readFileSync(path.join(repo, 'bin/xrate-web.wasm')),
})
const tree = read('tests/data/tree.stk')

// The grammar as xrate expands it: what the plugin reads, and what
// window-overlap.pl reads with --expanded.
async function expand(grammar: string, alignment = tree) {
  const result = await runner.run({
    args: ['-g', 'grammar.eg', '-x', 'expanded.eg', '-noa', 'alignment.stk'],
    files: { 'grammar.eg': grammar, 'alignment.stk': alignment },
  })
  if (result.exitCode !== 0) throw new Error(`xrate could not expand the grammar: ${result.stderr.slice(-500)}`)
  return String(result.files['expanded.eg'])
}

// A grammar trained on the little mammal alignment, which is what an analysis
// reads the fitted 'stay' out of.
async function train(grammar: string, alignment = tree) {
  const result = await runner.run({
    args: ['-g', 'grammar.eg', '-t', 'trained.eg', '-noa', 'alignment.stk'],
    files: { 'grammar.eg': grammar, 'alignment.stk': alignment },
  })
  if (result.exitCode !== 0) throw new Error(`xrate could not train the grammar: ${result.stderr.slice(-500)}`)
  return String(result.files['trained.eg'])
}

describe('reading a grammar', () => {
  it('reads the parameters of every kind of block, and not the counts beside them', () => {
    const grammar = `(grammar
      (pgroup ((q1 0.2) (q2 0.8)) ((stay 0.97) (jump 0.03)))
      (const-pgroup ((piA 0.3) (piC 0.2)))
      (rate (mu 1.5))
      (const-rate (kappa 4))
      (pseudocounts (stay 1e-09) (kappa 0 0.0001))
      (expected-counts (stay 44.25)))`
    expect(declaredParameters(parseSExprs(grammar))).toEqual({
      q1: 0.2, q2: 0.8, stay: 0.97, jump: 0.03, piA: 0.3, piC: 0.2, mu: 1.5, kappa: 4,
    })
  })

  it('evaluates probability expressions as xrate does', () => {
    const p = { pCont: 0.5, stay: 0.9, jump: 0.1, q2: 0.25, mu: 2, piC: 0.3 }
    const value = (text: string) => evaluate(parseSExprs(text)[0]!, p, 1)
    // juxtaposition and '*' both multiply; '+' adds; '/' divides
    expect(value('(prob pCont * (stay + jump * q2))')).toBeCloseTo(0.5 * (0.9 + 0.1 * 0.25), 12)
    expect(value('(rate mu piC)')).toBeCloseTo(0.6, 12)
    expect(value('(rate mu / q2)')).toBeCloseTo(8, 12)
    expect(value('(prob (const stay))')).toBeCloseTo(0.9, 12)
    expect(value('(prob 0.25)')).toBe(0.25)
    expect(() => value('(prob nosuch)')).toThrow(/No value for the parameter "nosuch"/)
  })

  it('finds the second eigenvalue of stay I + jump 1 q, which is stay', () => {
    const q = [0.05, 0.15, 0.6, 0.15, 0.05]
    const stay = 0.98
    const matrix = q.map((_, k) => q.map((qj, j) => (k === j ? stay : 0) + (1 - stay) * qj))
    expect(secondEigenvalue(matrix)).toBeCloseTo(stay, 5)
    // and of a matrix with a complex pair of second eigenvalues: a 3-cycle
    // mixed with the uniform distribution keeps |lambda2| = the mixing weight
    const w = 0.7
    const cycle = [0, 1, 2].map((k) => [0, 1, 2].map((j) => (j === (k + 1) % 3 ? w : 0) + (1 - w) / 3))
    expect(secondEigenvalue(cycle)).toBeCloseTo(w, 4)
  })
})

describe('classifying the analysis grammars', () => {
  it('puts the point-substitution models in the class that any overlap is exact for', async () => {
    for (const file of ['grammars/jukescantor.eg', 'grammars/hky85.eg', 'grammars/analyses/neutral-hky85.eg']) {
      const windowing = grammarWindowing(await expand(read(file)))
      expect([file, windowing.grammarClass]).toEqual([file, 'independent'])
      expect(windowing.columnsPerEmission).toBe(1)
    }
  })

  it('sees that a codon model emits three columns at a time', async () => {
    const windowing = grammarWindowing(await expand(read('grammars/analyses/dnds-m0.eg')))
    expect(windowing.grammarClass).toBe('independent')
    expect(windowing.columnsPerEmission).toBe(3)
  })

  it('finds the mixing rate of conservation-acceleration.eg, and it is the stay parameter', async () => {
    const windowing = grammarWindowing(await expand(read('grammars/analyses/conservation-acceleration.eg')))
    expect(windowing.grammarClass).toBe('regular')
    expect(windowing.emittingStates).toEqual(['S1', 'S2', 'S3', 'S4', 'S5'])
    expect(windowing.columnsPerEmission).toBe(1)
    // the template's starting value; window-overlap.pl reports 0.98 too
    expect(windowing.stay).toBe(0.98)
    expect(windowing.lambda2).toBeCloseTo(0.98, 4)
    expect(contextColumns(windowing.lambda2PerColumn!, 0.01)).toBeCloseTo(227.9, 1)
    expect(windowSafety(windowing, { length: 20000, window: 5000, tolerance: 0.01 }).plan.overlap).toBe(456)
  })

  it('finds the mixing rate of dnds-classes.eg, per codon and per column', async () => {
    const windowing = grammarWindowing(await expand(read('grammars/analyses/dnds-classes.eg')))
    expect(windowing.grammarClass).toBe('regular')
    expect(windowing.columnsPerEmission).toBe(3)
    expect(windowing.stay).toBe(0.95)
    expect(windowing.lambda2).toBeCloseTo(0.95, 4)
    // 0.95 per codon is 0.95^(1/3) = 0.98305 per column, as doc/Windowing.md
    expect(windowing.lambda2PerColumn).toBeCloseTo(0.98305, 5)
    const safety = windowSafety(windowing, { length: 30000, window: 6000, tolerance: 0.01 })
    // 2 x 270 columns of context, rounded up to a whole number of codons
    expect(safety.plan.overlap).toBe(540)
    expect(safety.plan.stride).toBe(3)
  })

  it('finds the mixing rate of lineage-acceleration.eg, which does not depend on the branches', async () => {
    const windowing = grammarWindowing(await expand(read('grammars/analyses/lineage-acceleration.eg')))
    expect(windowing.grammarClass).toBe('regular')
    // conserved, neutral and one state per named non-root node of tree.stk
    expect(windowing.emittingStates).toHaveLength(8)
    expect(windowing.lambda2).toBeCloseTo(0.98, 4)
  })

  it('reads the fitted stay out of a trained grammar, not the template', async () => {
    const trained = await train(read('grammars/analyses/conservation-acceleration.eg'))
    const windowing = grammarWindowing(trained)
    expect(windowing.grammarClass).toBe('regular')
    // training on 46 columns moves stay away from the template's 0.98
    expect(windowing.stay).not.toBe(0.98)
    // the eigenvalue of the normalized matrix is stay, up to xrate writing
    // pgroups that do not quite add to 1
    expect(windowing.lambda2!).toBeCloseTo(windowing.stay!, 2)
  })

  it('puts a structure grammar in the banded class, and a dinucleotide model in the context-dependent one', async () => {
    const pfold = grammarWindowing(await expand(read('grammars/pfold.eg')))
    expect(pfold.grammarClass).toBe('banded')
    expect(pfold.pairEmissions).toBe(true)
    const dinuc = grammarWindowing(await expand(read('grammars/dinuc.eg')))
    expect(dinuc.grammarClass).toBe('context-dependent')
  })

  it('refuses a grammar whose states are tied to the column index', async () => {
    // site_specific.eg has one nonterminal per column of a fixed-length
    // alignment, so a window would shift every column's model. Its macros
    // need an alignment of exactly that length.
    const alignment = toStockholm({
      names: ['a', 'b'],
      rows: ['acgtacgtac', 'acgtacgtac'],
      tree: '(a:0.1,b:0.1);',
    })
    const windowing = grammarWindowing(await expand(read('grammars/site_specific.eg'), alignment))
    expect(windowing.grammarClass).toBe('unwindowable')
    const safety = windowSafety(windowing, { length: 10000, window: 1000, tolerance: 0.01 })
    expect(safety.refusal).toMatch(/tied to the column index/)
  })
})

describe('choosing the overlap', () => {
  const regular = (lambda2: number, columnsPerEmission = 1): GrammarWindowing => ({
    grammarClass: 'regular',
    emittingStates: ['A', 'B'],
    columnsPerEmission,
    pairEmissions: false,
    bifurcations: false,
    lambda2,
    lambda2PerColumn: lambda2 ** (1 / columnsPerEmission),
    stay: lambda2,
  })

  it('is very sensitive to stay near 1, which is why it is read from the grammar', () => {
    // doc/Windowing.md: 456 columns at 0.98, 916 at 0.99, 9206 at 0.999
    const overlap = (stay: number) => windowSafety(regular(stay), { length: 1e6, window: 1e6 - 1, tolerance: 0.01 }).plan.overlap
    expect(overlap(0.98)).toBe(456)
    expect(overlap(0.99)).toBe(916)
    expect(overlap(0.999)).toBe(9206)
  })

  it('runs one window, exactly, when the alignment fits in one', () => {
    const safety = windowSafety(regular(0.999), { length: 500, window: 5000, tolerance: 0.01 })
    expect(safety).toMatchObject({ windows: 1, basis: 'exact', tolerance: 0, plan: { size: 500, overlap: 0 } })
    expect(windowSummary(safety, regular(0.999))).toEqual([
      { label: 'Windows', value: 1, detail: 'exact: the whole alignment was run in one piece' },
    ])
  })

  it('needs no overlap at all when every column comes from the same state', () => {
    const independent: GrammarWindowing = {
      grammarClass: 'independent', emittingStates: ['S'], columnsPerEmission: 3, pairEmissions: false, bifurcations: false,
    }
    const safety = windowSafety(independent, { length: 9000, window: 3000, tolerance: 0.01 })
    expect(safety.plan).toEqual({ size: 3000, overlap: 0, stride: 3 })
    expect(windowSummary(safety, independent, 3)[1]!.value).toBe('exact')
  })

  it('says what the overlap is worth when the window is too small to hold it', () => {
    // 9206 columns of overlap asked for, 500 available
    const safety = windowSafety(regular(0.999), { length: 100000, window: 1000, tolerance: 0.01 })
    expect(safety.plan.overlap).toBe(500)
    // 250 columns of context each side at 0.999 is 0.999^250 = 0.78, which
    // is reported to two figures: the bound is not tight enough for more
    expect(safety.tolerance).toBe(0.78)
    expect(windowSummary(safety, regular(0.999), 200)[1]!.detail).toMatch(/mixing rate 0\.999/)
  })

  it('takes a banded grammar\u2019s overlap from the band, and says the rule is empirical', () => {
    const banded = bandedScfg()
    expect(bandOverlapSpans(0.1)).toBe(2)
    expect(bandOverlapSpans(0.01)).toBe(4)
    const safety = windowSafety(banded, { length: 10000, window: 1000, tolerance: 0.1, maxSpan: 200 })
    expect(safety).toMatchObject({ basis: 'band', bandSpans: 2, tolerance: 0.1 })
    expect(safety.plan.overlap).toBe(400)
    const detail = windowSummary(safety, banded, 25)[1]!.detail
    expect(detail).toMatch(/2\u00d7 the longest base pair allowed/)
    expect(detail).toMatch(/not a proved bound/)
  })

  it('refuses to window a structure grammar with no band', () => {
    const safety = windowSafety(bandedScfg(), { length: 10000, window: 1000, tolerance: 0.01 })
    expect(safety.refusal).toMatch(/no longest base-pair span/)
  })

  it('reports a grammar-specific exception beside the tolerance', () => {
    const safety = windowSafety(bandedScfg(), {
      length: 10000, window: 1000, tolerance: 0.1, maxSpan: 150, bandSpans: 1, note: 'because of X',
    })
    expect(safety.plan.overlap).toBe(150)
    expect(safety.tolerance).toBe(1)
    const item = windowSummary(safety, bandedScfg(), 12)[1]!
    expect(item.value).toBe('not bounded')
    expect(item.detail).toMatch(/because of X/)
  })

  it('never promises a tolerance finer than xrate\u2019s posteriors support', () => {
    const fine = windowSafety(regular(0.98), { length: 1e6, window: 1e6 - 1, tolerance: 1e-6 })
    const coarse = windowSafety(regular(0.98), { length: 1e6, window: 1e6 - 1, tolerance: 0.01 })
    expect(fine.plan.overlap).toBe(coarse.plan.overlap)
    expect(toleranceOfContext(0.98, 228)).toBeCloseTo(0.01, 3)
  })
})
