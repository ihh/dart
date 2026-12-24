// dN/dS, on coding alignments simulated from the two codon grammars: the
// truth is the omega each codon was simulated under, and the test measures
// what comes back, as tests/tools/validate-analysis.pl does natively.
import { describe, expect, it } from 'vitest'

import { findAnalysis } from '../src/analyses'
import { codonAt, frameProblems, inFrame } from '../src/analyses/codons'
import { runAnalysis } from '../src/core/analysis'
import { columns, parseAlignment } from '../src/core/alignment'
import {
  accuracy, auc, jobColumns, meanWhere, perCodon, read, recordingExecutor, setDefines, setParams, simulate, spearmanish, xrateRunner,
} from './simulate'

import type { AnalysisResult } from '../src/core/results'
import type { CodingRegion } from '../src/core/annotations'
import type { Simulation } from './simulate'

const runner = xrateRunner()
const { run, runs } = recordingExecutor(runner)

const values = (result: AnalysisResult, id: string) => {
  const found = result.tracks.find((t) => t.id === id)
  if (found?.kind !== 'values') throw new Error(`no values track ${id}`)
  return found.values
}
const features = (result: AnalysisResult, id: string) => {
  const found = result.tracks.find((t) => t.id === id)
  if (found?.kind !== 'features') throw new Error(`no features track ${id}`)
  return found.features
}
const summary = (result: AnalysisResult, label: string) => {
  const item = result.summary.find((x) => x.label === label)
  if (!item) throw new Error(`no summary item "${label}": there are ${result.summary.map((x) => x.label).join(', ')}`)
  return item
}

// The codon frequencies validate-analysis.pl simulates with: a product of
// three position-specific base distributions, over the 61 sense codons.
function codonFrequencies() {
  const positions = [
    { a: 0.3, c: 0.2, g: 0.3, t: 0.2 },
    { a: 0.3, c: 0.25, g: 0.2, t: 0.25 },
    { a: 0.2, c: 0.3, g: 0.3, t: 0.2 },
  ]
  const pi: Record<string, number> = {}
  for (const x of 'acgt') {
    for (const y of 'acgt') {
      for (const z of 'acgt') {
        if (['taa', 'tag', 'tga'].includes(`${x}${y}${z}`)) continue
        pi[`pi_${x}${y}${z}`] = positions[0]![x as 'a']! * positions[1]![y as 'a']! * positions[2]![z as 'a']!
      }
    }
  }
  const total = Object.values(pi).reduce((a, b) => a + b, 0)
  for (const key of Object.keys(pi)) pi[key]! /= total
  return pi
}

describe('Getting a coding alignment into frame', () => {
  const reference = { row: 'a/1-9', refName: 'chr', start: 1, reverse: false }
  const align = (rows: string[], name = 'a/1-9') =>
    parseAlignment(`# STOCKHOLM 1.0\n#=GF NH (${name}:0.1,b:0.1);\n${rows.map((row, i) => `${i ? 'b' : name} ${row}`).join('\n')}\n//\n`)

  it('trims to a whole number of codons and moves the reference over what it dropped', () => {
    const frame = inFrame(align(['acgacgacgacg', 'acgacgacgacg'], 'a/1-12'), { ...reference, row: 'a/1-12' }, 2)
    expect(frame.alignment.rows[0]).toBe('gacgacgac')
    expect(frame.trimmedStart).toBe(2)
    expect(frame.trimmedEnd).toBe(1)
    // two residues of the reference were dropped from the front
    expect(frame.reference.start).toBe(3)
  })

  it('counts back from the end on the reverse strand', () => {
    const frame = inFrame(align(['acgacgacgacg', 'acgacgacgacg'], 'a/1-12'), { ...reference, row: 'a/1-12', start: 20, reverse: true }, 2)
    expect(frame.reference.start).toBe(18)
  })

  it('replaces stop codons with gaps, and says how many', () => {
    const frame = inFrame(align(['acgtaaacg', 'acgacgtga']), reference, 0)
    expect(frame.alignment.rows).toEqual(['acg---acg', 'acgacg---'])
    expect(frame.stops).toEqual({ 'a/1-9': 1, b: 1 })
  })

  it('counts codons that are part gap and part residue, without refusing them', () => {
    const frame = inFrame(align(['ac-acgacg', 'acgacgacg']), reference, 0)
    expect(frame.partial).toBe(1)
    expect(frame.alignment.rows[0]).toBe('ac-acgacg')
    expect(inFrame(align(['---acgacg', 'acgacgacg']), reference, 0).partial).toBe(0)
  })

  it('refuses an alignment whose reference has an internal stop codon', () => {
    expect(frameProblems(align(['acgtaaacg', 'acgacgacg']), reference, 0)).toEqual([
      expect.stringContaining('has a stop codon at codon 2'),
    ])
    // a stop at the end is a normal terminator
    expect(frameProblems(align(['acgacgtaa', 'acgacgacg']), reference, 0)).toEqual([])
    // and the frame is what makes the difference
    expect(frameProblems(align(['acgtaaacg', 'acgacgacg']), reference, 1)).toEqual([])
  })

  it('reads u as t and ignores case', () => {
    expect(codonAt('ACGUAA', 1)).toBe('taa')
    expect(codonAt('ACG.AA', 1)).toBe('')
  })
})

describe('dN/dS for a whole coding sequence', async () => {
  const analysis = await findAnalysis('dnds').load()
  // 100 codons of 4 sequences under omega = 0.3
  const simulation = await simulate(runner, {
    grammar: setDefines(read('grammars/analyses/dnds-m0.eg'), { RS: 15, OMEGA: 0.3, KAPPA: 2.5, EXPECTED_LENGTH: 100 }),
    tree: 'tests/data/tree4.nh',
    columns: 300,
    seed: 1,
    expand: (expanded) => setParams(expanded, codonFrequencies()),
  })
  const result = await runAnalysis(analysis, simulation, { scope: 'gene' }, { run })

  it('recovers the omega it was simulated under', () => {
    // native xrate on this alignment: 0.269
    const omega = Number(summary(result, '\u03c9 (dN/dS)').value)
    expect(omega).toBeGreaterThan(0.15)
    expect(omega).toBeLessThan(0.55)
    expect(Number(summary(result, '\u03ba').value)).toBeGreaterThan(1.5)
    expect(Number(summary(result, '\u03ba').value)).toBeLessThan(4)
    expect(summary(result, 'Codons').value).toBe(100)
  })

  it('rejects omega = 1 by a likelihood-ratio test', () => {
    const test = summary(result, 'Likelihood-ratio test')
    // native xrate on this alignment: 46.8, far above the 3.84 of p = 0.05
    const statistic = Number(String(test.value).split(',')[0])
    expect(statistic).toBeGreaterThan(3.84)
    expect(String(test.value)).toMatch(/p = /)
    expect(test.detail).toMatch(/significantly different from 1/)
    // the free fit starts where the null finished, with omega = 1, so its
    // likelihood cannot come out below the null's, which the test needs
    const free = result.files['dnds-m0.eg']!
    const trainedNull = result.files['dnds-m0-null-trained.eg']!
    expect(free).toMatch(/\(&define RS [\d.]+\)/)
    expect(Number(/\(&define RS ([\d.]+)\)/.exec(free)![1])).toBeCloseTo(Number(/\(Rs ([\d.]+)\)/.exec(trainedNull)![1]), 3)
    expect(free).toMatch(/\(&define OMEGA 1\)/)
    expect(statistic).toBeGreaterThan(0)
  })

  it('shows the fitted omega as one segment over the sequence it was fitted to', () => {
    const drawn = features(result, 'omega')
    expect(drawn).toHaveLength(1)
    expect(String(drawn[0]!.name)).toMatch(/^\u03c9 = 0\.\d+ \(purifying\)$/)
    expect(drawn[0]!.end - drawn[0]!.start).toBe(100 * 3)
  })

  it('names the commands it ran, with the null fit first', () => {
    // the order matters: see the likelihood-ratio test above
    expect(result.commands.map((c) => c.label)).toEqual(['Fit the null model (\u03c9 = 1)', 'Fit dN/dS (\u03c9 free)'])
    // -mi 1e-5: xrate's default stopping rule can stop several bits short of
    // the maximum, which a likelihood-ratio test cannot afford
    for (const command of result.commands) expect(command.command).toContain('-mi 1e-5')
  })
})

describe('dN/dS along a coding sequence', async () => {
  const analysis = await findAnalysis('dnds').load()
  const OMEGAS = [0.05, 0.2, 0.5, 1, 2, 5]
  // 200 codons of 4 sequences, as validate-analysis.pl's small run does
  const simulation = await simulate(runner, {
    grammar: setParams(
      setDefines(read('grammars/analyses/dnds-classes.eg'), { RS: 15, KAPPA: 2.5, STAY: 0.97, EXPECTED_LENGTH: 200 }),
      { q1: 0.3, q2: 0.3, q3: 0.15, q4: 0.1, q5: 0.1, q6: 0.05 },
    ),
    tree: 'tests/data/tree4.nh',
    columns: 600,
    seed: 1,
    expand: (expanded) => setParams(expanded, codonFrequencies()),
  })
  const trueClass = perCodon(simulation.truth.OMEGA!)
  const group = (character: string) => (character < '4' ? 'P' : character === '4' ? 'N' : 'S')
  const before = runs.length
  const result = await runAnalysis(analysis, simulation, {}, { run })

  // the per-codon class the analysis called, read back from the features the
  // browser would draw
  const calledClass = () => {
    const row = new Array<string>(600).fill('.')
    for (const feature of features(result, 'omega')) for (let p = feature.start; p < feature.end; p++) row[p] = String(feature.label)
    return perCodon(row.join(''))
  }

  it('simulated codons in several classes, including positive selection', () => {
    expect(trueClass).toHaveLength(200)
    expect(new Set(trueClass).size).toBeGreaterThan(2)
    expect([...trueClass].filter((c) => c >= '5').length).toBeGreaterThan(10)
  })

  it('tells purifying, neutral and positive selection apart', () => {
    // native xrate on this alignment: class 0.885, group 0.900
    expect(accuracy(trueClass, calledClass(), group)).toBeGreaterThan(0.7)
  })

  it('separates the positively selected codons with its P(omega > 1) track', () => {
    const positive = perCodon3(values(result, 'positive'))
    // native xrate on this alignment: AUC 0.999
    expect(auc(positive, [...trueClass].map((c) => c >= '5'))).toBeGreaterThan(0.9)
    // and the mean posterior is far higher where omega really was above 1
    expect(meanWhere(positive, trueClass, (c) => c >= '5')).toBeGreaterThan(
      meanWhere(positive, trueClass, (c) => c < '5') + 0.3,
    )
  })

  it('tracks the true omega with its posterior mean', () => {
    const mean = perCodon3(values(result, 'mean-omega'))
    const usable = [...trueClass].flatMap((character, codon) => {
      const value = mean[codon]
      return value === null || !Number.isFinite(value) || value! <= 0 ? [] : [{ truth: Math.log(OMEGAS[Number(character) - 1]!), called: Math.log(value!) }]
    })
    // native xrate on this alignment: correlation of logs 0.962
    expect(spearmanish(usable.map((x) => x.truth), usable.map((x) => x.called))).toBeGreaterThan(0.8)
  })

  it('names its classes for the omegas the grammar actually holds', () => {
    const grammar = result.files['dnds-classes-trained.eg'] ?? result.files['dnds-classes-expanded.eg']!
    for (const [index, omega] of OMEGAS.entries()) {
      expect(grammar).toMatch(new RegExp(`\\(omega${index + 1}\\s+${omega}\\)`))
    }
    const names = new Set(features(result, 'omega').map((f) => String(f.name)))
    for (const name of names) expect(name).toMatch(/^(Purifying|Neutral|Positive) \(\u03c9 = [\d.]+\)$/)
    const classes = summary(result, 'Codons by \u03c9 class')
    expect(String(classes.value)).toMatch(/\u03c9=0.05: \d+/)
    expect(classes.detail).toMatch(/\u03c9 above 1/)
  })

  it('takes its synonymous rate and kappa from the M0 fit, and says what M0 found', () => {
    const classes = result.files['dnds-classes.eg']!
    const m0 = result.files['dnds-m0-trained.eg']!
    expect(Number(/\(&define RS ([\d.]+)\)/.exec(classes)![1])).toBeCloseTo(Number(/\(Rs ([\d.]+)\)/.exec(m0)![1]), 3)
    expect(Number(/\(&define KAPPA ([\d.]+)\)/.exec(classes)![1])).toBeCloseTo(Number(/\(kappa ([\d.]+)\)/.exec(m0)![1]), 3)
    expect(result.commands.map((c) => c.label)).toEqual([
      'Fit the null model (\u03c9 = 1)',
      'Fit dN/dS (\u03c9 free)',
      'Fit the \u03c9 classes',
      'Annotate the \u03c9 classes',
    ])
    expect(Number(summary(result, '\u03c9 (dN/dS)').value)).toBeGreaterThan(0.1)
  })

  it('gives each codon one class, in all three of its columns', () => {
    // which is only true if the windows fall in frame
    const row = result.tracks.length ? rowOf(result) : ''
    for (let codon = 0; codon * 3 + 2 < row.length; codon++) {
      const [a, b, c] = [row[codon * 3], row[codon * 3 + 1], row[codon * 3 + 2]]
      expect(`${a}${b}${c}`).toBe(`${a}${a}${a}`)
    }
    // every job's alignment is a whole number of codons
    for (const job of runs.slice(before)) expect(jobColumns(job) % 3).toBe(0)
  })

  it('cuts a long coding alignment into windows that all start in frame', async () => {
    const windowed = await runAnalysis(analysis, simulation, { window: 501 }, { run })
    expect(Number(summary(windowed, 'Windows').value)).toBeGreaterThan(1)
    const row = rowOf(windowed)
    for (let codon = 0; codon * 3 + 2 < row.length; codon++) {
      expect(row[codon * 3 + 1]).toBe(row[codon * 3])
      expect(row[codon * 3 + 2]).toBe(row[codon * 3])
    }
    expect(summary(windowed, 'Windows').detail).toMatch(/columns of context/)
    // and the windowed answer is still the right one
    expect(accuracy(trueClass, perCodon(row), group)).toBeGreaterThan(0.7)
  })
})

/** Every third value of a per-column wiggle: one per codon. */
function perCodon3(values: (number | null)[]) {
  return values.filter((_, index) => index % 3 === 0)
}

/** The omega class of every column, from the features the browser would draw. */
function rowOf(result: AnalysisResult) {
  const drawn = result.tracks.find((t) => t.id === 'omega')
  if (drawn?.kind !== 'features') throw new Error('no omega features')
  const length = Math.max(...drawn.features.map((f) => f.end))
  const row = new Array<string>(length).fill('.')
  for (const feature of drawn.features) for (let p = feature.start; p < feature.end; p++) row[p] = String(feature.label)
  return row.join('')
}

// Introns put into a coding alignment, and the CDS parts that pick the coding
// columns back out: splicing is right exactly when it reconstructs the coding
// sequence, so the measure is that the spliced run answers what the same
// alignment answers unspliced.
function buryInIntrons(simulation: Simulation, exon: number, intron: number) {
  const coding = columns(simulation.alignment)
  const pieces: { exon: boolean; start: number; length: number }[] = []
  for (let at = 0; at < coding; at += exon) {
    pieces.push({ exon: true, start: at, length: Math.min(exon, coding - at) })
    if (at + exon < coding) pieces.push({ exon: false, start: at, length: intron })
  }
  const rows = simulation.alignment.rows.map((row) => {
    let out = ''
    for (const piece of pieces) {
      // an intron of plain a's: it is never read, and if it ever were, a run
      // of aaa is not a stop codon, so a mistake shows up as a wrong omega
      // rather than as a refusal
      out += piece.exon ? row.slice(piece.start, piece.start + piece.length) : 'a'.repeat(piece.length)
    }
    return out
  })
  const start = simulation.reference.start
  const parts: CodingRegion[] = []
  let at = 0
  let codingSoFar = 0
  for (const piece of pieces) {
    if (piece.exon) {
      parts.push({
        start: start - 1 + at,
        end: start - 1 + at + piece.length,
        phase: codingSoFar % 3,
        strand: 1,
      })
      codingSoFar += piece.length
    }
    at += piece.length
  }
  return { alignment: { ...simulation.alignment, rows }, reference: simulation.reference, parts }
}

describe('dN/dS on a gene spliced out of its introns', async () => {
  const analysis = await findAnalysis('dnds').load()
  const simulation = await simulate(runner, {
    grammar: setDefines(read('grammars/analyses/dnds-m0.eg'), { RS: 15, OMEGA: 0.25, KAPPA: 2.5, EXPECTED_LENGTH: 80 }),
    tree: 'tests/data/tree4.nh',
    columns: 240,
    seed: 7,
    expand: (expanded) => setParams(expanded, codonFrequencies()),
  })
  // three exons of 80 coding columns, so the exon boundaries fall mid-codon
  // (80 is not a multiple of 3) and a codon has to be put back together across
  // them
  const buried = buryInIntrons(simulation, 80, 31)
  const transcript = { id: 'gene1', name: 'GENE1', parts: buried.parts }

  const spliced = await runAnalysis(
    analysis,
    { alignment: buried.alignment, reference: buried.reference, codingTranscripts: [transcript] },
    { scope: 'gene', cdsTrack: 'genes' },
    { run },
  )
  const direct = await runAnalysis(analysis, simulation, { scope: 'gene' }, { run })

  it('reads the coding sequence and not the introns', () => {
    // the same number of codons as the coding alignment, from an alignment
    // that is half intron
    expect(columns(buried.alignment)).toBe(240 + 62)
    expect(spliced.summary.find((x) => x.label === 'Codons')!.value).toBe(80)
    // and the answer is the one the coding alignment gives on its own
    expect(Number(summary(spliced, '\u03c9 (dN/dS)').value)).toBeCloseTo(Number(summary(direct, '\u03c9 (dN/dS)').value), 6)
    expect(Number(summary(spliced, '\u03ba').value)).toBeCloseTo(Number(summary(direct, '\u03ba').value), 6)
  })

  it('says which transcript it used and what splicing did', () => {
    const item = summary(spliced, 'Transcript')
    expect(item.value).toBe('GENE1')
    expect(String(item.detail)).toMatch(/3 coding parts on the plus strand/)
    expect(String(item.detail)).toMatch(/62 columns outside the coding sequence left out/)
  })

  it('puts the result back on the genome, one feature per exon', () => {
    const omega = features(spliced, 'omega')
    // one segment per exon, not one spanning the introns
    expect(omega.length).toBe(3)
    const start = simulation.reference.start - 1
    expect(omega.map((f) => [f.start - start, f.end - start])).toEqual([
      [0, 80],
      [111, 191],
      [222, 302],
    ])
    expect(omega.every((f) => f.name === omega[0]!.name)).toBe(true)
  })
})
