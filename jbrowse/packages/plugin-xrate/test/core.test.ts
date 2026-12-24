// The analysis framework's pure functions: alignments, windows, structure,
// xrate output, and mapping results to the genome.
import { describe, expect, it } from 'vitest'

import {
  alignmentProblems,
  dropAllGapColumns,
  parseAlignment,
  referencePositions,
  reverseComplement,
  sliceColumns,
  toStockholm,
  treeLabels,
} from '../src/core/alignment'
import { alphabetProblems, resolveParams } from '../src/core/analysis'
import { frameAnnotation } from '../src/core/annotations'
import { codingRegionsOf, codingTranscriptsOf, featureTracks } from '../src/XrateAnalysisView/codingRegions'
import { basePairsTrack, segmentsTrack, structuresTrack, valuesTrack } from '../src/core/results'
import { trackConfiguration, trackConfigurations } from '../src/core/tracks'
import { covaryingPairs, dotBracket, pairProbabilities, pairedProbability, rowPairs, structuredRegions } from '../src/core/structure'
import { mergeRows, mergeValues, ownsSpan, planWindows } from '../src/core/windows'
import { grammarParameters, parseRun, setDefine } from '../src/core/xrateOutput'

import type { Analysis } from '../src/core/analysis'

const stockholm = `# STOCKHOLM 1.0
#=GF NH ((a:0.1,b:0.2):0.1,c:0.3);
a  ACGU-ACGU
b  ACGUUACGU
c  AC-UUACGU
//
`

describe('alignments', () => {
  it('reads Stockholm, with its tree', () => {
    const alignment = parseAlignment(stockholm)
    expect(alignment.names).toEqual(['a', 'b', 'c'])
    expect(alignment.rows[2]).toBe('AC-UUACGU')
    expect(alignment.tree).toBe('((a:0.1,b:0.2):0.1,c:0.3);')
  })

  it('reads aligned FASTA', () => {
    const alignment = parseAlignment('>x desc\nAC-G\nT\n>y\nACCGT\n')
    expect(alignment).toEqual({ names: ['x', 'y'], rows: ['AC-GT', 'ACCGT'] })
  })

  it('rejects rows of different lengths and duplicate names', () => {
    expect(() => parseAlignment('>x\nACG\n>y\nAC\n')).toThrow(/differ in length/)
    expect(() => parseAlignment('>x\nACG\n>x\nACG\n')).toThrow(/Two rows are called x/)
    expect(() => parseAlignment('>x\nACG\n')).toThrow(/at least two/)
  })

  it('writes Stockholm that reads back the same', () => {
    const alignment = parseAlignment(stockholm)
    expect(parseAlignment(toStockholm(alignment))).toEqual(alignment)
    expect(toStockholm(alignment, { SS_cons: '<<.....>>' })).toMatch(/#=GC SS_cons +<<\.\.\.\.\.>>/)
  })

  it('maps columns to genome positions, on either strand', () => {
    const alignment = parseAlignment(stockholm)
    const forward = referencePositions(alignment, { row: 'c', refName: 'chr', start: 11, reverse: false })
    expect([...forward]).toEqual([10, 11, -1, 12, 13, 14, 15, 16, 17])
    const reverse = referencePositions(alignment, { row: 'a', refName: 'chr', start: 20, reverse: true })
    expect([...reverse]).toEqual([19, 18, 17, 16, -1, 15, 14, 13, 12])
  })

  it('reverse-complements, placing the reference on the other strand', () => {
    const alignment = parseAlignment(stockholm)
    const reference = { row: 'c', refName: 'chr', start: 11, reverse: false }
    const flipped = reverseComplement(alignment, reference)
    // an RNA alignment stays RNA
    expect(flipped.alignment.rows[2]).toBe('ACGUAA-GU')
    expect(flipped.reference).toEqual({ row: 'c', refName: 'chr', start: 18, reverse: true })
    // each residue keeps its genome position
    const before = referencePositions(alignment, reference)
    const after = referencePositions(flipped.alignment, flipped.reference)
    expect([...after].reverse()).toEqual([...before])
  })

  it('slices columns and drops all-gap columns', () => {
    const alignment = parseAlignment('>x\nA--C\n>y\nG--T\n')
    expect(sliceColumns(alignment, 1, 3).rows).toEqual(['--', '--'])
    expect(dropAllGapColumns(alignment)).toEqual({ alignment: { names: ['x', 'y'], rows: ['AC', 'GT'] }, kept: [0, 3] })
  })

  it('says when the tree does not name a row', () => {
    // xrate matches rows to the tree by name, exactly as written, and does
    // not strip the /start-end suffix: a row the tree does not name is not
    // quietly dropped, it changes the fit
    const withTree = (names: string[], tree: string) => ({ names, rows: names.map(() => 'acgt'), tree })
    expect(alignmentProblems(withTree(['x/1-4', 'y'], '(x/1-4:0.1,y:0.1);'))).toEqual([])
    expect(alignmentProblems(withTree(['x/1-4', 'y'], '(x:0.1,y:0.1);'))[0]).toMatch(
      /The tree does not name the row x\/1-4\..*matches rows to the tree by name/s,
    )
    // so an alignment whose tree does not name a row is refused when it is read
    expect(() => parseAlignment('# STOCKHOLM 1.0\n#=GF NH (x:0.1,y:0.1);\nx/1-4 acgt\ny acgt\n//\n')).toThrow(
      /The tree does not name the row/,
    )
    // no tree, no complaint: one is estimated
    expect(alignmentProblems(parseAlignment('>x\nacgt\n>y\nacgt\n'))).toEqual([])
    expect(treeLabels('((human:0.1,chimp:0.12)hc:0.05,(mouse:0.3,rat:0.28)mr:0.07)root;')).toEqual(
      new Set(['human', 'chimp', 'hc', 'mouse', 'rat', 'mr', 'root']),
    )
  })

  it('recognizes protein alignments given to nucleotide analyses', () => {
    const analysis = { name: 'Test', alphabet: 'rna' } as Analysis
    expect(alphabetProblems(analysis, parseAlignment(stockholm))).toEqual([])
    expect(alphabetProblems(analysis, parseAlignment('>x\nMKLVWQE\n>y\nMKLIWQE\n'))[0]).toMatch(/nucleotide/)
  })
})

describe('parameters', () => {
  const analysis = {
    params: [
      { key: 'n', label: 'N', kind: 'integer', default: 5, min: 1, max: 10 },
      { key: 'x', label: 'X', kind: 'number', default: 0.5 },
      { key: 'flag', label: 'Flag', kind: 'boolean', default: false },
      { key: 'c', label: 'C', kind: 'choice', default: 'a', choices: [{ value: 'a', label: 'A' }, { value: 'b', label: 'B' }] },
    ],
  } as unknown as Analysis
  it('fills in defaults and checks values', () => {
    expect(resolveParams(analysis, { n: 7 })).toEqual({ n: 7, x: 0.5, flag: false, c: 'a' })
    expect(() => resolveParams(analysis, { n: 0 })).toThrow(/at least 1/)
    expect(() => resolveParams(analysis, { n: 2.5 })).toThrow(/whole number/)
    expect(() => resolveParams(analysis, { c: 'z' })).toThrow(/not one of/)
  })
})

describe('windows', () => {
  it('uses one window for a short alignment', () => {
    expect(planWindows(500, 1000, 100)).toEqual([{ start: 0, end: 500, coreStart: 0, coreEnd: 500 }])
  })

  it('tiles the alignment with cores, each inside its window with half the overlap as margin', () => {
    for (const [length, size, overlap] of [[2500, 1000, 200], [1001, 1000, 150], [10000, 800, 150], [333, 100, 99]]) {
      const windows = planWindows(length!, size!, overlap!)
      expect(windows[0]!.coreStart).toBe(0)
      expect(windows[windows.length - 1]!.coreEnd).toBe(length)
      windows.forEach((w, k) => {
        expect(w.end - w.start).toBe(size)
        expect(w.start).toBeGreaterThanOrEqual(0)
        expect(w.end).toBeLessThanOrEqual(length!)
        if (k > 0) {
          expect(w.coreStart).toBe(windows[k - 1]!.coreEnd)
          expect(w.coreStart - w.start).toBeGreaterThanOrEqual(Math.floor(overlap! / 2))
        }
        if (k < windows.length - 1) expect(w.end - w.coreEnd).toBeGreaterThanOrEqual(Math.floor(overlap! / 2))
      })
    }
  })

  it('rejects impossible windows', () => {
    expect(() => planWindows(100, 0, 0)).toThrow()
    expect(() => planWindows(100, 10, 10)).toThrow()
    expect(() => planWindows(100, 10, 0, 0)).toThrow(/stride/)
    expect(() => planWindows(100, 10, 0, 1.5)).toThrow(/stride/)
  })

  it('starts every window of a codon grammar in frame', () => {
    // a window that starts out of frame is not an approximation: a codon
    // grammar reads it three columns at a time from its first column, so
    // every codon in it is misread. See doc/Windowing.md.
    for (const [length, size, overlap] of [[9000, 3000, 540], [30000, 6000, 540], [1002, 300, 100], [3000, 999, 1]]) {
      const windows = planWindows(length!, size!, overlap!, 3)
      expect(windows.length).toBeGreaterThan(1)
      expect(windows[0]!.coreStart).toBe(0)
      expect(windows[windows.length - 1]!.coreEnd).toBe(length)
      windows.forEach((window, k) => {
        expect(window.start % 3).toBe(0)
        expect(window.coreStart % 3).toBe(0)
        // the last core runs to the end of the alignment, wherever that is
        if (k < windows.length - 1) expect(window.coreEnd % 3).toBe(0)
        expect(window.coreStart).toBeGreaterThanOrEqual(window.start)
        expect(window.coreEnd).toBeGreaterThan(window.coreStart)
        expect(window.coreEnd).toBeLessThanOrEqual(window.end)
        if (k > 0) expect(window.coreStart).toBe(windows[k - 1]!.coreEnd)
      })
      // every column is annotated by exactly one window
      const covered = new Array<number>(length!).fill(0)
      for (const window of windows) for (let c = window.coreStart; c < window.coreEnd; c++) covered[c]!++
      expect(covered.every((n) => n === 1)).toBe(true)
    }
  })

  it('cuts a codon alignment into windows that hold whole codons', () => {
    // the columns a window covers, read as codons, are the same codons the
    // whole alignment has: a codon is never split across the boundary
    const windows = planWindows(900, 300, 60, 3)
    for (const window of windows) {
      expect((window.end - window.start) % 3).toBe(0)
      for (let c = window.coreStart; c < window.coreEnd; c += 3) {
        // the codon starting at column c in the alignment starts at the same
        // offset within the window
        expect((c - window.start) % 3).toBe(0)
      }
    }
  })

  it('merges per-column results from the window that owns each column', () => {
    const windows = planWindows(10, 6, 2)
    expect(windows.map((w) => [w.start, w.end, w.coreStart, w.coreEnd])).toEqual([[0, 6, 0, 5], [4, 10, 5, 10]])
    expect(mergeRows(windows, ['aaaaaa', 'bbbbbb'], 10)).toBe('aaaaabbbbb')
    expect(mergeRows(windows, ['aaaaaa', undefined], 10)).toBe('aaaaa.....')
    expect(mergeValues(windows, [[0, 1, 2, 3, 4, 5], [40, 50, 60, 70, 80, 90]], 10)).toEqual([0, 1, 2, 3, 4, 50, 60, 70, 80, 90])
  })

  it('gives each span to exactly one window, which contains it whole', () => {
    const windows = planWindows(3000, 1000, 200)
    for (let i = 0; i < 3000; i += 37) {
      for (const span of [1, 50, 199]) {
        const j = i + span
        if (j >= 3000) continue
        const owners = windows.filter((w) => ownsSpan(w, i, j))
        expect(owners.length).toBe(1)
      }
    }
  })
})

describe('structure', () => {
  it('reads base pairs from xrate rows and dot-bracket, including pseudoknots', () => {
    expect(rowPairs('<<..>>.<.>')).toEqual([{ i: 0, j: 5 }, { i: 1, j: 4 }, { i: 7, j: 9 }])
    expect(rowPairs('((..[[..))..]]')).toEqual([{ i: 0, j: 9 }, { i: 1, j: 8 }, { i: 4, j: 13 }, { i: 5, j: 12 }])
    expect(() => rowPairs('<<.>')).toThrow(/never closed/)
    expect(() => rowPairs('<.>>')).toThrow(/closes nothing/)
  })

  it('reads base-pair probabilities from posterior probabilities of pair states', () => {
    const gff = [
      { seqname: 'A', source: 'g', type: 'F', start: 2, end: 9, strand: '.', attributes: { lgPost: '-1' } },
      { seqname: 'A', source: 'g', type: 'G', start: 2, end: 9, strand: '.', attributes: { lgPost: '-2' } },
      { seqname: 'A', source: 'g', type: 'L', start: 3, end: 8, strand: '.', attributes: { lgPost: '0' } },
      { seqname: 'A', source: 'g', type: 'F', start: 5, end: 5, strand: '.', attributes: { lgPost: '0' } },
    ]
    expect(pairProbabilities(gff, ['F', 'G'], 100)).toEqual([{ i: 101, j: 108, probability: 0.75 }])
    expect(pairedProbability([{ i: 1, j: 3, probability: 0.75 }], 5)).toEqual([0, 0.75, 0, 0.75, 0])
  })

  it('finds structured regions and writes their dot-bracket', () => {
    const pairs = rowPairs('<<.<..>.<..>>>..<...>')
    const regions = structuredRegions(pairs)
    expect(regions.map((r) => [r.start, r.end, r.pairs.length])).toEqual([[0, 13, 4], [16, 20, 1]])
    expect(dotBracket(regions[0]!.pairs, 0, 13)).toBe('((.(..).(..)))')
    // dropping a column drops its pair
    expect(dotBracket(regions[0]!.pairs, 0, 13, (c) => c !== 3)).toBe('((.....(..)))')
  })

  it('writes the codon position of each column a coding region covers', () => {
    // positions 10-18, the reference gapped at the third and seventh columns
    const positions = [10, 11, -1, 12, 13, 14, -1, 15, 16, 17]
    // a region over positions 11-15, starting on the first base of a codon:
    // the count runs over the reference's own positions, so a gapped column
    // interrupts the digits without advancing them
    const row = frameAnnotation(positions, [{ start: 11, end: 16 }])
    expect(row).toBe('.0.120.1..')
    // a region that begins mid-codon
    expect(frameAnnotation([10, 11, 12], [{ start: 10, end: 13, phase: 2 }])).toBe('201')
    // nothing outside a region, and nothing where the reference is gapped
    expect(frameAnnotation([-1, 5, 6], [{ start: 6, end: 7 }])).toBe('..0')
    // on the reverse strand the codon is read from the region's last base
    expect(frameAnnotation([10, 11, 12], [{ start: 10, end: 13, strand: -1 }])).toBe('210')
    // and a reverse-complemented alignment has flipped it back
    expect(frameAnnotation([10, 11, 12], [{ start: 10, end: 13, strand: -1 }], true)).toBe('012')
    // where two regions cover a column, the first wins
    expect(frameAnnotation([10, 11], [{ start: 10, end: 13, phase: 1 }, { start: 10, end: 13 }])).toBe('12')
  })

  it('counts the base pairs that covary', () => {
    // column 0 against column 4: gc, cg, gc, ug, so three kinds of pair
    expect(covaryingPairs(['gaaac', 'caaag', 'gaaac', 'uaaag'], [{ i: 0, j: 4 }])).toBe(1)
    // one kind only, however many rows hold it
    expect(covaryingPairs(['gc', 'gc', 'gc'], [{ i: 0, j: 1 }])).toBe(0)
    // a pair that no row resolves, or that only one row does, cannot covary
    expect(covaryingPairs(['g-', '-c'], [{ i: 0, j: 1 }])).toBe(0)
    expect(covaryingPairs(['gc', 'a-', 'nc'], [{ i: 0, j: 1 }])).toBe(0)
    // t reads as u, so a DNA alignment covaries the same way
    expect(covaryingPairs(['GC', 'TG'], [{ i: 0, j: 1 }])).toBe(1)
    // combinations that are not canonical pairs are not counted
    expect(covaryingPairs(['aa', 'cc'], [{ i: 0, j: 1 }])).toBe(0)
    // the wobble counts as a pair, and differs from the Watson-Crick one
    expect(covaryingPairs(['gu', 'gc'], [{ i: 0, j: 1 }])).toBe(1)
  })
})

describe('xrate output', () => {
  const stdout = `# STOCKHOLM 1.0
#=GF NH ((a:0.1,b:0.2):0.1,c:0.3);
a ACGU
b ACGU
#=GF SC_max_G -10.5 bits
#=GF SC_sum_G -9.25 bits
#=GF WIG track type=wiggle_0 name=W
#=GF WIG fixedStep chrom=Alignment1 start=0 step=1
#=GF WIG 0.5
#=GF WIG 0.25
#=GC ROW abba
//
`
  it('reads rows, scores, wiggles and the tree from standard output', () => {
    const output = parseRun({ exitCode: 0, stdout, stderr: '', files: {}, elapsedMs: 0 })
    expect(output.rows).toEqual({ ROW: 'abba' })
    expect(output.scores).toEqual({ SC_max_G: -10.5, SC_sum_G: -9.25 })
    expect(output.wiggles).toEqual({ W: [0.5, 0.25] })
    expect(output.tree).toBe('((a:0.1,b:0.2):0.1,c:0.3);')
  })

  it('reports xrate errors', () => {
    expect(() => parseRun({ exitCode: 1, stdout: '', stderr: 'blah\nERROR: no grammar\n', files: {}, elapsedMs: 0 })).toThrow(/no grammar/)
  })

  it("reads a grammar's parameters and sets its macros", () => {
    const grammar = `(&define CLASSES 4)
(grammar (pgroup ((pA .25) (pC .75)) ((stay 0.9) (leave 0.1))) (rate (kappa 2) (omega 0.5)) (const ((x 1)))
 (const-pgroup ((piA 0.3) (piC 0.2))) (const-rate (mu 1.5))
 (pseudocounts (stay 1e-09) (kappa 0 0.0001)) (expected-counts (stay 44.25)))`
    // the pseudocounts and expected counts a trained grammar carries beside
    // its parameters are not values of them
    expect(grammarParameters(grammar)).toEqual({
      pA: 0.25, pC: 0.75, stay: 0.9, leave: 0.1, kappa: 2, omega: 0.5, x: 1, piA: 0.3, piC: 0.2, mu: 1.5,
    })
    expect(setDefine(grammar, 'CLASSES', 6)).toMatch(/^\(&define CLASSES 6\)/)
    expect(() => setDefine(grammar, 'OTHER', 1)).toThrow(/no \(&define OTHER/)
  })
})

describe('results on the genome', () => {
  const alignment = parseAlignment(`# STOCKHOLM 1.0
ref  AC-GUACGU
x    ACCGUACGU
//
`)
  const reference = { row: 'ref', refName: 'chr', start: 101, reverse: false }

  it('puts per-column values at genome positions, skipping reference gaps', () => {
    const track = valuesTrack(alignment, reference, [1, 2, 3, 4, 5, 6, 7, 8, 9], { id: 'v', name: 'V' })
    expect(track).toMatchObject({ kind: 'values', refName: 'chr', start: 100, values: [1, 2, 4, 5, 6, 7, 8, 9] })
  })

  it('makes features of runs of labelled characters', () => {
    const track = segmentsTrack(alignment, reference, 'aa.abbb.a', { a: { name: 'A', color: 'red' } }, { id: 's', name: 'S' })
    if (track.kind !== 'features') throw new Error('expected features')
    expect(track.features.map((f) => [f.start, f.end, f.name, f.color])).toEqual([[100, 103, 'A', 'red'], [107, 108, 'A', 'red']])
  })

  it('maps base pairs to genome positions, dropping pairs with a reference gap', () => {
    const pairs = [{ i: 0, j: 8, probability: 0.9 }, { i: 2, j: 6 }, { i: 3, j: 5, probability: 0.123456 }]
    const track = basePairsTrack(alignment, reference, pairs, { id: 'p', name: 'P', show: 'arcs' })
    expect(track).toMatchObject({ kind: 'basePairs', refName: 'chr', pairs: [[100, 107, 0.9], [102, 104, 0.123]] })
  })

  it('makes structured regions with structure and sequence', () => {
    const pairs = rowPairs('<<<...>>>')
    const track = structuresTrack(alignment, reference, pairs, { id: 'r', name: 'R' })
    if (track.kind !== 'features') throw new Error('expected features')
    expect(track.features).toHaveLength(1)
    // column 2 is a gap in the reference, so its pair is dropped
    expect(track.features[0]).toMatchObject({ start: 100, end: 108, structure: '((....))', sequence: 'ACGUACGU', basePairs: 2 })
  })
})

describe('track configurations', () => {
  const pairsTrack = (show: 'arcs' | 'probabilities') =>
    ({ kind: 'basePairs', id: show, name: show, refName: 'chr', pairs: [[100, 107, 0.9], [102, 104]], show }) as const
  const context = (adapters: string[]) => ({
    assemblyName: 'asm',
    runId: 'run',
    analysisName: 'A',
    metadata: {},
    hasAdapter: (type: string) => adapters.includes(type),
  })
  const both = context(['BasePairAdapter', 'BasePairProbabilityAdapter'])

  const arcs = { type: 'LinearMarkDisplay', marks: [{ mark: { type: 'link', interpolate: 'nested', bandPosition: 0.5 } }] }

  it('draws base pairs as arcs, held by plugin-rna-arcs when it is installed', () => {
    expect(trackConfiguration(pairsTrack('arcs'), both)).toMatchObject({
      trackId: 'run-arcs',
      type: 'FeatureTrack',
      assemblyNames: ['asm'],
      adapter: { type: 'BasePairAdapter', refName: 'chr', pairs: [[100, 107, 0.9], [102, 104]] },
      displays: [arcs],
    })
  })

  it('shows probabilities with plugin-rna-dotplot when it is installed', () => {
    expect(trackConfiguration(pairsTrack('probabilities'), both)).toMatchObject({
      type: 'HicTrack',
      adapter: { type: 'BasePairProbabilityAdapter', refName: 'chr', pairs: [[100, 107, 0.9], [102, 104]] },
      displays: [{ type: 'LinearHicDisplay' }],
    })
    // without it, the same pairs as arcs
    expect(trackConfiguration(pairsTrack('probabilities'), context(['BasePairAdapter']))).toMatchObject({ displays: [arcs] })
  })

  it('holds base pairs as features without the RNA plugins, drawn the same way', () => {
    const config = trackConfiguration(pairsTrack('arcs'), context([]))
    expect(config).toMatchObject({ type: 'FeatureTrack', adapter: { type: 'FromConfigAdapter' }, displays: [arcs] })
    const { features } = config.adapter as { features: { start: number; mate: { start: number }; score?: number }[] }
    expect(features.map((f) => [f.start, f.mate.start, f.score])).toEqual([[100, 107, 0.9], [102, 104, undefined]])
  })

  it('leaves out empty tracks', () => {
    const result = { tracks: [pairsTrack('arcs'), { ...pairsTrack('probabilities'), pairs: [] }], summary: [], commands: [], files: {} }
    expect(trackConfigurations(result, both).map((t) => t.trackId)).toEqual(['run-arcs'])
  })
})

describe('coding sequence from a feature track', () => {
  const feature = (fields: Record<string, unknown>) => ({ get: (f: string) => fields[f] })

  it('takes the CDS of a transcript, however it is nested', () => {
    const gene = feature({
      type: 'gene',
      start: 100,
      end: 400,
      subfeatures: [
        feature({ type: 'mRNA', start: 100, end: 400, subfeatures: [
          feature({ type: 'CDS', start: 100, end: 200, strand: 1, phase: 0 }),
          feature({ type: 'exon', start: 100, end: 200 }),
          feature({ type: 'CDS', start: 300, end: 400, strand: 1, phase: 2 }),
        ] }),
      ],
    })
    expect(codingRegionsOf([gene])).toEqual([
      // GFF3's phase counts the bases to skip, so phase 2 means one base of the
      // previous codon is here and the first base is its third
      { start: 100, end: 200, phase: 0, strand: 1 },
      { start: 300, end: 400, phase: 1, strand: 1 },
    ])
  })

  it('groups the CDS parts into the transcripts they hang off', () => {
    const gene = feature({
      type: 'gene',
      start: 100,
      end: 900,
      subfeatures: [
        feature({ type: 'mRNA', id: 't1', name: 'GENE1-201', start: 100, end: 900, subfeatures: [
          feature({ type: 'CDS', start: 100, end: 200, strand: 1, phase: 0 }),
          feature({ type: 'exon', start: 100, end: 200 }),
          feature({ type: 'CDS', start: 800, end: 900, strand: 1, phase: 0 }),
        ] }),
        feature({ type: 'mRNA', id: 't2', name: 'GENE1-202', start: 100, end: 300, subfeatures: [
          feature({ type: 'CDS', start: 100, end: 300, strand: 1, phase: 0 }),
        ] }),
      ],
    })
    const transcripts = codingTranscriptsOf([gene])
    // the one with the most coding sequence first: that is the one a region
    // of the gene is most likely to be part of
    expect(transcripts.map((t) => [t.name, t.parts.length])).toEqual([
      ['GENE1-201', 2],
      ['GENE1-202', 1],
    ])
    expect(transcripts[0]!.parts.map((p) => p.start)).toEqual([100, 800])
  })

  it('groups CDS parts that share a name, where a track holds no transcript', () => {
    const transcripts = codingTranscriptsOf([
      feature({ type: 'CDS', name: 'rpoA', start: 100, end: 200, strand: 1, phase: 0 }),
      feature({ type: 'CDS', name: 'rpoA', start: 300, end: 400, strand: 1, phase: 1 }),
      feature({ type: 'CDS', name: 'rpoB', start: 500, end: 560, strand: 1, phase: 0 }),
    ])
    expect(transcripts.map((t) => [t.name, t.parts.length])).toEqual([
      ['rpoA', 2],
      ['rpoB', 1],
    ])
  })

  it('keeps the longest first, so an overlapping frame does not win the columns', () => {
    const regions = codingRegionsOf([
      feature({ type: 'CDS', start: 10, end: 40 }),
      feature({ type: 'CDS', start: 0, end: 100 }),
    ])
    expect(regions.map((r) => r.end - r.start)).toEqual([100, 30])
  })

  it('reads the strand, and leaves everything that is not coding', () => {
    expect(codingRegionsOf([feature({ type: 'CDS', start: 0, end: 9, strand: -1 })])).toEqual([
      { start: 0, end: 9, phase: 0, strand: -1 },
    ])
    expect(codingRegionsOf([feature({ type: 'exon', start: 0, end: 9 })])).toEqual([])
    // a feature with no extent is not a region
    expect(codingRegionsOf([feature({ type: 'CDS', start: 5, end: 5 })])).toEqual([])
  })

  it('offers the feature tracks of the session, but not our own results', () => {
    const session = {
      tracks: [
        { trackId: 'genes', type: 'FeatureTrack', name: 'Genes' },
        { trackId: 'reads', type: 'AlignmentsTrack', name: 'Reads' },
      ],
      sessionTracks: [
        { trackId: 'xrate-xdecoder-1', type: 'FeatureTrack', name: 'XDecoder base pairs' },
        { trackId: 'extra', type: 'FeatureTrack' },
      ],
    }
    expect(featureTracks(session)).toEqual([
      { trackId: 'genes', name: 'Genes' },
      { trackId: 'extra', name: 'extra' },
    ])
  })
})
