// XDecoder: RNA secondary structure in coding regions. A phylo-SCFG that
// models each column's codon position, so that base pairing and the
// constraints of the genetic code are taken into account together
// (RNA-Decoder, Pedersen et al. 2004; revised by Oscar Westesson).

import xdecoder from '@grammars/XDecoder.eg?raw'

import { referencePositions, reverseComplement } from '../core/alignment'
import { frameAnnotation } from '../core/annotations'
import { bandOverlapSpans } from '../core/mixing'
import { basePairsTrack, segmentsTrack, structuresTrack, valuesTrack } from '../core/results'
import { type WindowedStructure, windowedStructure } from './windowedStructure'

import type { Analysis } from '../core/analysis'
import type { AnalysisResult } from '../core/results'

// the grammar's base-pair states: pfoldCodingF{XY} and pfoldCodingFi{XY},
// X and Y the codon positions of the paired columns
const PAIR_STATE = /^pfoldCodingFi?[012][012]$/

const analysis: Analysis = {
  id: 'xdecoder',
  name: 'RNA structure in coding regions (XDecoder)',
  description:
    'Finds conserved RNA structures that overlap protein-coding sequence, with a phylo-grammar that models reading frame and base pairing together, and infers the codon position and substitution rate class of each column. Long alignments are analysed in overlapping windows.',
  alphabet: 'rna',
  params: [
    { key: 'strand', label: 'Strand', kind: 'choice', default: 'forward', choices: [
      { value: 'forward', label: 'As aligned' },
      { value: 'reverse', label: 'Reverse complement (e.g. negative-strand viruses)' },
    ] },
    { key: 'maxSpan', label: 'Longest base pair (columns)', kind: 'integer', default: 150, min: 10, max: 1000,
      help: "xrate's -l: base pairs further apart than this are not considered; time and memory grow in proportion to it" },
    { key: 'window', label: 'Window (columns)', kind: 'integer', default: 800, min: 100, max: 5000,
      help: 'Each window needs roughly 0.25 MB of memory per column at a span of 120' },
    { key: 'tolerance', label: 'Window tolerance', kind: 'choice', default: 'measured', choices: [
      { value: 'measured', label: 'As measured for this grammar \u2014 overlap one longest base pair' },
      { value: '0.1', label: '0.1 \u2014 overlap twice the longest base pair' },
      { value: '0.01', label: '0.01 \u2014 overlap four times the longest base pair' },
    ], help: "How close a windowed run's base-pair probabilities should be to a run on the whole alignment. XDecoder is the documented exception to the general rule: outside a structure it redraws the reading frame and rate class at every column, so it carries no state from one structure to the next, and an overlap of one span measured exact (doc/Windowing.md). The general rule needs two spans for 0.1 and four for 0.01" },
    { key: 'minProbability', label: 'Smallest base-pair probability shown', kind: 'number', default: 0.05, min: 0.001, max: 1, step: 0.01 },
    { key: 'train', label: 'Fit the rate classes to this alignment first', kind: 'boolean', default: false,
      help: "XDecoder holds its rates and its 16 pairing probabilities at RNA-Decoder's published values, as const-rate and const-pgroup; what training fits is the four rate-class multipliers, which say how much faster each class evolves. It costs one more run of the grammar for every round of EM, so it is off by default" },
    { key: 'trainWindows', label: 'Windows to fit on', kind: 'integer', default: 3, min: 1, max: 20,
      help: 'Spread evenly along the alignment, and fitted together in one job, so the result is a model of the whole alignment rather than of one region. Only used when fitting' },
    { key: 'trainColumns', label: 'Columns to fit on per window', kind: 'integer', default: 250, min: 50, max: 2000,
      help: 'Each sampled window is cut to this many columns. Fitting costs what annotating does, once per round, and that grows with the cube of the columns' },
    { key: 'frameTrack', label: 'Reading frame from a coding-sequence track', kind: 'track', default: '', reads: 'codingRegions',
      help: "Holds each column the track's coding sequence covers to the frame that it gives, instead of letting the grammar infer one, and leaves every other column free. The structure is then predicted within a frame that is already known, which is worth having where the annotation is trustworthy and the alignment is not" },
  ],
  async run(run, input, params) {
    const { alignment, reference } = params.strand === 'reverse' ? reverseComplement(input.alignment, input.reference) : input
    const withTree = await run.withTree(alignment)
    const maxSpan = params.maxSpan as number
    const measured = params.tolerance === 'measured'
    const spans = measured ? 1 : bandOverlapSpans(Number(params.tolerance))
    const positions = referencePositions(withTree, reference)
    // the frame each coding region gives, as a row for xrate to hold the parse
    // to; '.' leaves a column free, so the run is constrained only where the
    // annotation reaches
    const regions = input.codingRegions ?? []
    const columnAnnotations = regions.length
      ? { RdFrame: frameAnnotation(positions, regions, params.strand === 'reverse') }
      : undefined
    const toResult = (result: WindowedStructure): AnalysisResult => {
      // the reading frame of each column, relative to the genome: a codon
      // position X at genome position p means codons start at positions
      // congruent to p - X (forward) or p + X (reverse) modulo 3
      const codonPositions = result.rows.RdFrame ?? ''
      let frames = ''
      for (let c = 0; c < codonPositions.length; c++) {
        const x = Number(codonPositions[c])
        const p = positions[c]!
        frames += p >= 0 && x >= 0 && x <= 2 && codonPositions[c] !== '.' ? String((((reference.reverse ? p + x : p - x) % 3) + 3) % 3) : '.'
      }
      const rate = [...(result.rows.SubRate ?? '')].map((ch) => (/[1-9]/.test(ch) ? Number(ch) : Number.NaN))
      return {
        tracks: [
          basePairsTrack(withTree, reference, result.structure, {
            id: 'pairs', name: 'XDecoder base pairs', show: 'arcs',
            description: 'The most likely structure (CYK parse), each pair with its posterior probability',
          }),
          basePairsTrack(withTree, reference, result.probabilities, {
            id: 'pair-probabilities', name: 'XDecoder base-pair probabilities', show: 'probabilities',
            description: 'Posterior probability of every base pair above the threshold',
          }),
          structuresTrack(withTree, reference, result.structure, {
            id: 'structures', name: 'XDecoder structures',
            description: 'Structured regions, with their dot-bracket structure and sequence',
          }),
          valuesTrack(withTree, reference, result.wiggles.pairProb ?? [], {
            id: 'pairing', name: 'XDecoder pairing probability', min: 0, max: 1,
            description: 'Posterior probability that each position is paired',
          }),
          segmentsTrack(withTree, reference, frames, {
            0: { name: 'frame 0', color: '#1b9e77' },
            1: { name: 'frame 1', color: '#d95f02' },
            2: { name: 'frame 2', color: '#7570b3' },
          }, {
            id: 'frame', name: 'XDecoder reading frame',
            description: 'Runs of columns in the same reading frame, numbered by the genome position of codon starts modulo 3',
          }),
          valuesTrack(withTree, reference, rate, {
            id: 'rate', name: 'XDecoder rate class', min: 1, max: 4,
            description: 'Substitution rate class (1 slowest to 4 fastest) of positions outside structures',
          }),
        ],
        summary: result.summary,
        commands: run.commands,
        files: run.inputs,
      }
    }
    const result = await windowedStructure(run, withTree, {
      grammar: xdecoder,
      grammarName: 'XDecoder.eg',
      structureRow: 'SS_cons',
      pairStates: (name) => PAIR_STATE.test(name),
      maxSpan,
      tolerance: measured ? 0.1 : Number(params.tolerance),
      // one span, not two, unless the user asks for the general rule: see
      // tolerance and overlapSpans in windowedStructure.ts
      ...(measured
        ? {
            overlapSpans: 1,
            overlapNote:
              'XDecoder carries no state between structures, so one span of overlap measured exact for this grammar on simulated and viral alignments; that is a property of this grammar, not a bound that holds in general',
          }
        : {}),
      window: Math.max(params.window as number, 2 * spans * maxSpan + 1),
      minProbability: params.minProbability as number,
      ...(columnAnnotations ? { columnAnnotations } : {}),
      ...(params.train
        ? {
            train: {
              windows: params.trainWindows as number,
              columnLimit: params.trainColumns as number,
              label: 'Fit the rate classes',
            },
          }
        : {}),
      label: 'Run XDecoder',
      reference,
      onPartial: (partial) => run.partial(toResult(partial)),
    })
    return toResult(result)
  },
}

export default analysis
