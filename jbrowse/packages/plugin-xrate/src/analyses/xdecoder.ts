// XDecoder: RNA secondary structure in coding regions. A phylo-SCFG that
// models each column's codon position, so that base pairing and the
// constraints of the genetic code are taken into account together
// (RNA-Decoder, Pedersen et al. 2004; revised by Oscar Westesson).

import xdecoder from '@grammars/XDecoder.eg?raw'

import { referencePositions, reverseComplement } from '../core/alignment'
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
    { key: 'minProbability', label: 'Smallest base-pair probability shown', kind: 'number', default: 0.05, min: 0.001, max: 1, step: 0.01 },
  ],
  async run(run, input, params) {
    const { alignment, reference } = params.strand === 'reverse' ? reverseComplement(input.alignment, input.reference) : input
    const withTree = await run.withTree(alignment)
    const maxSpan = params.maxSpan as number
    const positions = referencePositions(withTree, reference)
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
      // one span, not two: see overlapSpans in windowedStructure.ts
      overlapSpans: 1,
      window: Math.max(params.window as number, maxSpan + 1),
      minProbability: params.minProbability as number,
      label: 'Run XDecoder',
      reference,
      onPartial: (partial) => run.partial(toResult(partial)),
    })
    return toResult(result)
  },
}

export default analysis
