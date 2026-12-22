// Conserved RNA secondary structure, predicted by Pfold (a phylo-SCFG) from
// an alignment of homologous RNAs or genomic regions.

import pfold from '@grammars/pfold.eg?raw'
import rfam from '@grammars/rfam.eg?raw'

import { columns, reverseComplement } from '../core/alignment'
import { bandOverlapSpans } from '../core/mixing'
import { pairedProbability } from '../core/structure'
import { basePairsTrack, structuresTrack, valuesTrack } from '../core/results'
import { type WindowedStructure, windowedStructure } from './windowedStructure'

import type { Analysis } from '../core/analysis'
import type { AnalysisResult } from '../core/results'

// the row each grammar writes its structure to, and its base-pair state
const GRAMMARS: Record<string, { text: string; file: string; row: string; pairStates: string[] }> = {
  pfold: { text: pfold, file: 'pfold.eg', row: 'PFOLD', pairStates: ['pfoldF'] },
  rfam: { text: rfam, file: 'rfam.eg', row: 'SS_cons', pairStates: ['pfoldF'] },
}

const analysis: Analysis = {
  id: 'rna-structure',
  name: 'RNA secondary structure (Pfold)',
  description:
    'Predicts conserved RNA secondary structure with Pfold, a phylogenetic stochastic context-free grammar, and the posterior probability of each base pair. Long alignments are analysed in overlapping windows.',
  alphabet: 'rna',
  params: [
    {
      key: 'grammar',
      label: 'Model',
      kind: 'choice',
      default: 'pfold',
      choices: [
        { value: 'pfold', label: 'Pfold (Knudsen and Hein)' },
        { value: 'rfam', label: 'Pfold trained on Rfam' },
      ],
    },
    { key: 'strand', label: 'Strand', kind: 'choice', default: 'forward', choices: [
      { value: 'forward', label: 'As aligned' },
      { value: 'reverse', label: 'Reverse complement' },
    ] },
    { key: 'maxSpan', label: 'Longest base pair (columns)', kind: 'integer', default: 200, min: 10, max: 2000,
      help: "xrate's -l: base pairs further apart than this are not considered, which makes time and memory grow linearly with the alignment's length" },
    { key: 'window', label: 'Window (columns)', kind: 'integer', default: 1000, min: 50, max: 20000 },
    { key: 'tolerance', label: 'Window tolerance', kind: 'choice', default: '0.1', choices: [
      { value: '0.1', label: '0.1 \u2014 overlap twice the longest base pair' },
      { value: '0.01', label: '0.01 \u2014 overlap four times the longest base pair' },
    ], help: "How close a windowed run's base-pair probabilities should be to a run on the whole alignment. The overlap follows from it (doc/Windowing.md measured it), and the window is enlarged if it cannot hold both overlaps and a core, so a tighter tolerance costs both time and memory" },
    { key: 'minProbability', label: 'Smallest base-pair probability shown', kind: 'number', default: 0.05, min: 0.001, max: 1, step: 0.01 },
  ],
  async run(run, input, params) {
    const grammar = GRAMMARS[params.grammar as string]!
    const { alignment, reference } = params.strand === 'reverse' ? reverseComplement(input.alignment, input.reference) : input
    const withTree = await run.withTree(alignment)
    const toResult = (result: WindowedStructure): AnalysisResult => ({
      tracks: [
        basePairsTrack(withTree, reference, result.structure, {
          id: 'pairs', name: 'Pfold base pairs', show: 'arcs',
          description: 'The most likely structure (CYK parse), each pair with its posterior probability',
        }),
        basePairsTrack(withTree, reference, result.probabilities, {
          id: 'pair-probabilities', name: 'Pfold base-pair probabilities', show: 'probabilities',
          description: 'Posterior probability of every base pair above the threshold',
        }),
        structuresTrack(withTree, reference, result.structure, {
          id: 'structures', name: 'Pfold structures',
          description: 'Structured regions of the predicted structure, with their dot-bracket structure and sequence',
        }),
        valuesTrack(withTree, reference, pairedProbability(result.probabilities, columns(alignment)), {
          id: 'paired', name: 'Pfold pairing probability', min: 0, max: 1,
          description: 'Posterior probability that each position is paired',
        }),
      ],
      summary: result.summary,
      commands: run.commands,
      files: run.inputs,
    })
    const result = await windowedStructure(run, withTree, {
      grammar: grammar.text,
      grammarName: grammar.file,
      structureRow: grammar.row,
      pairStates: (name) => grammar.pairStates.includes(name),
      maxSpan: params.maxSpan as number,
      tolerance: Number(params.tolerance),
      // room for both overlaps plus a core, so windows make progress and the
      // overlap the tolerance asks for is not silently halved
      window: Math.max(params.window as number, 2 * bandOverlapSpans(Number(params.tolerance)) * (params.maxSpan as number) + 1),
      minProbability: params.minProbability as number,
      label: 'Predict structure',
      reference,
      onPartial: (partial) => run.partial(toResult(partial)),
    })
    return toResult(result)
  },
}

export default analysis
