// Conserved and accelerated regions: which columns evolve more slowly, or
// faster, than the neutral rate.
//
// A phylo-HMM in the manner of PhastCons, extended with faster classes
// (grammars/analyses/conservation-acceleration.eg): five rate classes that
// scale a neutral HKY85 model by rho = 0.1, 0.3, 1, 3 and 10. The neutral
// model is trained first (analyses/neutralModel.ts), then the class
// frequencies and the probability of staying in a class, then the alignment
// is annotated. The rhos are fixed, so "conserved" and "accelerated" keep
// their meaning whatever training does.

import conservationAcceleration from '@grammars/analyses/conservation-acceleration.eg?raw'

import { NEUTRAL_GRAMMAR_PARAM, NEUTRAL_MODEL_PARAM, neutralModel, neutralModelProblems, neutralModelSummary, withNeutralModel } from './neutralModel'
import { type WindowedAnnotation, meanSegment, windowedAnnotation } from './windowedAnnotation'
import { segmentsTrack, valuesTrack } from '../core/results'

import type { Analysis } from '../core/analysis'
import type { AnalysisResult, SummaryItem } from '../core/results'

// The grammar's five classes: the rho of each, and how it reads. Class 3 is
// neutral (rho = 1); these are the const-rate block of the grammar, and the
// analysis does not change them.
const CLASSES = [
  { label: '1', rho: 0.1, name: 'Conserved (rate 0.1)', color: '#2166ac' },
  { label: '2', rho: 0.3, name: 'Conserved (rate 0.3)', color: '#67a9cf' },
  { label: '3', rho: 1, name: 'Neutral (rate 1)', color: '#bdbdbd' },
  { label: '4', rho: 3, name: 'Accelerated (rate 3)', color: '#ef8a62' },
  { label: '5', rho: 10, name: 'Accelerated (rate 10)', color: '#b2182b' },
]

const analysis: Analysis = {
  id: 'conservation',
  name: 'Conserved and accelerated regions',
  description:
    'Finds the regions of an alignment that evolve more slowly (conserved) or faster (accelerated) than the neutral rate, with a phylo-HMM of five rate classes in the manner of PhastCons. A neutral HKY85 model is trained first, then the class frequencies and how long a region stays in a class.',
  alphabet: 'dna',
  params: [
    NEUTRAL_MODEL_PARAM,
    NEUTRAL_GRAMMAR_PARAM,
    {
      key: 'train',
      label: 'Fit the class frequencies and segment lengths',
      kind: 'boolean',
      default: true,
      help:
        'Train the probability of each class and of staying in it (EM, one job on the whole alignment). Without it the grammar\u2019s starting values are used, which makes the run faster but the segments arbitrary in length. The class rates are fixed either way.',
    },
    {
      key: 'window',
      label: 'Window (columns)',
      kind: 'integer',
      default: 5000,
      min: 500,
      max: 100000,
      help:
        'Alignments longer than this are annotated in overlapping windows, in parallel. A phylo-HMM costs memory in proportion to the window, so windows can be large: several thousand columns, at which width even a conservative overlap is a small part of the work.',
    },
    {
      key: 'tolerance',
      label: 'Window tolerance',
      kind: 'choice',
      default: '0.01',
      choices: [
        { value: '0.1', label: '0.1' },
        { value: '0.01', label: '0.01' },
      ],
      help:
        'How close a windowed run\u2019s posteriors should be to a run on the whole alignment. The overlap follows from it and from the grammar\u2019s fitted mixing rate; the summary says what it came to.',
    },
  ],
  validate(_input, params) {
    return neutralModelProblems(params)
  },
  async run(run, input, params) {
    const { reference } = input
    const alignment = await run.withTree(input.alignment)
    const neutral = await neutralModel(run, alignment, params)

    const toResult = (annotation: WindowedAnnotation): AnalysisResult => {
      const mean = (wiggle: string) => annotation.wiggles[wiggle] ?? []
      const tracks = [
        segmentsTrack(
          alignment,
          reference,
          annotation.rows.RATE ?? '',
          Object.fromEntries(CLASSES.map((c) => [c.label, { name: c.name, color: c.color, score: c.rho }])),
          {
            id: 'rate',
            name: 'Rate class',
            description: 'Runs of columns in the same most likely (CYK) rate class, named and colored by the class\u2019s rate relative to neutral',
          },
        ),
        valuesTrack(alignment, reference, mean('Conserved'), {
          id: 'conserved',
          name: 'Conserved',
          min: 0,
          max: 1,
          description: 'Posterior probability that a column is in a class slower than neutral (rate 0.1 or 0.3)',
        }),
        valuesTrack(alignment, reference, mean('Accelerated'), {
          id: 'accelerated',
          name: 'Accelerated',
          min: 0,
          max: 1,
          description: 'Posterior probability that a column is in a class faster than neutral (rate 3 or 10)',
        }),
        valuesTrack(alignment, reference, mean('MeanRate'), {
          id: 'mean-rate',
          name: 'Mean rate',
          min: 0,
          max: 10,
          description: 'Posterior mean of the rate relative to neutral: below 1 conserved, above 1 accelerated',
        }),
      ]
      return {
        tracks,
        summary: [
          ...annotation.summary,
          ...neutralModelSummary(neutral),
          ...classSummary(annotation),
        ],
        commands: run.commands,
        files: { ...run.inputs, [neutral.fileName]: neutral.grammar },
      }
    }

    const annotation = await windowedAnnotation(run, alignment, {
      grammar: withNeutralModel(conservationAcceleration, neutral),
      grammarName: 'conservation-acceleration.eg',
      train: params.train as boolean,
      window: params.window as number,
      tolerance: Number(params.tolerance),
      trainLabel: params.train ? 'Fit the rate classes' : 'Expand the grammar',
      label: 'Annotate the rate classes',
      reference,
      onPartial: (partial) => run.partial(toResult(partial)),
    })
    return toResult(annotation)
  },
}

function classSummary(annotation: WindowedAnnotation): SummaryItem[] {
  const { parameters, rows } = annotation
  const digits = (x: number | undefined) => (x === undefined || !Number.isFinite(x) ? '?' : String(Number(x.toPrecision(3))))
  const row = rows.RATE ?? ''
  const columns = [...row].filter((character) => character !== '.').length
  const share = (labels: string[]) => {
    const n = [...row].filter((character) => labels.includes(character)).length
    return columns ? `${((100 * n) / columns).toFixed(1)}% (${n} columns)` : '0'
  }
  const items: SummaryItem[] = [
    {
      label: 'Most likely class',
      value: `${share(['1', '2'])} conserved, ${share(['3'])} neutral, ${share(['4', '5'])} accelerated`,
      detail: `of ${columns} columns, by the most likely (CYK) class; the Conserved and Accelerated tracks give the posterior probability column by column`,
    },
    {
      label: 'Class frequencies',
      value: CLASSES.map((c) => digits(parameters[`q${c.label}`])).join(' '),
      detail: `rates ${CLASSES.map((c) => c.rho).join(' ')} relative to neutral, slowest first`,
    },
  ]
  if (parameters.stay !== undefined) {
    const lengths = CLASSES.map((c) => meanSegment(parameters, `q${c.label}`))
    items.push({
      label: 'Staying in a class',
      value: digits(parameters.stay),
      detail: `mean length of a run of each class: ${lengths.map((l) => digits(l)).join(', ')} columns`,
    })
  }
  if (annotation.trainedBits !== undefined) {
    items.push({ label: 'Log-likelihood', value: `${annotation.trainedBits.toFixed(2)} bits`, detail: 'of the fitted model on this alignment' })
  }
  return items
}

export default analysis
