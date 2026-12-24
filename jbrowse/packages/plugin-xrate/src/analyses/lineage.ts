// Lineage-specific acceleration: on which branch of the tree did a region's
// rate change?
//
// A phylo-HMM in the manner of DLESS (grammars/analyses/lineage-acceleration.eg):
// a conserved state, a neutral state, and for each named non-root node a
// state in which the branch leading to it (or, with SELECT ':', the whole
// clade below it) is accelerated and the rest of the tree conserved. The
// three rates are trained along with the state frequencies, because a neutral
// model fitted to a whole alignment is biased by its conserved columns.
//
// Which branch accelerated is the point of the analysis, so the headline
// track is one row of segments labelled with the branch, not B anonymous
// wiggles: with 22 branches the grammar writes 22 ACC_ rows, and only a few
// of them ever carry anything.

import lineageAcceleration from '@grammars/analyses/lineage-acceleration.eg?raw'

import { NEUTRAL_GRAMMAR_PARAM, NEUTRAL_MODEL_PARAM, neutralModel, neutralModelProblems, neutralModelSummary, withNeutralModel } from './neutralModel'
import { type WindowedAnnotation, meanSegment, windowedAnnotation } from './windowedAnnotation'
import { segmentsTrack, valuesTrack } from '../core/results'
import { setDefine } from '../core/xrateOutput'

import type { Analysis } from '../core/analysis'
import type { AnalysisResult, ResultTrack, SegmentLabel, SummaryItem } from '../core/results'

// Colors for the branches, from a fixed palette in the order the branches
// appear, so that a branch's segments and its wiggle agree.
const BRANCH_COLORS = [
  '#e6194b', '#3cb44b', '#4363d8', '#f58231', '#911eb4', '#46a9a9', '#bcbd22', '#f032e6',
  '#9a6324', '#008080', '#808000', '#000075', '#e377c2', '#7f7f7f', '#17becf', '#8c564b',
]

// The characters that stand for branches in the row the segments are built
// from: printable, one per branch, and never '.' (which means "no segment").
const branchCharacter = (index: number) => String.fromCharCode(33 + (index < 13 ? index : index + 1))

interface Branch {
  // the node the accelerated branch leads to, as the tree names it
  node: string
  // the grammar's row and wiggle for it
  row: string
  character: string
  color: string
  // columns whose most likely state is "accelerated on this branch"
  columns: number
  // the largest posterior probability of this branch at any column
  peak: number
}

const analysis: Analysis = {
  id: 'lineage',
  name: 'Lineage-specific acceleration',
  description:
    'Finds regions that are conserved over most of the tree but evolve faster on one branch, or in one clade, with a phylo-HMM in the manner of DLESS: one state per branch, in which that branch is accelerated and the others conserved. The three rates are trained, so the alignment itself says what conserved and accelerated mean.',
  alphabet: 'dna',
  params: [
    NEUTRAL_MODEL_PARAM,
    NEUTRAL_GRAMMAR_PARAM,
    {
      key: 'select',
      label: 'What accelerates',
      kind: 'choice',
      default: 'branch',
      choices: [
        { value: 'branch', label: 'One branch at a time' },
        { value: 'clade', label: 'A whole clade at a time' },
      ],
      help: 'Whether each state accelerates the single branch leading to a node, or every branch of the clade below it (including that one).',
    },
    {
      key: 'train',
      label: 'Fit the rates and state frequencies',
      kind: 'boolean',
      default: true,
      help:
        'Train the conserved, neutral and accelerated rates along with the state frequencies. This is on by default because a neutral model trained on a whole alignment is biased by the alignment\u2019s own conserved columns, and fixed rates then misclassify them.',
    },
    {
      key: 'branchTracks',
      label: 'A wiggle for each branch',
      kind: 'choice',
      default: 'signal',
      choices: [
        { value: 'signal', label: 'Only branches with a called segment' },
        { value: 'all', label: 'Every branch' },
        { value: 'none', label: 'None: the segments track only' },
      ],
      help:
        'The grammar writes the posterior probability of acceleration on every branch, which on a 12-taxon tree is 22 tracks, almost all of them empty. The segments track names the branch for each accelerated region, so the per-branch wiggles are only worth showing where something was called.',
    },
    { key: 'window', label: 'Window (columns)', kind: 'integer', default: 5000, min: 500, max: 100000 },
    {
      key: 'tolerance',
      label: 'Window tolerance',
      kind: 'choice',
      default: '0.01',
      choices: [
        { value: '0.1', label: '0.1' },
        { value: '0.01', label: '0.01' },
      ],
    },
  ],
  validate(input, params) {
    const problems = neutralModelProblems(params)
    if (input.alignment.rows.length < 3) {
      problems.push('Lineage-specific acceleration needs at least three sequences, so that the tree has a branch to single out')
    }
    return problems
  },
  async run(run, input, params) {
    const { reference } = input
    const alignment = await run.withTree(input.alignment)
    const neutral = await neutralModel(run, alignment, params)
    const grammar = setDefine(withNeutralModel(lineageAcceleration, neutral), 'SELECT', params.select === 'clade' ? ':' : '=')

    const toResult = (annotation: WindowedAnnotation): AnalysisResult => {
      const branches = readBranches(annotation)
      const tracks: ResultTrack[] = [
        segmentsTrack(alignment, reference, branchRow(annotation, branches), branchLabels(branches), {
          id: 'branch',
          name: `Accelerated ${params.select === 'clade' ? 'clade' : 'branch'}`,
          description:
            'Runs of columns whose most likely state is acceleration on one branch, named and colored by the node that branch leads to. This is the answer to "which lineage?"; the per-branch wiggles give the posterior probability column by column.',
        }),
        segmentsTrack(
          alignment,
          reference,
          annotation.rows.CLASS ?? '',
          {
            c: { name: 'Conserved', color: '#2166ac' },
            n: { name: 'Neutral', color: '#bdbdbd' },
            a: { name: 'Accelerated on a branch', color: '#b2182b' },
          },
          {
            id: 'class',
            name: 'State',
            description: 'Runs of columns in the same most likely (CYK) state: conserved on every branch, neutral on every branch, or accelerated on one',
          },
        ),
        valuesTrack(alignment, reference, annotation.wiggles.Conserved ?? [], {
          id: 'conserved',
          name: 'Conserved',
          min: 0,
          max: 1,
          description: 'Posterior probability that every branch is at the conserved rate',
        }),
        valuesTrack(alignment, reference, annotation.wiggles.Accelerated ?? [], {
          id: 'accelerated',
          name: 'Accelerated (any branch)',
          min: 0,
          max: 1,
          description: 'Posterior probability of acceleration on some branch: the sum over the branch states',
        }),
      ]
      const shown =
        params.branchTracks === 'none' ? [] : params.branchTracks === 'all' ? branches : branches.filter((branch) => branch.columns > 0)
      for (const branch of shown) {
        tracks.push(
          valuesTrack(alignment, reference, annotation.wiggles[branch.row] ?? [], {
            id: `acc-${branch.node}`,
            name: `Accelerated on ${branch.node}`,
            min: 0,
            max: 1,
            description: `Posterior probability that this column is accelerated on the branch leading to ${branch.node} and conserved elsewhere`,
          }),
        )
      }
      return {
        tracks,
        summary: [
          ...annotation.summary,
          ...neutralModelSummary(neutral),
          ...lineageSummary(annotation, branches, shown.length),
        ],
        commands: run.commands,
        files: { ...run.inputs, [neutral.fileName]: neutral.grammar },
      }
    }

    const annotation = await windowedAnnotation(run, alignment, {
      grammar,
      grammarName: 'lineage-acceleration.eg',
      train: params.train as boolean,
      window: params.window as number,
      tolerance: Number(params.tolerance),
      trainLabel: params.train ? 'Fit the rates and states' : 'Expand the grammar',
      label: 'Annotate the accelerated branches',
      reference,
      onPartial: (partial) => run.partial(toResult(partial)),
    })
    const annotated = toResult(annotation)
    if (!readBranches(annotation).length) {
      throw new Error(
        'The grammar got no branch states: the tree\u2019s internal nodes have no names, and the analysis needs them to tell the branches apart. Give the alignment a #=GF NH tree with named nodes, or let the analysis estimate one (xrate names the nodes of the trees it estimates).',
      )
    }
    return annotated
  },
}

// The branches the grammar was built for, from the rows it wrote, with how
// much each one explains.
function readBranches(annotation: WindowedAnnotation): Branch[] {
  const branches: Branch[] = []
  for (const row of Object.keys(annotation.rows).sort()) {
    if (!row.startsWith('ACC_')) continue
    const node = row.slice('ACC_'.length)
    const called = annotation.rows[row] ?? ''
    const wiggle = annotation.wiggles[row] ?? []
    branches.push({
      node,
      row,
      character: '',
      color: '',
      columns: [...called].filter((character) => character === '1').length,
      peak: wiggle.reduce((best, value) => (Number.isFinite(value) ? Math.max(best, value) : best), 0),
    })
  }
  // most explanatory first, so the colors and the summary agree with what
  // the reader is looking for
  branches.sort((a, b) => b.columns - a.columns || b.peak - a.peak || a.node.localeCompare(b.node))
  branches.forEach((branch, index) => {
    branch.character = branchCharacter(index)
    branch.color = BRANCH_COLORS[index % BRANCH_COLORS.length]!
  })
  return branches
}

// One row of characters, one per column, saying which branch (if any) the
// column's most likely state accelerates: the B separate ACC_ rows collapsed
// into the one row the segments are built from.
function branchRow(annotation: WindowedAnnotation, branches: Branch[]) {
  const length = (annotation.rows.CLASS ?? '').length
  const row = new Array<string>(length).fill('.')
  for (const branch of branches) {
    const called = annotation.rows[branch.row] ?? ''
    for (let column = 0; column < length; column++) if (called[column] === '1') row[column] = branch.character
  }
  return row.join('')
}

function branchLabels(branches: Branch[]): Record<string, SegmentLabel> {
  return Object.fromEntries(branches.map((branch) => [branch.character, { name: branch.node, color: branch.color }]))
}

function lineageSummary(annotation: WindowedAnnotation, branches: Branch[], wiggles: number): SummaryItem[] {
  const { parameters } = annotation
  const digits = (x: number | undefined) => (x === undefined || !Number.isFinite(x) ? '?' : String(Number(x.toPrecision(3))))
  const called = branches.filter((branch) => branch.columns > 0)
  const items: SummaryItem[] = [
    {
      label: 'Accelerated branches',
      value: called.length ? called.map((branch) => `${branch.node} (${branch.columns})`).join(', ') : 'none',
      detail: called.length
        ? `columns whose most likely state is acceleration on that branch, of ${branches.length} branches with a state. ${
            wiggles ? `${wiggles} per-branch wiggle tracks are shown` : 'Per-branch wiggles are not shown'
          }`
        : `no column's most likely state is acceleration, on any of the ${branches.length} branches with a state`,
    },
  ]
  const rates = ['conserved', 'neutral', 'accelerated'].map((kind) => parameters[`rho_${kind}`])
  if (rates.every((rate) => rate !== undefined)) {
    const ordered = rates[2]! > rates[0]!
    items.push({
      label: 'Rates',
      value: `conserved ${digits(rates[0])}, neutral ${digits(rates[1])}, accelerated ${digits(rates[2])}`,
      detail: ordered
        ? 'relative to the neutral model, fitted to this alignment; the accelerated rate is above the conserved one, as the analysis assumes'
        : 'WARNING: the fitted accelerated rate is not above the conserved one, so the states do not mean what their names say. Read nothing into the tracks until this is fixed \u2014 fewer, longer branches or a longer alignment usually fix it',
    })
  }
  if (parameters.stay !== undefined) {
    items.push({
      label: 'Staying in a state',
      value: digits(parameters.stay),
      detail: `state frequencies: conserved ${digits(parameters.q_C)}, neutral ${digits(parameters.q_N)}, accelerated ${digits(
        branches.reduce((total, branch) => total + (parameters[`q_A_${branch.node}`] ?? 0), 0),
      )} in total. Mean length of a conserved run: ${digits(meanSegment(parameters, 'q_C'))} columns`,
    })
  }
  if (annotation.trainedBits !== undefined) {
    items.push({ label: 'Log-likelihood', value: `${annotation.trainedBits.toFixed(2)} bits`, detail: 'of the fitted model on this alignment' })
  }
  return items
}

export default analysis
