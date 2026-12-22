// Training a grammar: fit any grammar's parameters to the alignment by EM and
// show what each round did.
//
// This is not an annotation analysis: it produces a grammar, not tracks, so
// its results are tables: the log-likelihood of each round, and the
// parameters that moved. xrate's own cautions are carried through: a round
// whose log-likelihood fell, and a round whose rate-matrix counts had to be
// clamped, are both marked, because a run that ended on either is not a
// converged fit.

import rev from '@grammars/rev.eg?raw'

import { columns } from '../core/alignment'
import { grammarWindowing } from '../core/mixing'
import { parameterChanges, trainingWithParameters } from '../core/training'
import { grammarParameters } from '../core/xrateOutput'

import type { Analysis, AnalysisInput, Params } from '../core/analysis'
import type { Training } from '../core/training'
import type { AnalysisResult, ResultTable, SummaryItem } from '../core/results'
import type { AnalysisRun } from '../core/run'

const TRAINED = 'trained.eg'
const TRAINING_LOG = 'training-log.eg'

// The default column limit for a grammar whose dynamic programming is not
// linear in the alignment's length. It is a default, not a rule: the
// `maxColumns` parameter overrides it, and 0 lifts it entirely.
//
// Annotation of a long alignment is rescued by running it in windows, with a
// band: the error that introduces is bounded, and doc/Windowing.md bounds it.
// Training is not, because every round's expected counts are summed over the
// whole alignment and a banded window's counts are not the alignment's. So
// the only thing that makes a long alignment tractable here is a shorter
// alignment.
export const DEFAULT_COLUMN_LIMIT = 500

// Why a grammar's training cost is not linear in the alignment's length, or
// undefined when it is.
//
// The dynamic programming is over subsequences rather than columns as soon as
// a rule emits a terminal at each end (`S -> a S a*`), which is quadratic;
// a rule that continues as two nonterminals adds a sum over the split point,
// which is cubic. xrate skips the bifurcation loop when a grammar has none
// (src/ecfg/ecfgdp.cc), so the two costs really are different.
//
// A context-dependent grammar (dinuc.eg and its kin) is not covered: it is not
// windowable exactly, but its cost is still linear in the alignment's length.
export function superlinearCost(grammarText: string): { why: string; cost: string } | undefined {
  let windowing
  try {
    windowing = grammarWindowing(grammarText)
  } catch {
    return undefined // an unreadable grammar is xrate's to complain about
  }
  if (windowing.bifurcations) {
    return {
      why: 'a rule that continues as two nonterminals',
      cost: 'cubic in the alignment’s length, and quadratic in memory',
    }
  }
  if (windowing.pairEmissions) {
    return {
      why: 'a rule that emits a terminal at each end',
      cost: 'quadratic in the alignment’s length, in time and in memory',
    }
  }
  return undefined
}

export function columnLimitProblems(grammarText: string, columnCount: number, limit: number): string[] {
  if (limit <= 0) return []
  if (columnCount <= limit) return []
  const superlinear = superlinearCost(grammarText)
  if (!superlinear) return []
  return [
    `This grammar has ${superlinear.why}, so training it is ${superlinear.cost}, and the alignment ` +
      `has ${columnCount} columns. Every round's expected counts are summed over the whole alignment, ` +
      `and a banded window's counts are not the alignment's, so this cannot be split into windows the ` +
      `way annotation can. Train on a region of at most ${limit} columns, or raise "Most columns" ` +
      `(0 removes the limit) if you mean to wait.`,
  ]
}

// What trained.eg holds, in the words of how this run ended.
export function whatTrainedHolds(result: Training): string {
  if (result.postIteration === undefined) {
    return result.rounds.length
      ? 'bits, for the best round. The run stopped at its round limit, so xrate did not score the parameters ' +
          'the last round produced: the trained grammar holds those unscored parameters, not this round’s. ' +
          'Allow more rounds to have them scored.'
      : 'bits.'
  }
  if (result.best !== undefined && result.postIteration < result.best) {
    return (
      `bits. The parameters after the last round scored ${result.postIteration} bits, which is worse, so the ` +
      'trained grammar holds the best round’s parameters instead.'
    )
  }
  return (
    'bits, which is what the trained grammar scores: the parameters the last round produced were scored after it ' +
    'and kept, so they are one maximisation step beyond the last grammar in the training log.'
  )
}

const training: Analysis = {
  id: 'training',
  name: 'Train a grammar',
  description:
    'Fits a grammar’s parameters to the alignment by EM, and reports the log-likelihood and the parameters of every round. ' +
    'The trained grammar is offered for download, so it can be used for annotation here or with the native program.',
  // whatever the grammar declares: this analysis trains any of them
  alphabet: 'any',
  params: [
    {
      key: 'grammar',
      kind: 'grammar',
      label: 'Grammar',
      default: rev,
      help: 'The grammar to fit: one from the library, a file of your own, or the text below.',
    },
    {
      key: 'maxRounds',
      kind: 'integer',
      label: 'Most rounds',
      default: 20,
      min: 1,
      max: 500,
      help: 'xrate -maxrounds: it stops here even if the fit is still improving.',
    },
    {
      key: 'minIncrease',
      kind: 'number',
      label: 'Least improvement',
      default: 0.001,
      min: 0,
      max: 1,
      step: 0.0001,
      help: 'xrate -mininc: the smallest fractional rise in log-likelihood that counts as progress.',
    },
    {
      key: 'maxColumns',
      kind: 'integer',
      label: 'Most columns',
      default: DEFAULT_COLUMN_LIMIT,
      min: 0,
      max: 1000000,
      help:
        'Refuse a grammar whose training is not linear in the alignment’s length above this many columns. ' +
        '0 removes the limit; a grammar that is linear in length is never refused.',
    },
    {
      key: 'forgive',
      kind: 'integer',
      label: 'Rounds to forgive',
      default: 1,
      min: 0,
      max: 20,
      help: 'xrate -forgive: how many consecutive rounds may fail to improve before it stops.',
    },
  ],

  validate(input: AnalysisInput, params: Params) {
    return columnLimitProblems(String(params.grammar), columns(input.alignment), Number(params.maxColumns))
  },

  async run(run: AnalysisRun, input: AnalysisInput, params: Params): Promise<AnalysisResult> {
    const alignment = await run.withTree(input.alignment)
    run.expect(1)
    const output = await run.xrate({
      alignment,
      grammar: String(params.grammar),
      grammarName: 'grammar.eg',
      train: true,
      args: [
        '-tlog',
        TRAINING_LOG,
        '-mr',
        String(params.maxRounds),
        '-mi',
        String(params.minIncrease),
        '-f',
        String(params.forgive),
      ],
      label: 'Train the grammar',
      // the trained grammar depends only on the inputs, so it caches
    })

    const result = trainingWithParameters(output.stderr, output.files[TRAINING_LOG])
    // the trained grammar comes from one more M-step than the last round in
    // the log, so its parameters are what the run actually produced
    const trained = output.files[TRAINED]
    let trainedParameters: Record<string, number> | undefined
    if (trained) {
      try {
        trainedParameters = grammarParameters(trained)
      } catch {
        trainedParameters = undefined
      }
    }
    const changes = parameterChanges(result, trainedParameters)
    const last = result.rounds[result.rounds.length - 1]

    const rounds: ResultTable = {
      id: 'rounds',
      name: 'EM rounds',
      description:
        'The log-likelihood after each round, in bits. A round marked “fell” is one where xrate reports the ' +
        'log-likelihood going down, and “clamped” means expected counts that came out negative were set to zero, ' +
        'which biases that round’s estimates upwards.',
      columns: [
        { key: 'round', label: 'Round' },
        { key: 'logLikelihood', label: 'Log-likelihood (bits)' },
        { key: 'improvement', label: 'Fractional improvement' },
        { key: 'note', label: '' },
      ],
      rows: result.rounds.map((round) => ({
        round: round.round,
        logLikelihood: round.logLikelihood,
        improvement: round.improvement,
        note: [round.dropped ? 'fell' : '', round.clamped ? `clamped ${round.clamped.zeroed}/${round.clamped.entries}` : '']
          .filter(Boolean)
          .join('; '),
      })),
    }

    const parameters: ResultTable = {
      id: 'parameters',
      name: 'Parameters',
      description: changes.length
        ? 'The parameters training moved, most changed first. A grammar whose chain is not parametric trains its rates directly and declares no parameters, so nothing is listed.'
        : 'This grammar declares no named parameters that changed: a non-parametric chain trains its rates directly. The trained grammar below holds them.',
      columns: [
        { key: 'name', label: 'Parameter' },
        { key: 'from', label: 'Start' },
        { key: 'to', label: 'Trained', help: 'From trained.eg, which xrate writes after one more maximisation step than the last round in the log.' },
      ],
      rows: changes.map(({ name, from, to }) => ({ name, from, to })),
    }

    const summary: SummaryItem[] = [
      { label: 'Rounds', value: result.rounds.length, detail: result.stopped ?? 'xrate did not say why it stopped' },
      {
        label: 'Log-likelihood',
        value: result.best ?? last?.logLikelihood ?? 'unknown',
        // What the trained grammar holds depends on how the run ended. After
        // the last round's maximisation step, xrate scores the parameters it
        // produced; if they are worse than the best round's it puts that
        // round's back, and if better it keeps them. Reaching -maxrounds skips
        // that scoring run altogether.
        detail: whatTrainedHolds(result),
      },
      { label: 'Columns', value: columns(alignment), detail: `${alignment.names.length} sequences` },
    ]
    const fell = result.rounds.filter((r) => r.dropped).length
    const clamped = result.rounds.filter((r) => r.clamped).length
    if (fell || clamped) {
      summary.push({
        label: 'Rounds to treat with care',
        value: [fell ? `${fell} where the log-likelihood fell` : '', clamped ? `${clamped} with clamped counts` : '']
          .filter(Boolean)
          .join(', '),
        detail:
          'EM should not lower the log-likelihood. Where it does, or where expected counts had to be clamped, the fit has not converged and the parameters are not a maximum.',
      })
    }
    if (result.finalClamped) {
      summary.push({
        label: 'The trained grammar came from a clamped step',
        value: `${result.finalClamped.zeroed} of ${result.finalClamped.entries} counts`,
        detail:
          'xrate takes one maximisation step after the last round and writes it as the trained grammar. ' +
          'That step clamped expected counts that came out negative, so the trained parameters are biased upwards by that much.',
      })
    }
    if (result.sequences > 1) {
      summary.push({
        label: 'EM runs in the log',
        value: result.sequences,
        detail: 'The rounds above are the last of them; the earlier ones fitted the branch lengths.',
      })
    }

    return {
      tracks: [],
      tables: [rounds, parameters],
      summary,
      commands: run.commands,
      files: {
        [TRAINED]: output.files[TRAINED] ?? '',
        [TRAINING_LOG]: output.files[TRAINING_LOG] ?? '',
      },
    }
  },
}

export default training
