// The neutral model that the conservation analyses measure against: HKY85,
// trained first, whose parameters fill the &defines of the phylo-HMM.
//
// doc/Windowing.md's sibling question, from jbrowse/DESIGN.md: a neutral
// model can come from the region being analysed, or from somewhere else (a
// genome-wide fit, or fourfold-degenerate sites). Both are wanted, and only
// the first is possible today, because loading a subset of a grammar's
// parameters by name needs xrate's --params, which is not implemented. The
// seam is here rather than hidden in each analysis: NEUTRAL_MODEL_PARAM is
// the choice the analyses offer, neutralModelProblems refuses the option
// that cannot work yet with a message that says why, and loadNeutralModel is
// the one function that has to be written when --params lands.

import neutralHky85 from '@grammars/analyses/neutral-hky85.eg?raw'

import { grammarParameters, setDefine } from '../core/xrateOutput'

import type { Alignment } from '../core/alignment'
import type { AnalysisRun } from '../core/run'
import type { ParamSpec, Params } from '../core/analysis'
import type { SummaryItem } from '../core/results'

export const NEUTRAL_MODEL_PARAM: ParamSpec = {
  key: 'neutralModel',
  label: 'Neutral model',
  kind: 'choice',
  default: 'region',
  choices: [
    { value: 'region', label: 'Train HKY85 on this region' },
    { value: 'elsewhere', label: 'Load a model trained elsewhere (not yet available)' },
  ],
  help:
    'What "faster" and "slower" are measured against. Training on the region is biased by the region\u2019s own conserved columns, so a model fitted elsewhere \u2014 genome-wide, or on fourfold-degenerate sites \u2014 is often better. That needs xrate to copy a subset of a grammar\u2019s parameters by name (--params), which is not implemented yet.',
}

export function neutralModelProblems(params: Params): string[] {
  return params.neutralModel === 'elsewhere'
    ? [
        'Loading a neutral model trained elsewhere needs xrate\u2019s --params option, which is not implemented yet (see "Two extensions to xrate" in jbrowse/DESIGN.md). Train on this region instead, or use the lineage-specific analysis, which trains its rates rather than taking them from a neutral model.',
      ]
    : []
}

/** The parameters a trained neutral model gives the phylo-HMM templates. */
export interface NeutralModel {
  piA: number
  piC: number
  piG: number
  piT: number
  kappa: number
  mu: number
  // the trained grammar, offered for download and as the parameter source
  // for another run once --params exists
  grammar: string
  logLikelihood?: number
}

/**
 * Trains HKY85 on the whole alignment. One job, linear in the alignment's
 * length, so this is not windowed: a 30 kb viral alignment is seconds.
 */
export async function trainNeutralModel(run: AnalysisRun, alignment: Alignment): Promise<NeutralModel> {
  run.expect(1)
  const output = await run.xrate({
    alignment,
    grammar: neutralHky85,
    grammarName: 'neutral-hky85.eg',
    args: ['-noa'],
    train: true,
    label: 'Train the neutral model',
  })
  const grammar = output.files['trained.eg']
  if (!grammar) throw new Error('xrate wrote no trained neutral model')
  const parameters = grammarParameters(grammar)
  for (const name of ['piA', 'piC', 'piG', 'piT', 'kappa', 'mu']) {
    if (!Number.isFinite(parameters[name])) throw new Error(`The trained neutral model has no ${name}`)
  }
  return {
    piA: parameters.piA!,
    piC: parameters.piC!,
    piG: parameters.piG!,
    piT: parameters.piT!,
    kappa: parameters.kappa!,
    mu: parameters.mu!,
    grammar,
  }
}

/**
 * A neutral model fitted elsewhere, read into the grammar by name. The seam
 * for xrate's --params: when it exists, this takes the grammar file the user
 * opened and the analysis stops needing trainNeutralModel. Until then it
 * throws, and neutralModelProblems stops the run before it gets here.
 */
export function loadNeutralModel(_grammarText: string): NeutralModel {
  throw new Error('Loading a neutral model from a grammar file needs xrate\u2019s --params option, which is not implemented yet')
}

/** The template with the neutral model's parameters in its &define lines. */
export function withNeutralModel(template: string, model: NeutralModel) {
  let grammar = template
  for (const [name, value] of [
    ['PI_A', model.piA],
    ['PI_C', model.piC],
    ['PI_G', model.piG],
    ['PI_T', model.piT],
    ['KAPPA', model.kappa],
    ['MU', model.mu],
  ] as const) {
    grammar = setDefine(grammar, name, Number(value.toPrecision(8)))
  }
  return grammar
}

export function neutralModelSummary(model: NeutralModel): SummaryItem[] {
  const digits = (x: number) => Number(x.toPrecision(3))
  return [
    {
      label: 'Neutral model',
      value: `HKY85, \u03ba = ${digits(model.kappa)}, \u03bc = ${digits(model.mu)}`,
      detail:
        `trained on this alignment; base frequencies ${digits(model.piA)} ${digits(model.piC)} ${digits(model.piG)} ${digits(model.piT)} (A C G T).` +
        ' The branch lengths are not trained, so \u03bc absorbs any difference between the tree\u2019s scale and this alignment\u2019s',
    },
  ]
}
