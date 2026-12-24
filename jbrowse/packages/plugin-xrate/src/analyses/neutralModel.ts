// The neutral model that the conservation analyses measure against: HKY85,
// whose parameters fill the &defines of the phylo-HMM.
//
// The model can be fitted to the region being analysed or taken from a fit made
// elsewhere, and both are offered here rather than in each analysis:
// NEUTRAL_MODEL_PARAM and NEUTRAL_GRAMMAR_PARAM are the parameters the analyses
// carry, neutralModelProblems checks them before a run starts, and
// trainNeutralModel and loadNeutralModel are the two ways to the same
// NeutralModel.
//
// The templates hold these parameters in const-pgroup and const-rate blocks, so
// whichever way the model arrives it stays where it is put: what the analyses
// train, when they train at all, is the rate classes.

import neutralHky85 from '@grammars/analyses/neutral-hky85.eg?raw'

import { grammarParameters, setDefine } from '../core/xrateOutput'

import type { Alignment } from '../core/alignment'
import type { AnalysisRun } from '../core/run'
import type { ParamSpec, Params } from '../core/analysis'
import type { SummaryItem } from '../core/results'

// the parameters a neutral model has to give the templates
const NEEDED = ['piA', 'piC', 'piG', 'piT', 'kappa', 'mu'] as const

export const NEUTRAL_MODEL_PARAM: ParamSpec = {
  key: 'neutralModel',
  label: 'Neutral model',
  kind: 'choice',
  default: 'region',
  choices: [
    { value: 'region', label: 'Fit HKY85 to this region' },
    { value: 'elsewhere', label: 'Use a model fitted elsewhere' },
  ],
  help:
    'What "faster" and "slower" are measured against. Fitting to the region is biased by the region\u2019s own conserved columns, which pulls the baseline towards them and flattens the contrast the analysis is looking for, so a model fitted elsewhere \u2014 genome-wide, or on fourfold-degenerate sites \u2014 is often better.',
}

export const NEUTRAL_GRAMMAR_PARAM: ParamSpec = {
  key: 'neutralGrammar',
  label: 'Neutral model grammar',
  kind: 'grammar',
  default: '',
  optional: true,
  help:
    'The fitted model, as a grammar file: every run of these analyses offers the one it fitted, neutral-hky85-trained.eg, so a run over a whole genome or over fourfold-degenerate sites gives the file for every later run over a region of it. Any grammar holding piA, piC, piG, piT, kappa and mu as numbers will do. Only read when the model comes from elsewhere.',
}

export function neutralModelProblems(params: Params): string[] {
  if (params.neutralModel !== 'elsewhere') return []
  const text = String(params.neutralGrammar ?? '')
  if (!text.trim()) {
    return [
      'A model fitted elsewhere needs its grammar: open the neutral-hky85-trained.eg of a run over a wider region, or any grammar holding piA, piC, piG, piT, kappa and mu. Fit to this region instead to run without one.',
    ]
  }
  // read it now, so that a file with the wrong parameters in it is reported
  // before any of the work rather than part-way through
  try {
    loadNeutralModel(text)
    return []
  } catch (error) {
    return [error instanceof Error ? error.message : String(error)]
  }
}

/** The parameters a neutral model gives the phylo-HMM templates. */
export interface NeutralModel {
  piA: number
  piC: number
  piG: number
  piT: number
  kappa: number
  mu: number
  // the grammar the parameters came from, offered among the run's files
  grammar: string
  // what to call it there, and what the summary says about where it is from
  fileName: string
  fittedHere: boolean
  logLikelihood?: number
}

// The six parameters, from a grammar that holds them.
function readParameters(grammarText: string, what: string) {
  let parameters: Record<string, number | undefined>
  try {
    parameters = grammarParameters(grammarText)
  } catch (error) {
    throw new Error(`${what} could not be read: ${error instanceof Error ? error.message : String(error)}`)
  }
  const missing = NEEDED.filter((name) => !Number.isFinite(parameters[name]))
  if (missing.length) {
    throw new Error(
      `${what} has no ${missing.join(', ')}. A neutral model needs ${NEEDED.join(', ')} as numbers, which is how xrate writes a grammar it has fitted;` +
        ' the grammar it is fitted from holds them as macro names, so that file is a template and not itself a model.',
    )
  }
  return {
    piA: parameters.piA!,
    piC: parameters.piC!,
    piG: parameters.piG!,
    piT: parameters.piT!,
    kappa: parameters.kappa!,
    mu: parameters.mu!,
  }
}

/**
 * Fits HKY85 to the whole alignment. One job, linear in the alignment's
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
    label: 'Fit the neutral model',
  })
  const grammar = output.files['trained.eg']
  if (!grammar) throw new Error('xrate wrote no trained neutral model')
  return {
    ...readParameters(grammar, 'The fitted neutral model'),
    grammar,
    fileName: 'neutral-hky85-trained.eg',
    fittedHere: true,
  }
}

/**
 * A neutral model fitted elsewhere, read from the grammar it was written to.
 * Nothing is run: the parameters go into the template's &defines, where the
 * fitted ones would, and the template holds them fixed.
 */
export function loadNeutralModel(grammarText: string): NeutralModel {
  return {
    ...readParameters(grammarText, 'The neutral model grammar'),
    grammar: grammarText,
    fileName: 'neutral-hky85-supplied.eg',
    fittedHere: false,
  }
}

/** The neutral model the parameters ask for. */
export function neutralModel(run: AnalysisRun, alignment: Alignment, params: Params): Promise<NeutralModel> {
  return params.neutralModel === 'elsewhere'
    ? Promise.resolve(loadNeutralModel(String(params.neutralGrammar ?? '')))
    : trainNeutralModel(run, alignment)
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
        `${model.fittedHere ? 'fitted to this alignment' : 'fitted elsewhere and given as a grammar'}; base frequencies ` +
        `${digits(model.piA)} ${digits(model.piC)} ${digits(model.piG)} ${digits(model.piT)} (A C G T).` +
        ' The branch lengths are not trained, so \u03bc absorbs any difference between the tree\u2019s scale and this alignment\u2019s',
    },
  ]
}
