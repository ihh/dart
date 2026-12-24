// dN/dS: is this coding sequence under selection, and where?
//
// Two codon models, both with omega on the nonsynonymous changes, the usual
// (PAML) convention:
//
//  - grammars/analyses/dnds-m0.eg, the Nielsen-Yang model M0, gives one
//    omega for the whole alignment. It is fitted twice, once with omega
//    fixed at 1 and once free, and twice the difference of the two
//    log-likelihoods is a likelihood-ratio statistic with one degree of
//    freedom. The null is fitted first because the free fit starts from the
//    null's synonymous rate and kappa with omega = 1, so its likelihood
//    cannot come out below the null's, which a likelihood-ratio test needs.
//
//  - grammars/analyses/dnds-classes.eg, a codon phylo-HMM whose states are
//    omega classes, says which codons are in which class, so that purifying
//    and positive selection can be seen along the gene. Its synonymous rate
//    and kappa are M0's, so the classes are read against a model that was
//    fitted to this alignment.
//
// Both read the alignment three columns at a time, so the windows must fall
// in frame: core/mixing.ts reads "three columns per emission" out of the
// grammar and makes the window stride 3, and analyses/codons.ts trims the
// alignment to a whole number of codons and replaces stop codons with gaps.

import dndsClasses from '@grammars/analyses/dnds-classes.eg?raw'
import dndsM0 from '@grammars/analyses/dnds-m0.eg?raw'

import { type InFrame, frameProblems, frameSummary, inFrame } from './codons'
import { type SplicedCds, spliceCds, spliceProblems, spliceSummary } from '../core/splice'
import { type WindowedAnnotation, meanSegment, windowedAnnotation } from './windowedAnnotation'
import { columns } from '../core/alignment'
import { segmentsTrack, valuesTrack } from '../core/results'
import { grammarParameters, logLikelihood, setDefine } from '../core/xrateOutput'

import type { Analysis, AnalysisInput, Params } from '../core/analysis'
import type { CodingTranscript } from '../core/annotations'
import type { AnalysisResult, ResultTrack, SegmentLabel, SummaryItem } from '../core/results'
import type { AnalysisRun } from '../core/run'
import type { Alignment, Reference } from '../core/alignment'

// The class omegas of grammars/analyses/dnds-classes.eg, lowest first, and
// which of them are above 1 (FIRST_POSITIVE). The grammar holds these in a
// const-rate block; they are repeated here only to name and color the
// segments, and the names are checked against the grammar by the test.
const CLASS_OMEGAS = [0.05, 0.2, 0.5, 1, 2, 5]
const FIRST_POSITIVE = 5
const CLASS_COLORS = ['#2166ac', '#67a9cf', '#d1e5f0', '#bdbdbd', '#ef8a62', '#b2182b']

const classLabels = (): Record<string, SegmentLabel> =>
  Object.fromEntries(
    CLASS_OMEGAS.map((omega, index) => [
      String.fromCharCode('0'.charCodeAt(0) + index + 1),
      {
        name: `${omega < 1 ? 'Purifying' : omega > 1 ? 'Positive' : 'Neutral'} (\u03c9 = ${omega})`,
        color: CLASS_COLORS[index]!,
      },
    ]),
  )

/**
 * The transcript to analyse: the one with the most coding sequence that the
 * chosen track reports here. A gene's transcripts share most of their coding
 * sequence, so the longest is the one that covers the region best; the summary
 * names it, and the others are listed beside it.
 */
function chosenTranscript(input: AnalysisInput, params: Params): CodingTranscript | undefined {
  if (!String(params.cdsTrack ?? '')) return undefined
  return input.codingTranscripts?.[0]
}

interface Coding {
  alignment: Alignment
  reference: Reference
  frame: number
  spliced?: SplicedCds
  transcript?: CodingTranscript
}

/**
 * The alignment the codon models read, and where its first codon starts.
 *
 * Without a coding-sequence track that is the alignment as it lies, in the
 * frame the user chose. With one, it is the transcript's coding sequence
 * spliced out of its introns and turned onto its own strand, and the frame
 * comes from the CDS's phase rather than from the user.
 */
function codingInput(input: AnalysisInput, params: Params): Coding {
  const transcript = chosenTranscript(input, params)
  if (!transcript) return { alignment: input.alignment, reference: input.reference, frame: Number(params.frame) }
  const spliced = spliceCds(input.alignment, input.reference, transcript.parts)
  return { alignment: spliced.alignment, reference: spliced.reference, frame: spliced.frame, spliced, transcript }
}

interface M0 {
  // of the fit with omega fixed at 1, and of the free fit, in bits
  nullBits: number
  bits: number
  omega: number
  kappa: number
  synonymousRate: number
  grammar: string
  nullGrammar: string
}

// The upper tail of the chi-squared distribution with one degree of freedom
// at x, which is erfc(sqrt(x/2)): the p-value of the likelihood-ratio test.
// Abramowitz and Stegun 7.1.26, good to 1.5e-7 in erf.
function chiSquared1(x: number) {
  if (!(x > 0)) return 1
  const z = Math.sqrt(x / 2)
  const t = 1 / (1 + 0.3275911 * z)
  const erf =
    1 -
    ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-z * z)
  return Math.max(0, Math.min(1, 1 - erf))
}

/** Fits M0 twice, with omega fixed at 1 and free, for the likelihood-ratio test. */
async function fitM0(run: AnalysisRun, alignment: Alignment, frequencies: string): Promise<M0> {
  const template = setDefine(dndsM0, 'CODON_FREQUENCIES', frequencies)
  // xrate's default stopping rule can stop several bits short of the
  // maximum, which is exactly what the likelihood-ratio test cannot afford
  const args = ['-mi', '1e-5', '-s']
  run.expect(2)
  const nullRun = await run.xrate({
    alignment,
    grammar: setDefine(template, 'NULL_MODEL', 1),
    grammarName: 'dnds-m0-null.eg',
    args,
    train: true,
    label: 'Fit the null model (\u03c9 = 1)',
  })
  const nullGrammar = nullRun.files['trained.eg']
  if (!nullGrammar) throw new Error('xrate wrote no trained null model')
  const nullBits = logLikelihood(nullRun)
  if (nullBits === undefined) throw new Error('xrate did not score the null model')
  const nullParameters = grammarParameters(nullGrammar)

  // start the free fit where the null finished, with omega = 1, so that its
  // likelihood cannot come out below the null's
  let free = setDefine(setDefine(template, 'NULL_MODEL', 0), 'OMEGA', 1)
  free = setDefine(setDefine(free, 'RS', nullParameters.Rs ?? 20), 'KAPPA', nullParameters.kappa ?? 2)
  const freeRun = await run.xrate({
    alignment,
    grammar: free,
    grammarName: 'dnds-m0.eg',
    args,
    train: true,
    label: 'Fit dN/dS (\u03c9 free)',
  })
  const grammar = freeRun.files['trained.eg']
  if (!grammar) throw new Error('xrate wrote no trained model')
  const bits = logLikelihood(freeRun)
  if (bits === undefined) throw new Error('xrate did not score the fitted model')
  const parameters = grammarParameters(grammar)
  const synonymousRate = parameters.Rs ?? Number.NaN
  run.inputs['dnds-m0-null-trained.eg'] = nullGrammar
  run.inputs['dnds-m0-trained.eg'] = grammar
  return {
    nullBits,
    bits,
    omega: (parameters.Rn ?? Number.NaN) / synonymousRate,
    kappa: parameters.kappa ?? Number.NaN,
    synonymousRate,
    grammar,
    nullGrammar,
  }
}

function m0Summary(m0: M0, codons: number): SummaryItem[] {
  // xrate reports log-likelihoods in bits; the statistic is in nats
  const statistic = 2 * Math.LN2 * (m0.bits - m0.nullBits)
  const p = chiSquared1(statistic)
  const digits = (x: number) => (Number.isFinite(x) ? String(Number(x.toPrecision(3))) : '?')
  return [
    {
      label: '\u03c9 (dN/dS)',
      value: digits(m0.omega),
      detail: `over all ${codons} codons, from the M0 fit: the nonsynonymous rate ${digits(
        m0.omega * m0.synonymousRate,
      )} over the synonymous rate ${digits(m0.synonymousRate)}. ${
        m0.omega < 1 ? 'Below 1: purifying selection on average' : m0.omega > 1 ? 'Above 1: positive selection on average' : 'At 1'
      }`,
    },
    {
      label: 'Likelihood-ratio test',
      value: statistic < 0 ? `${digits(statistic)} (not fitted)` : `${digits(statistic)}, p = ${p < 1e-4 ? p.toExponential(1) : digits(p)}`,
      detail:
        statistic < 0
          ? 'the free fit came out below the null fit, which should not happen: do not read a p-value from this'
          : `twice the difference of the log-likelihoods in nats (free ${m0.bits.toFixed(2)} bits, \u03c9 = 1 ${m0.nullBits.toFixed(
              2,
            )} bits), against \u03c7\u00b2 with one degree of freedom. ${
              statistic > 3.84 ? '\u03c9 is significantly different from 1 at p = 0.05' : '\u03c9 is not significantly different from 1'
            }`,
    },
    { label: '\u03ba', value: digits(m0.kappa), detail: 'transition/transversion rate ratio, fitted with \u03c9' },
  ]
}

const analysis: Analysis = {
  id: 'dnds',
  name: 'dN/dS (selection on a coding sequence)',
  description:
    'Fits the Nielsen-Yang codon model M0 to a coding alignment, giving \u03c9 = dN/dS for the whole sequence with a likelihood-ratio test against \u03c9 = 1, and can go on to a codon phylo-HMM of \u03c9 classes that says which codons are under purifying and which under positive selection. \u03c9 multiplies the nonsynonymous changes, the usual convention.',
  alphabet: 'dna',
  params: [
    {
      key: 'scope',
      label: 'What to fit',
      kind: 'choice',
      default: 'along',
      choices: [
        { value: 'gene', label: 'One \u03c9 for the whole sequence (M0)' },
        { value: 'along', label: '\u03c9 along the sequence (M0, then \u03c9 classes)' },
      ],
      help: 'M0 is fitted either way, because the \u03c9-class model takes its synonymous rate and \u03ba from M0.',
    },
    {
      key: 'cdsTrack',
      label: 'Coding sequence track',
      kind: 'track',
      default: '',
      reads: 'codingTranscripts',
      help:
        'Take the gene from a track, rather than reading the region as it lies: the coding sequence is spliced out of its introns, ' +
        'turned onto its own strand, and the frame comes from the CDS, so the column below is then ignored. ' +
        'Of the transcripts the track reports here, the one with the most coding sequence is used.',
    },
    {
      key: 'frame',
      label: 'First codon starts at column',
      kind: 'choice',
      default: '0',
      choices: [
        { value: '0', label: '1 (the alignment is in frame)' },
        { value: '1', label: '2' },
        { value: '2', label: '3' },
      ],
      help: 'Columns before this, and any columns left over at the end, are trimmed so that the alignment is a whole number of codons.',
    },
    {
      key: 'codonFrequencies',
      label: 'Codon frequencies',
      kind: 'choice',
      default: 'F3x4',
      choices: [
        { value: 'F3x4', label: 'F3x4 (from the base frequencies at each codon position)' },
        { value: 'F61', label: 'F61 (one frequency per sense codon)' },
      ],
      help: 'F3x4 has 9 free parameters and F61 has 60; F61 needs a long alignment to be worth it. Both are counted from this alignment.',
    },
    {
      key: 'train',
      label: 'Fit the class frequencies',
      kind: 'boolean',
      default: true,
      help: 'Fit how often each \u03c9 class occurs, and how long a run of one class lasts, by EM. The class \u03c9 values themselves stay fixed, so that the classes mean the same thing in every run.',
    },
    {
      key: 'emRounds',
      label: 'EM rounds for the classes',
      kind: 'integer',
      default: 10,
      min: 1,
      max: 200,
      help:
        'xrate\u2019s -mr. Each round costs about four times as much as annotating. Ten rounds is the recipe this grammar documents, and the one its validation uses. Running to convergence on a short sequence can shrink the rarer classes until no codon is called in them \u2014 the ranking in the wiggles stays right, but the class track empties \u2014 so raise this only on a long alignment.',
    },
    { key: 'window', label: 'Window (codons \u00d7 3)', kind: 'integer', default: 3000, min: 501, max: 100000 },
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
    const problems: string[] = []
    if (String(params.cdsTrack ?? '')) {
      const transcript = chosenTranscript(input, params)
      problems.push(...spliceProblems(input.alignment, input.reference, transcript?.parts ?? []))
      if (problems.length) return problems
    }
    const coding = codingInput(input, params)
    problems.push(...frameProblems(coding.alignment, coding.reference, coding.frame))
    if (input.alignment.rows.length < 2) problems.push('dN/dS needs at least two sequences')
    return problems
  },
  async run(run, input, params) {
    const coding = codingInput(input, params)
    // the tree is estimated from the sequence the models read, which for a
    // spliced gene is its coding sequence and not the region it lies in
    const withTree = await run.withTree(coding.alignment)
    const frame: InFrame = inFrame(withTree, coding.reference, coding.frame)
    const { alignment, reference } = frame
    const codons = columns(alignment) / 3
    const framing = frameSummary(frame)
    const framingSummary: SummaryItem[] = [
      {
        label: 'Codons',
        value: codons,
        detail: framing || 'the alignment was already a whole number of codons, with no stop codons',
      },
    ]
    if (coding.spliced && coding.transcript) {
      const others = (input.codingTranscripts ?? []).slice(1)
      framingSummary.unshift({
        label: 'Transcript',
        value: coding.transcript.name,
        detail:
          `${spliceSummary(coding.spliced)}; the first codon starts at column ${coding.frame + 1} of the spliced sequence` +
          (others.length ? `. Also here: ${others.map((t) => t.name).join(', ')}` : ''),
      })
    }

    const m0 = await fitM0(run, alignment, String(params.codonFrequencies))
    const geneSummary = [...framingSummary, ...m0Summary(m0, codons)]
    const files = () => ({ ...run.inputs })

    if (params.scope === 'gene') {
      return {
        tracks: [
          // one segment over the whole sequence, so that omega is visible in
          // the browser next to the sequence it was fitted to
          segmentsTrack(
            alignment,
            reference,
            String(m0.omega > 1 ? 'p' : 'c').repeat(columns(alignment)),
            {
              c: { name: `\u03c9 = ${Number(m0.omega.toPrecision(3))} (purifying)`, color: '#2166ac' },
              p: { name: `\u03c9 = ${Number(m0.omega.toPrecision(3))} (positive)`, color: '#b2182b' },
            },
            {
              id: 'omega',
              name: 'dN/dS (M0)',
              description: `One \u03c9 fitted to the whole alignment by the Nielsen-Yang model M0: ${Number(
                m0.omega.toPrecision(3),
              )}, against a likelihood-ratio statistic of ${Number((2 * Math.LN2 * (m0.bits - m0.nullBits)).toPrecision(3))} for \u03c9 = 1`,
            },
          ),
        ],
        summary: geneSummary,
        commands: run.commands,
        files: files(),
      }
    }

    // omega along the sequence, against M0's synonymous rate and kappa
    let classes = setDefine(dndsClasses, 'CODON_FREQUENCIES', String(params.codonFrequencies))
    classes = setDefine(setDefine(classes, 'RS', m0.synonymousRate), 'KAPPA', m0.kappa)

    const toResult = (annotation: WindowedAnnotation): AnalysisResult => {
      const tracks: ResultTrack[] = [
        segmentsTrack(alignment, reference, annotation.rows.OMEGA ?? '', classLabels(), {
          id: 'omega',
          name: '\u03c9 class',
          description:
            'Runs of codons in the same most likely (CYK) \u03c9 class, named and colored by the class\u2019s \u03c9: blue for purifying selection, red for positive',
        }),
        valuesTrack(alignment, reference, annotation.wiggles.MeanOmega ?? [], {
          id: 'mean-omega',
          name: 'Posterior mean \u03c9',
          min: 0,
          max: CLASS_OMEGAS[CLASS_OMEGAS.length - 1]!,
          description: 'The class \u03c9 values weighted by their posterior probability at this codon',
        }),
        valuesTrack(alignment, reference, annotation.wiggles.Positive ?? [], {
          id: 'positive',
          name: 'P(\u03c9 > 1)',
          min: 0,
          max: 1,
          description: `Posterior probability of a class with \u03c9 above 1 (${CLASS_OMEGAS.slice(FIRST_POSITIVE - 1).join(' and ')})`,
        }),
      ]
      return {
        tracks,
        summary: [...annotation.summary, ...geneSummary, ...classSummary(annotation, codons, Number(params.emRounds))],
        commands: run.commands,
        files: files(),
      }
    }

    const annotation = await windowedAnnotation(run, alignment, {
      grammar: classes,
      grammarName: 'dnds-classes.eg',
      train: params.train as boolean,
      // bound the EM rounds: see the emRounds parameter
      trainArgs: ['-mr', String(params.emRounds)],
      window: params.window as number,
      tolerance: Number(params.tolerance),
      trainLabel: params.train ? 'Fit the \u03c9 classes' : 'Expand the \u03c9-class grammar',
      label: 'Annotate the \u03c9 classes',
      reference,
      onPartial: (partial) => run.partial(toResult(partial)),
    })
    return toResult(annotation)
  },
}

function classSummary(annotation: WindowedAnnotation, codons: number, rounds: number): SummaryItem[] {
  const { parameters } = annotation
  const digits = (x: number | undefined) => (x === undefined || !Number.isFinite(x) ? '?' : String(Number(x.toPrecision(3))))
  const row = annotation.rows.OMEGA ?? ''
  // the row has one character per column, so one class per codon appears
  // three times
  const counts = CLASS_OMEGAS.map(
    (_, index) => [...row].filter((character) => character === String.fromCharCode('1'.charCodeAt(0) + index)).length / 3,
  )
  const positive = counts.slice(FIRST_POSITIVE - 1).reduce((total, count) => total + count, 0)
  const items: SummaryItem[] = [
    {
      label: 'Codons by \u03c9 class',
      value: CLASS_OMEGAS.map((omega, index) => `\u03c9=${omega}: ${Math.round(counts[index]!)}`).join(', '),
      detail: `most likely class of each codon. ${
        positive ? `${Math.round(positive)} codons (${((100 * positive) / codons).toFixed(1)}%) are in a class with \u03c9 above 1` : 'No codon is in a class with \u03c9 above 1'
      }`,
    },
  ]
  if (parameters.stay !== undefined) {
    items.push({
      label: 'Staying in a class',
      value: digits(parameters.stay),
      detail: `class frequencies: ${CLASS_OMEGAS.map((omega, index) => `\u03c9=${omega} ${digits(parameters[`q${index + 1}`])}`).join(
        ', ',
      )}. Mean length of a run of the commonest class: ${digits(
        meanSegment(
          parameters,
          `q${1 + counts.indexOf(Math.max(...counts))}`,
        ),
      )} codons`,
    })
  }
  if (annotation.trainedBits !== undefined) {
    items.push({
      label: 'Log-likelihood (\u03c9 classes)',
      value: `${annotation.trainedBits.toFixed(2)} bits`,
      detail: `of the \u03c9-class model after at most ${rounds} rounds of EM, which may not be the maximum; not comparable with the M0 likelihoods above, which are a different model`,
    })
  }
  return items
}

export default analysis
