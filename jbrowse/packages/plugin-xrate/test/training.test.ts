// Reading xrate's EM trace. The logs below are xrate's own output, from
// training grammars/hky85.eg and grammars/dinuc.eg on tests/data/tree.stk.
import { describe, expect, it } from 'vitest'

import {
  parameterChanges,
  parseTrainingLog,
  splitTrainingGrammars,
  trainingWithParameters,
} from '../src/core/training'

// hky85: the log-likelihood falls at the last round, which is why training
// stops, and the best is not the last.
const HKY85 = `Reading alignment from file tests/data/tree.stk
EM iteration #1: log-likelihood = -138.405 bits
EM iteration #2: log-likelihood = -137.527 bits
EM iteration #3: log-likelihood = -137.527 bits
EM iteration #4: log-likelihood = -137.531 bits
Warning: log-likelihood dropped from -137.527 to -137.531 bits during EM
Failed EM improvement threshold for the 2th time; stopping
Checking post-iteration log-likelihood
Post-iteration log-likelihood = -137.541 bits
Best log-likelihood: -137.527
`

// dinuc: two M-steps clamp expected counts that came out negative.
const DINUC = `EM iteration #1: log-likelihood = -166.56 bits
EM iteration #2: log-likelihood = -115.214 bits
EM iteration #3: log-likelihood = -112.981 bits
Warning: 37 of 256 expected counts came out negative or nan and were clamped; this M-step's estimates are biased upwards by that much
EM iteration #4: log-likelihood = -112.878 bits
Warning: 95 of 256 expected counts came out negative or nan and were clamped; this M-step's estimates are biased upwards by that much
EM iteration #5: log-likelihood = -112.857 bits
Failed EM improvement threshold for the 2th time; stopping
Checking post-iteration log-likelihood
Post-iteration log-likelihood = -112.85 bits
Best log-likelihood: -112.85
`

describe('reading the EM trace', () => {
  it('reads every round, the post-iteration check and the best', () => {
    const training = parseTrainingLog(HKY85)
    expect(training.rounds.map((r) => r.round)).toEqual([1, 2, 3, 4])
    expect(training.rounds.map((r) => r.logLikelihood)).toEqual([-138.405, -137.527, -137.527, -137.531])
    expect(training.postIteration).toBe(-137.541)
    expect(training.best).toBe(-137.527)
    expect(training.stopped).toBe('Failed EM improvement threshold for the 2th time; stopping')
    expect(training.sequences).toBe(1)
  })

  it('marks the round whose log-likelihood fell, which the warning follows', () => {
    const training = parseTrainingLog(HKY85)
    expect(training.rounds.filter((r) => r.dropped).map((r) => r.round)).toEqual([4])
    // and the best is not the last, so the trained grammar is not round 4's
    expect(training.best).toBeGreaterThan(training.rounds.at(-1)!.logLikelihood)
  })

  it('marks the rounds whose parameters came from a clamped M-step', () => {
    const training = parseTrainingLog(DINUC)
    // the warning precedes the round that scores those parameters
    expect(training.rounds.filter((r) => r.clamped).map((r) => r.round)).toEqual([4, 5])
    expect(training.rounds.find((r) => r.round === 4)!.clamped).toEqual({ zeroed: 37, entries: 256 })
    expect(training.rounds.find((r) => r.round === 5)!.clamped).toEqual({ zeroed: 95, entries: 256 })
  })

  it('reports the fractional improvement when the log carries it', () => {
    const training = parseTrainingLog(
      `EM iteration #1: log-likelihood = -100 bits
EM iteration #2: log-likelihood = -90 bits
(previous best = -100 bits; fractional improvement = 0.1)
`,
    )
    expect(training.rounds[1]!.improvement).toBe(0.1)
    expect(training.rounds[0]!.improvement).toBeUndefined()
  })

  it('returns the last EM sequence when the log holds more than one', () => {
    // branch-length fitting and grammar training both write "EM iteration #N"
    const training = parseTrainingLog(
      `EM iteration #1: log-likelihood = -200 bits
EM iteration #2: log-likelihood = -190 bits
Alignment database log-likelihood: -190 bits
EM iteration #1: log-likelihood = -150 bits
EM iteration #2: log-likelihood = -140 bits
Best log-likelihood: -140
`,
    )
    expect(training.sequences).toBe(2)
    expect(training.rounds.map((r) => r.logLikelihood)).toEqual([-150, -140])
  })

  it('reads a log with no EM at all without failing', () => {
    const training = parseTrainingLog('Reading alignment\nProcessing alignment Alignment1\n')
    expect(training.rounds).toEqual([])
    expect(training.sequences).toBe(0)
    expect(training.best).toBeUndefined()
  })

  it('reports a clamped step that no round follows, which is the trained grammar’s', () => {
    const training = parseTrainingLog(
      `EM iteration #1: log-likelihood = -100 bits
EM iteration #2: log-likelihood = -90 bits
Failed EM improvement threshold for the 2th time; stopping
Warning: 4 of 16 expected counts came out negative or nan and were clamped; this M-step's estimates are biased upwards by that much
Best log-likelihood: -90
`,
    )
    expect(training.finalClamped).toEqual({ zeroed: 4, entries: 16 })
    expect(training.rounds.filter((r) => r.clamped)).toEqual([])
  })

  it('leaves finalClamped unset when every warning has a round after it', () => {
    expect(parseTrainingLog(DINUC).finalClamped).toBeUndefined()
  })

  it('reads the other stopping condition', () => {
    expect(parseTrainingLog('EM hit 3 iterations; stopping\n').stopped).toBe('EM hit 3 iterations; stopping')
  })
})

// The -tlog file's shape: the alphabet once, then one (grammar ...) per
// round, the first being the grammar training started from.
const TLOG = `;; Alphabet DNA
;;
(alphabet
 (name DNA)
 (token (a c g t)))

(grammar
 (name hky85)
 (parametric)
 (pgroup ((piC 0.25) (piG 0.25) (piT 0.25)))
 (rate (alpha 0.4) (beta 0.1))
)  ;; end grammar

(grammar
 (name hky85)
 (parametric)
 (pgroup ((piC 0.234723) (piG 0.247672) (piT 0.253933)))
 (rate (alpha 0.512955) (beta 0.0486324))
)  ;; end grammar
`

describe('reading the grammars of each round', () => {
  it('splits the file into one grammar per round, each carrying the alphabet', () => {
    const grammars = splitTrainingGrammars(TLOG)
    expect(grammars).toHaveLength(2)
    for (const grammar of grammars) {
      expect(grammar).toContain('(alphabet')
      expect(grammar).toContain('(grammar')
    }
    expect(grammars[0]).toContain('0.4')
    expect(grammars[1]).toContain('0.512955')
  })

  it('reads an empty or grammarless file as no rounds', () => {
    expect(splitTrainingGrammars('')).toEqual([])
    expect(splitTrainingGrammars(';; nothing here\n')).toEqual([])
  })

  it('attaches each round its own parameters', () => {
    const training = trainingWithParameters(
      `EM iteration #1: log-likelihood = -138.405 bits
EM iteration #2: log-likelihood = -137.527 bits
`,
      TLOG,
    )
    expect(training.rounds[0]!.parameters).toMatchObject({ alpha: 0.4, beta: 0.1, piC: 0.25 })
    expect(training.rounds[1]!.parameters).toMatchObject({ alpha: 0.512955, piC: 0.234723 })
  })

  it('leaves rounds without parameters when there is no training log', () => {
    const training = trainingWithParameters('EM iteration #1: log-likelihood = -1 bits\n')
    expect(training.rounds[0]!.parameters).toBeUndefined()
  })

  it('leaves a round without parameters rather than failing on a grammar it cannot read', () => {
    const training = trainingWithParameters('EM iteration #1: log-likelihood = -1 bits\n', '(grammar (name x) (rate (a 1))')
    expect(training.rounds).toHaveLength(1)
    expect(training.rounds[0]!.parameters).toBeUndefined()
  })
})

describe('which parameters training moved', () => {
  it('reports first and last values, most changed first, and leaves the unchanged out', () => {
    const training = trainingWithParameters(
      'EM iteration #1: log-likelihood = -2 bits\nEM iteration #2: log-likelihood = -1 bits\n',
      TLOG,
    )
    const changes = parameterChanges(training)
    expect(changes.map((c) => c.name)).toEqual(['beta', 'alpha', 'piC', 'piT', 'piG'])
    expect(changes[0]).toMatchObject({ name: 'beta', from: 0.1, to: 0.0486324 })
    expect(changes.some((c) => c.from === c.to)).toBe(false)
  })

  it('reports nothing for a grammar with no named parameters', () => {
    // a non-parametric chain writes its rates inside (mutate ...), not as
    // named parameters, so there is nothing to tabulate
    const training = trainingWithParameters('EM iteration #1: log-likelihood = -1 bits\n', '(grammar (name rev)\n (mutate (from (a)) (to (c)) (rate .01))\n)')
    expect(parameterChanges(training)).toEqual([])
  })
})
