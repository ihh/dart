// Reading what xrate's EM training did: the log-likelihood of each round,
// from the log, and the grammar at each round, from the -tlog file.
//
// Training stops when the fractional improvement falls below -mininc more
// than -forgive times in a row, or when it reaches -maxrounds. The
// log-likelihood is not guaranteed to rise: xrate reports when it falls, and
// when a rate matrix's expected counts had to be clamped, which biases that
// M-step. Both are carried through here rather than hidden, because a run
// that ended on either is not a converged fit.

import { grammarParameters } from './xrateOutput'

export interface TrainingRound {
  // 1-based, as xrate numbers them
  round: number
  logLikelihood: number
  // fractional improvement over the previous round's, as xrate computes it;
  // absent for the first round
  improvement?: number
  // the grammar's parameters at this round, if the -tlog file holds it
  parameters?: Record<string, number>
  // xrate said the log-likelihood fell at this round
  dropped?: boolean
  // xrate clamped expected counts that came out negative or nan at this
  // round, which biases its estimates upwards
  clamped?: { zeroed: number; entries: number }
}

export interface Training {
  rounds: TrainingRound[]
  // the log-likelihood xrate checked after the last round
  postIteration?: number
  // the best it found, which is what the trained grammar holds
  best?: number
  // counts clamped by a maximisation step that no round follows, which is
  // the step that produced the trained grammar
  finalClamped?: { zeroed: number; entries: number }
  // why it stopped, in its own words
  stopped?: string
  // more than one EM sequence appeared in the log (e.g. branch lengths were
  // fitted first); these rounds are the last of them
  sequences: number
}

const ROUND = /^EM iteration #(\d+): log-likelihood = (-?[\d.]+(?:e[-+]?\d+)?) bits/
const PREVIOUS = /^\(previous best = \S+ bits; fractional improvement = (-?[\d.]+(?:e[-+]?\d+)?)\)/
const DROPPED = /^Warning: log-likelihood dropped from \S+ to \S+ bits during EM/
const CLAMPED = /^Warning: (\d+) of (\d+) expected counts came out negative or nan and were clamped/
const POST = /^Post-iteration log-likelihood = (-?[\d.]+(?:e[-+]?\d+)?) bits/
const BEST = /^Best log-likelihood: (-?[\d.]+(?:e[-+]?\d+)?)/
const STOPPED = /^(Failed EM improvement threshold for the \d+\w* time; stopping|EM hit \d+ iterations; stopping)/

// Reads the EM trace from xrate's log.
//
// Both grammar training and branch-length fitting write "EM iteration #N",
// so a log that holds both carries two sequences. The rounds returned are
// the last sequence, which under -t is the grammar's; `sequences` says how
// many there were.
export function parseTrainingLog(stderr: string): Training {
  const sequences: TrainingRound[][] = []
  let rounds: TrainingRound[] = []
  const training: Training = { rounds: [], sequences: 0 }
  // warnings are written before the round whose log-likelihood follows them
  let pending: Pick<TrainingRound, 'dropped' | 'clamped'> = {}

  for (const raw of stderr.split(/\r?\n/)) {
    const line = raw.trim()
    const round = ROUND.exec(line)
    if (round) {
      const number = Number(round[1])
      if (number === 1 && rounds.length) {
        sequences.push(rounds)
        rounds = []
      }
      rounds.push({ round: number, logLikelihood: Number(round[2]), ...pending })
      pending = {}
      continue
    }
    const clamped = CLAMPED.exec(line)
    if (clamped) {
      pending.clamped = { zeroed: Number(clamped[1]), entries: Number(clamped[2]) }
      continue
    }
    if (DROPPED.test(line)) {
      // written after the round it refers to
      const last = rounds[rounds.length - 1]
      if (last) last.dropped = true
      continue
    }
    const previous = PREVIOUS.exec(line)
    if (previous) {
      const last = rounds[rounds.length - 1]
      if (last) last.improvement = Number(previous[1])
      continue
    }
    const stopped = STOPPED.exec(line)
    if (stopped) {
      training.stopped = stopped[1]
      continue
    }
    const post = POST.exec(line)
    if (post) {
      training.postIteration = Number(post[1])
      continue
    }
    const best = BEST.exec(line)
    if (best) training.best = Number(best[1])
  }
  if (rounds.length) sequences.push(rounds)
  // a warning with no round after it is about the last maximisation step,
  // whose estimates are what the trained grammar holds
  if (pending.clamped) training.finalClamped = pending.clamped
  training.rounds = sequences[sequences.length - 1] ?? []
  training.sequences = sequences.length
  return training
}

// Each round, as the training log itself records it. xrate writes
// (em-update-iteration N) and (em-bits X) into every grammar's meta block, so
// the log-likelihood of each round is in the file and does not depend on how
// much xrate was asked to log. The tag's value is the positive number of bits,
// where the log reports it negated.
//
// (em-lowest-bits) carries the same value as (em-bits), not the best so far,
// so it is not read.
export function roundsFromGrammars(grammars: string[]) {
  return grammars.map((grammar, i) => {
    const iteration = /\(\s*em-update-iteration\s+(\d+)\s*\)/.exec(grammar)
    const bits = /\(\s*em-bits\s+(-?[\d.]+(?:e[-+]?\d+)?)\s*\)/.exec(grammar)
    return {
      // xrate counts these from 0 and the log from 1
      round: iteration ? Number(iteration[1]) + 1 : i + 1,
      logLikelihood: bits ? -Number(bits[1]) : undefined,
    }
  })
}

// The grammars in a -tlog file, in order. xrate writes the alphabet once and
// then one (grammar ...) block per round, the first being the grammar it
// started from.
export function splitTrainingGrammars(trainingLog: string): string[] {
  const parts = trainingLog.split(/^\(grammar\b/m)
  // parts[0] is whatever came before the first grammar (the alphabet)
  const preamble = parts[0] ?? ''
  return parts.slice(1).map((part) => `${preamble}(grammar${part}`)
}

// The EM trace with each round's parameters attached, where the -tlog file
// holds them. A grammar whose parameters cannot be read is left without
// them rather than failing the run.
export function trainingWithParameters(stderr: string, trainingLog?: string): Training {
  const training = parseTrainingLog(stderr)
  if (!trainingLog) return training
  const grammars = splitTrainingGrammars(trainingLog)
  const logged = roundsFromGrammars(grammars)
  // The log-likelihoods come from the training log where it has them, so a run
  // whose log was quiet still gets its rounds; the warnings only exist in the
  // log, so those stay with the rounds parsed from it.
  const rounds = logged.length >= training.rounds.length ? logged : training.rounds
  training.rounds = rounds.map((round, i) => {
    const fromLog = training.rounds.find((r) => r.round === round.round)
    const logLikelihood = round.logLikelihood ?? fromLog?.logLikelihood
    const merged: TrainingRound = {
      ...fromLog,
      round: round.round,
      logLikelihood: logLikelihood ?? Number.NaN,
    }
    const grammar = grammars[i]
    if (grammar === undefined) return merged
    try {
      return { ...merged, parameters: grammarParameters(grammar) }
    } catch {
      return merged
    }
  })
  return training
}

// The parameters that changed over training: the values training started
// from and the ones it ended with, most changed first. Parameters that never
// move (a grammar's constants) are left out.
//
// Pass `final` to compare against a grammar other than the last round's. The
// trained grammar is one: xrate takes a last M-step after the last round's
// E-step and writes that, so it holds parameters one step beyond the last
// grammar in the training log.
export function parameterChanges(training: Training, final?: Record<string, number>) {
  const rounds = training.rounds.filter((r) => r.parameters)
  const first = rounds[0]?.parameters
  const last = final ?? rounds[rounds.length - 1]?.parameters
  if (!first || !last) return []
  const changes = Object.keys(last)
    .filter((name) => first[name] !== undefined && first[name] !== last[name])
    .map((name) => {
      const from = first[name]!
      const to = last[name]!
      // relative where that means anything, absolute where it does not
      const scale = Math.max(Math.abs(from), Math.abs(to))
      return { name, from, to, change: scale > 0 ? Math.abs(to - from) / scale : 0 }
    })
  changes.sort((a, b) => b.change - a.change || a.name.localeCompare(b.name))
  return changes
}
