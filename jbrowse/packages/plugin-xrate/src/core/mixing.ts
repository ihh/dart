// How much overlap a grammar's windows need, worked out from the grammar
// itself rather than guessed.
//
// A window loses the information in the columns outside it. For a phylo-HMM
// the error that makes in a column's posterior decays as |lambda2|^d in the
// distance d from the window's edge, lambda2 being the second-largest
// eigenvalue modulus of the column-to-column transition matrix, so a
// tolerance eps needs ln(1/eps)/ln(1/|lambda2|) columns of context, and the
// plugin's overlap must be twice that, because a core column is guaranteed
// only half the overlap on its weaker side. doc/Windowing.md proves this,
// measures it (the real decay is 1.4 to 5 times faster, so lambda2 is a safe
// upper bound and not a tight one), and gives the proved worst case as well
// (Birkhoff's contraction coefficient, which is 10 times more conservative
// still and is computed by tests/tools/window-overlap.pl, not here).
//
// A grammar with base pairs is different in kind, and no eigenvalue helps:
// its overlap comes from the band (xrate's -l) by the empirical rule in
// doc/Windowing.md. The two cases are told apart by inspecting the grammar,
// which also finds the grammars that cannot be windowed at all.
//
// The grammar read here must be macro-expanded. The analyses that train
// before they annotate get that for free: xrate writes the grammar named by
// -t fully expanded and with its fitted parameters, which is the grammar
// whose mixing rate actually applies. Any other grammar can be expanded with
// 'xrate -g G -x expanded.eg -noa', which takes milliseconds.

import { type SExpr, parseSExprs } from './xrateOutput'

import type { SummaryItem } from './results'

// The five classes of doc/Windowing.md, by what the grammar's productions
// look like.
export type GrammarClass =
  // A: one emitting state, so the column groups are independent given the
  // tree and any overlap (even none) is exact
  | 'independent'
  // B: several states, each emitting a fixed group of columns; safe with
  // 2 ln(1/eps)/ln(1/lambda2) of overlap
  | 'regular'
  // C: consecutive emissions share a column, so the model does not reduce
  // to a transition matrix over hidden states (dinuc.eg and its kin)
  | 'context-dependent'
  // D: pair emissions or bifurcations: a phylo-SCFG, windowable only with a
  // band, and then with overlap a multiple of it
  | 'banded'
  // E: an unbanded phylo-SCFG, or a grammar whose states are tied to the
  // column index (site_specific.eg): not windowable at all
  | 'unwindowable'

export interface GrammarWindowing {
  grammarClass: GrammarClass
  // the nonterminals that emit, in the order they are named
  emittingStates: string[]
  // columns per emission: 1 for a nucleotide model, 3 for a codon model.
  // Windows of a codon grammar must start on a multiple of this, or every
  // codon in the window is read in the wrong frame.
  columnsPerEmission: number
  pairEmissions: boolean
  bifurcations: boolean
  // the second eigenvalue of the transition matrix over emitting states,
  // per emission and per column; absent unless the class is 'regular'
  lambda2?: number
  lambda2PerColumn?: number
  // the grammar's 'stay' parameter, if it has one. All three analysis
  // grammars use the idiom T = stay I + jump 1 q', whose second eigenvalue
  // is exactly stay, so this is a check on lambda2 above (and a fallback
  // when the productions cannot be reduced to a matrix).
  stay?: number
  // why no transition matrix could be built, if none could
  problem?: string
}

// ---------------------------------------------------------------------------
// Reading the grammar

const isList = Array.isArray

function tagOf(form: SExpr) {
  return isList(form) && typeof form[0] === 'string' ? form[0] : undefined
}

// Every list tagged with 'tag', at any depth.
function findAll(forms: SExpr[], tag: string, found: SExpr[][] = []): SExpr[][] {
  for (const form of forms) {
    if (!isList(form)) continue
    if (tagOf(form) === tag) found.push(form)
    findAll(form, tag, found)
  }
  return found
}

// A (name value) pair, and nothing longer: a trained grammar's pseudocounts
// are written (kappa 0 0.0001), which is not a value.
function pair(form: SExpr): [string, number] | undefined {
  if (!isList(form) || form.length !== 2) return undefined
  const [name, value] = form
  if (typeof name !== 'string' || typeof value !== 'string') return undefined
  const number = Number(value)
  return Number.isFinite(number) ? [name, number] : undefined
}

const PARAMETER_BLOCKS = ['pgroup', 'const-pgroup', 'rate', 'const-rate', 'params', 'const']

// The numeric parameters a grammar declares, by name. A block holds either
// bare (name value) pairs, as rate does, or groups of them, as pgroup does.
export function declaredParameters(forms: SExpr[]): Record<string, number> {
  const parameters: Record<string, number> = {}
  for (const block of PARAMETER_BLOCKS.flatMap((tag) => findAll(forms, tag))) {
    for (const child of block.slice(1)) {
      const direct = pair(child)
      if (direct) parameters[direct[0]] = direct[1]
      else if (isList(child)) for (const grandchild of child) {
        const entry = pair(grandchild)
        if (entry) parameters[entry[0]] = entry[1]
      }
    }
  }
  return parameters
}

// Evaluates a (prob ...) or (rate ...) expression as xrate does (see
// PFunc_builder::init_pfunc in src/seq/psexpr.cc): terms are multiplied
// unless separated by '+', '*' is decoration, '/' divides by the term that
// follows, (const X) is the value of X, and (F ^ C) is F to the power C.
// 'offset' skips the leading tag.
export function evaluate(form: SExpr, parameters: Record<string, number>, offset = 0): number {
  if (!isList(form)) {
    if (Object.prototype.hasOwnProperty.call(parameters, form)) return parameters[form]!
    const value = Number(form)
    if (!Number.isFinite(value)) throw new Error(`No value for the parameter "${form}"`)
    return value
  }
  if (form.length === 3 && form[1] === '^' && !isList(form[2])) {
    return evaluate(form[0]!, parameters) ** Number(form[2])
  }
  let sum: number | undefined
  let product: number | undefined
  let divide = false
  const multiply = (value: number) => {
    product = product === undefined ? value : divide ? product / value : product * value
    divide = false
  }
  const addTerm = () => {
    if (sum === undefined) sum = product
    else if (product !== undefined) sum += product
    product = undefined
  }
  for (let i = offset; i < form.length; i++) {
    const term = form[i]!
    if (term === '+') {
      addTerm()
      divide = false
    } else if (term === '*') {
      // multiplication is the default; the sign is decoration
    } else if (term === '/') {
      divide = true
    } else if (term === 'const') {
      // (const X) marks X as untrainable; its value is unchanged
      if (++i < form.length) multiply(evaluate(form[i]!, parameters))
    } else {
      multiply(evaluate(term, parameters))
    }
  }
  addTerm()
  return sum ?? 0
}

interface Production {
  // the nonterminal the rule rewrites, and any terminals in its 'from' list
  from: string
  fromTerminals: number
  to: string[]
  prob?: SExpr
}

// The pseudo-terminals of every chain, which are the symbols that stand for
// alignment columns. A terminal may appear reverse-complemented, as ~NAME.
function chainTerminals(forms: SExpr[]) {
  const terminals = new Set<string>()
  for (const tag of ['chain', 'hybrid-chain']) {
    for (const chain of findAll(forms, tag)) {
      for (const child of chain) {
        if (tagOf(child) !== 'terminal' && tagOf(child) !== 'term') continue
        for (const names of (child as SExpr[]).slice(1)) {
          for (const name of isList(names) ? names : [names]) {
            if (typeof name !== 'string') continue
            terminals.add(name)
            terminals.add(`~${name}`)
          }
        }
      }
    }
  }
  return terminals
}

function productions(forms: SExpr[], terminals: Set<string>): Production[] {
  const rules: Production[] = []
  for (const transform of findAll(forms, 'transform')) {
    const from = transform.find((child) => tagOf(child) === 'from') as SExpr[] | undefined
    const to = transform.find((child) => tagOf(child) === 'to') as SExpr[] | undefined
    if (!from) continue
    const fromSymbols = (isList(from[1]) ? from[1] : [from[1]]).filter((s): s is string => typeof s === 'string')
    // the symbols of (to (A B C)); xrate also writes (to (A) (B)) for a
    // bifurcation, so flatten one level
    const toSymbols = (to ? to.slice(1) : []).flatMap((child) => (isList(child) ? child : [child])).filter((s): s is string => typeof s === 'string')
    const nonterminal = fromSymbols.find((s) => !terminals.has(s))
    if (nonterminal === undefined) continue
    rules.push({
      from: nonterminal,
      fromTerminals: fromSymbols.length - 1,
      to: toSymbols,
      prob: transform.find((child) => tagOf(child) === 'prob'),
    })
  }
  return rules
}

/**
 * Classifies a macro-expanded grammar and, for a regular one, computes the
 * mixing rate of its column-to-column transition matrix.
 */
export function grammarWindowing(grammarText: string): GrammarWindowing {
  const forms = parseSExprs(grammarText)
  const parameters = declaredParameters(forms)
  const stay = parameters.stay
  const terminals = chainTerminals(forms)
  const rules = productions(forms, terminals)

  // the shape of the emissions: how many columns a rule emits, whether any
  // rule emits a column on each side of the nonterminal it continues from (a
  // pair emission), and whether any has two nonterminals on its right (a
  // bifurcation)
  const emits = new Map<string, number>()
  let columnsPerEmission = 0
  let pairEmissions = false
  let bifurcations = false
  let contextDependent = false
  for (const rule of rules) {
    if (rule.fromTerminals > 0) contextDependent = true
    const emitted = rule.to.filter((s) => terminals.has(s))
    const continued = rule.to.filter((s) => !terminals.has(s))
    if (continued.length > 1) bifurcations = true
    if (!emitted.length) continue
    emits.set(rule.from, emitted.length)
    columnsPerEmission = Math.max(columnsPerEmission, emitted.length)
    if (emitted.length >= 2 && terminals.has(rule.to[0]!) && terminals.has(rule.to[rule.to.length - 1]!)) pairEmissions = true
  }
  const emittingStates = [...emits.keys()].sort()
  const shape = { emittingStates, columnsPerEmission: Math.max(columnsPerEmission, 1), pairEmissions, bifurcations, stay }

  if (pairEmissions || bifurcations) return { ...shape, grammarClass: 'banded' }
  if (contextDependent) return { ...shape, grammarClass: 'context-dependent' }
  if (emittingStates.length <= 1) return { ...shape, grammarClass: 'independent' }

  // a regular grammar: the transition matrix over emitting states, with the
  // non-emitting ones between them eliminated
  const matrix = transitionMatrix(rules, terminals, emittingStates, parameters)
  if (typeof matrix === 'string') return { ...shape, grammarClass: 'unwindowable', problem: matrix }
  const lambda2 = secondEigenvalue(matrix)
  return {
    ...shape,
    grammarClass: 'regular',
    lambda2,
    lambda2PerColumn: shape.columnsPerEmission > 1 ? lambda2 ** (1 / shape.columnsPerEmission) : lambda2,
  }
}

// T[k][l]: the probability that the emission after state k's is state l's.
// Rules that end the parse are dropped and the rest normalized, because the
// length distribution contributes nothing to the windowing error (it is the
// same inside the window as outside it).
function transitionMatrix(
  rules: Production[],
  terminals: Set<string>,
  emittingStates: string[],
  parameters: Record<string, number>,
): number[][] | string {
  const index = new Map(emittingStates.map((name, k) => [name, k]))
  const weight = new Map<string, Map<string, number>>()
  for (const rule of rules) {
    const continued = rule.to.filter((s) => !terminals.has(s))
    if (continued.length !== 1) continue // a rule that ends the parse
    let value: number
    try {
      value = rule.prob ? evaluate(rule.prob, parameters, 1) : 1
    } catch (error) {
      return error instanceof Error ? error.message : String(error)
    }
    const row = weight.get(rule.from) ?? new Map<string, number>()
    row.set(continued[0]!, (row.get(continued[0]!) ?? 0) + value)
    weight.set(rule.from, row)
  }
  const matrix: number[][] = []
  for (const state of emittingStates) {
    // the nonterminal the emitting rule continues from, usually NAME*
    const emitting = rules.find((rule) => rule.from === state && rule.to.some((s) => terminals.has(s)))
    const after = emitting?.to.find((s) => !terminals.has(s)) ?? state
    const row = reachable(after, weight, index, emittingStates.length)
    const total = row.reduce((a, b) => a + b, 0)
    if (!(total > 0)) {
      return `the grammar leaves state ${state} with nowhere to go, so its columns are not a Markov chain: every column has its own model, and a window would shift all of them`
    }
    matrix.push(row.map((x) => x / total))
  }
  return matrix
}

// The emitting states reachable from 'start' through non-emitting ones, with
// the total weight of the paths. Non-emitting states are eliminated by
// iterating to convergence, which is enough for the grammars xrate writes
// (whose non-emitting states form a directed acyclic graph).
function reachable(start: string, weight: Map<string, Map<string, number>>, index: Map<string, number>, states: number) {
  const row = new Array<number>(states).fill(0)
  let mass = new Map<string, number>([[start, 1]])
  for (let step = 0; step < 100 && mass.size; step++) {
    const next = new Map<string, number>()
    for (const [state, m] of mass) {
      if (m <= 0) continue
      const k = index.get(state)
      if (k !== undefined) {
        row[k] += m
        continue
      }
      for (const [destination, w] of weight.get(state) ?? []) next.set(destination, (next.get(destination) ?? 0) + m * w)
    }
    mass = next
  }
  return row
}

// |lambda2| of a row-stochastic matrix, by power iteration on a row vector
// whose entries add up to zero. That subspace is invariant (u T . 1 = u . 1)
// and complementary to the stationary distribution, which is why the error
// in a forward message lives in it: the error is a signed measure of total
// mass zero. The entries are recentred at every step, because rounding would
// otherwise let the stationary component back in, and the growth factor is
// averaged in the log, so that a complex pair of second eigenvalues (whose
// iterates oscillate) gives the right modulus.
export function secondEigenvalue(matrix: number[][]) {
  const n = matrix.length
  if (n < 2) return 0
  let best = 0
  for (const alternate of [false, true]) {
    const u = Array.from({ length: n }, (_, k) => (alternate ? Math.sin(1.7 * k + 0.3) : k % 2 ? 1 : -1))
    recentre(u)
    let steps = 0
    let logs = 0
    for (let step = 1; step <= 2000; step++) {
      const v = new Array<number>(n).fill(0)
      for (let k = 0; k < n; k++) {
        if (!u[k]) continue
        for (let l = 0; l < n; l++) v[l] += u[k]! * matrix[k]![l]!
      }
      recentre(v)
      const before = u.reduce((a, b) => a + Math.abs(b), 0)
      const norm = v.reduce((a, b) => a + Math.abs(b), 0)
      if (norm < 1e-200 || before <= 0) break
      // the first steps are transient: only average once settled
      if (step > 50) {
        logs += Math.log(norm / before)
        steps++
      }
      for (let k = 0; k < n; k++) u[k] = v[k]! / norm
    }
    best = Math.max(best, steps ? Math.exp(logs / steps) : 0)
  }
  return best
}

function recentre(u: number[]) {
  const mean = u.reduce((a, b) => a + b, 0) / u.length
  for (let k = 0; k < u.length; k++) u[k]! -= mean
}

// ---------------------------------------------------------------------------
// From the mixing rate to an overlap

// How many columns of context a tolerance needs, at a per-column decay rate.
// Not rounded: the overlap is twice this, and it is that which is rounded, so
// that the numbers match tests/tools/window-overlap.pl and doc/Windowing.md.
export function contextColumns(ratePerColumn: number, tolerance: number) {
  if (!(ratePerColumn > 0)) return 0
  if (ratePerColumn >= 1) return Number.POSITIVE_INFINITY
  return Math.log(1 / tolerance) / Math.log(1 / ratePerColumn)
}

// The tolerance that a given amount of context achieves, the inverse of the
// above: what the plugin can honestly claim when the window is too small to
// hold all the overlap the asked-for tolerance implies.
export function toleranceOfContext(ratePerColumn: number, context: number) {
  if (!(ratePerColumn > 0) || ratePerColumn >= 1) return 1
  return Math.min(1, ratePerColumn ** context)
}

// How many times the band (xrate's -l) a phylo-SCFG's windows overlap by.
// This is measured, not proved: at one band the worst base-pair probability
// in a Pfold run was 0.56 out, and at two bands 0.0095 (doc/Windowing.md).
export function bandOverlapSpans(tolerance: number) {
  return tolerance >= 0.1 ? 2 : 4
}

// The other direction: what a given number of bands of overlap is worth. One
// band bounds nothing (a window's core sees its own structures whole, but the
// posteriors that make up the base-pair probabilities reach further).
export function toleranceOfBandSpans(spans: number) {
  return spans >= 4 ? 0.01 : spans >= 2 ? 0.1 : 1
}

// xrate normalizes its posteriors only approximately -- it writes some above
// 1 -- so no windowing tolerance finer than about this is meaningful.
export const FINEST_TOLERANCE = 0.01

export interface WindowPlan {
  // columns per window, and how many of them two neighbours share
  size: number
  overlap: number
  // window starts, ends and core boundaries are all multiples of this: 3 for
  // a codon grammar, whose windows must fall in frame
  stride: number
}

export interface WindowSafety {
  plan: WindowPlan
  // how many windows the plan needs for this alignment
  windows: number
  // where the overlap came from
  basis: 'exact' | 'mixing-rate' | 'band'
  // the tolerance the plan achieves, which can be worse than the one asked
  // for if the window was too small to hold the overlap it implies
  tolerance: number
  // for a banded grammar, how many times the band the overlap is
  bandSpans?: number
  // anything the analysis knows about its own grammar that the rules above
  // do not, shown with the tolerance (XDecoder's measured exception)
  note?: string
  // set when the grammar cannot be windowed and more than one window would
  // be needed: the analysis must refuse to run rather than give wrong answers
  refusal?: string
}

/** The class of a grammar with base pairs, for an analysis that knows its own. */
export function bandedScfg(): GrammarWindowing {
  return { grammarClass: 'banded', emittingStates: [], columnsPerEmission: 1, pairEmissions: true, bifurcations: true }
}

/**
 * The windows an analysis should use: how big, how much overlap, and in what
 * stride, given what the grammar is and how exact the answer must be.
 *
 * `window` is the size asked for, which is raised if it cannot hold the
 * overlap and a core as well, and `maxSpan` is xrate's -l for a grammar with
 * base pairs.
 */
export function windowSafety(
  windowing: GrammarWindowing,
  options: {
    length: number
    window: number
    tolerance: number
    maxSpan?: number
    // for a banded grammar, how many times the band to overlap by, instead
    // of what the tolerance implies, with the reason to show beside it
    bandSpans?: number
    note?: string
  },
): WindowSafety {
  const stride = windowing.columnsPerEmission
  const round = (columns: number) => Math.max(stride, Math.ceil(columns / stride) * stride)
  const tolerance = Math.max(options.tolerance, FINEST_TOLERANCE)

  // one window: the answer is the one a single run gives, whatever the
  // grammar, so nothing here can make it wrong
  const single = (): WindowSafety => ({
    plan: { size: options.length, overlap: 0, stride },
    windows: 1,
    basis: 'exact',
    tolerance: 0,
  })
  if (options.length <= options.window) return single()

  const refuse = (reason: string): WindowSafety => ({
    plan: { size: options.window, overlap: 0, stride },
    windows: 0,
    basis: 'exact',
    tolerance: 1,
    refusal: reason,
  })

  let wanted: number
  let basis: WindowSafety['basis']
  let bandSpans: number | undefined
  switch (windowing.grammarClass) {
    case 'independent':
      // each group of columns is independent of the others given the tree, so
      // no overlap is needed at all -- only windows that fall in frame
      wanted = 0
      basis = 'exact'
      break
    case 'regular': {
      const rate = windowing.lambda2PerColumn ?? windowing.stay
      if (rate === undefined) return refuse('the grammar has several states but no mixing rate could be worked out from it, so how much context a window needs is unknown')
      wanted = round(Math.round(2 * contextColumns(rate, tolerance)))
      basis = 'mixing-rate'
      break
    }
    case 'banded': {
      if (!options.maxSpan) {
        return refuse(
          'the grammar has base pairs but no longest base-pair span (xrate\u2019s -l), so a window can cut a pair in half however much the windows overlap: set a span, or run the alignment in one piece',
        )
      }
      bandSpans = options.bandSpans ?? bandOverlapSpans(tolerance)
      wanted = round(bandSpans * options.maxSpan)
      basis = 'band'
      break
    }
    case 'context-dependent':
      // consecutive emissions share a column, so the dependence runs through
      // columns the alignment shows; doc/Windowing.md does not bound it, and
      // the band rule is the conservative stand-in
      bandSpans = 2
      wanted = round(2 * (options.maxSpan ?? windowing.columnsPerEmission))
      basis = 'band'
      break
    default:
      return refuse('the grammar\u2019s states are tied to the column index, so every column of a window would be given the wrong model: run the alignment in one piece')
  }

  // the window must hold both overlaps and a core between them, so the
  // overlap can be at most half of it; when the tolerance asks for more than
  // that, say what the overlap actually achieves rather than what was asked
  const size = round(Math.max(options.window, 2 * stride))
  const overlap = Math.min(wanted, Math.floor(size / (2 * stride)) * stride)
  const rate = windowing.lambda2PerColumn ?? windowing.stay
  const spans = bandSpans === undefined ? undefined : (overlap / (options.maxSpan || 1))
  const achieved =
    basis === 'exact' ? 0
    : basis === 'band' ? toleranceOfBandSpans(spans ?? 0)
    : overlap >= wanted ? tolerance
    // the window was too small to hold the overlap the tolerance asked for,
    // so say what this overlap is actually worth, to two figures: the bound
    // is not tight enough for more to mean anything
    : rate !== undefined ? Number(toleranceOfContext(rate, overlap / 2).toPrecision(2))
    : 1
  const step = Math.max(stride, size - overlap)
  return {
    plan: { size, overlap, stride },
    windows: Math.max(1, Math.ceil((options.length - size) / step) + 1),
    basis,
    tolerance: achieved,
    ...(spans === undefined ? {} : { bandSpans: spans }),
    ...(options.note === undefined ? {} : { note: options.note }),
  }
}

const count = (n: number) => n.toLocaleString('en-US')

/**
 * What the summary should say about the approximation windows make: nothing
 * to apologize for when there is one window, and otherwise where the overlap
 * came from and what it is worth.
 */
export function windowSummary(safety: WindowSafety, windowing: GrammarWindowing, windows = safety.windows): SummaryItem[] {
  if (windows <= 1) {
    return [{ label: 'Windows', value: 1, detail: 'exact: the whole alignment was run in one piece' }]
  }
  const { size, overlap, stride } = safety.plan
  const frame = stride > 1 ? `, in steps of ${stride} columns so that every window starts in frame` : ''
  const items: SummaryItem[] = [
    {
      label: 'Windows',
      value: windows,
      detail:
        overlap > 0
          ? `${count(size)} columns, overlapping by ${count(overlap)}; each column has at least ${count(Math.floor(overlap / 2))} columns of context${frame}`
          : `${count(size)} columns, not overlapping${frame}`,
    },
  ]
  const approximate = 'xrate normalizes its posteriors only approximately, so figures finer than 1% are not meaningful'
  if (safety.basis === 'exact') {
    items.push({
      label: 'Window tolerance',
      value: 'exact',
      detail:
        'the grammar emits every column from the same state, so the columns of a window are independent of the rest of the alignment given the tree',
    })
    return items
  }
  if (safety.basis === 'band') {
    const spans = safety.bandSpans ?? 0
    items.push({
      label: 'Window tolerance',
      value: safety.tolerance >= 1 ? 'not bounded' : safety.tolerance,
      detail:
        `the overlap is ${spans.toFixed(spans === Math.round(spans) ? 0 : 1)}\u00d7 the longest base pair allowed, which is an empirical rule from doc/Windowing.md` +
        ` measured on simulated alignments, not a proved bound${safety.note ? `. ${safety.note}` : ''}. ${approximate}`,
    })
    return items
  }
  const rate = windowing.lambda2PerColumn ?? windowing.stay
  const fromStay =
    windowing.stay !== undefined && rate !== undefined && Math.abs(rate - windowing.stay) <= 0.01 * windowing.stay
      ? " (the fitted 'stay' parameter)"
      : ''
  items.push({
    label: 'Window tolerance',
    value: safety.tolerance,
    detail:
      `from the grammar's mixing rate ${rate === undefined ? '?' : rate.toPrecision(4)}${fromStay}: posteriors should be within ${safety.tolerance} of a` +
      ` single-window run. That bound is a safe one, not a tight one \u2014 in the alignments measured in doc/Windowing.md the error was 5 to 7 times smaller. ${approximate}`,
  })
  return items
}
