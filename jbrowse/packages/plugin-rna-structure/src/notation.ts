// Reading RNA secondary structures written in any of the common notations:
//
// - dot-bracket (ViennaRNA): ( ) for pairs, [ ] { } < > for pseudoknots,
//   and . for unpaired bases;
// - WUSS (Infernal and Rfam): < > ( ) [ ] { } for nested pairs, Aa, Bb, ...
//   for pseudoknots, and . : , _ - ~ for unpaired bases of various kinds;
// - xrate annotation rows (e.g. #=GC SS_cons): < > for pairs and . _ , -
//   for unpaired bases.
//
// All three are read by one lenient parser: each kind of bracket, and each
// letter, is matched separately, and the pairs that cross others are found
// afterwards rather than taken from the notation.

/** Which notation a structure string looks like it is written in. */
export type Notation = 'dot-bracket' | 'WUSS' | 'xrate'

export interface Pair {
  /** 0-based position of the 5' base */
  i: number
  /** 0-based position of the 3' base */
  j: number
}

export interface Helix {
  /** 0-based positions: the outermost pair is (i, j), the innermost (i + length - 1, j - length + 1) */
  i: number
  j: number
  length: number
  /** the helix is made of pseudoknotted pairs */
  pseudoknot: boolean
}

export interface Structure {
  length: number
  notation: Notation
  /** pairTable[i] is the 0-based partner of base i, or -1 */
  pairTable: number[]
  /** the same, keeping only the pairs of the nested (pseudoknot-free) part */
  nestedTable: number[]
  /** every pair, i < j, ordered by i */
  pairs: Pair[]
  /** the pairs that cross pairs of the nested part */
  pseudoknots: Pair[]
  /** dot-bracket with ( ) for nested pairs and [ ] { } < > Aa Bb ... for pseudoknots */
  dotBracket: string
  helices: Helix[]
}

export class StructureError extends Error {
  /** 1-based position of the offending character, if there is one */
  readonly position?: number

  constructor(message: string, position?: number) {
    super(message)
    this.name = 'StructureError'
    this.position = position
  }
}

const OPENERS: Record<string, string> = { '(': ')', '<': '>', '[': ']', '{': '}' }
const CLOSERS: Record<string, string> = { ')': '(', '>': '<', ']': '[', '}': '{' }
const UNPAIRED = new Set(['.', ':', ',', '_', '-', '~'])
// The order in which groups of pairs claim a place in the nested part: the
// usual meaning of each bracket in dot-bracket, then WUSS's pseudoknot letters.
const GROUP_ORDER = ['(', '<', '[', '{']

function isUpper(c: string) {
  return c >= 'A' && c <= 'Z'
}

function isLower(c: string) {
  return c >= 'a' && c <= 'z'
}

/**
 * Guess the notation from the characters used (for display only: the parser
 * reads all of them). Structures with only < > and . , _ - are valid WUSS
 * too, but are what xrate writes.
 */
export function detectNotation(text: string): Notation {
  if (/[A-Za-z:~]/.test(text)) {
    return 'WUSS'
  }
  const roundOrSquare = /[()[\]{}]/.test(text)
  if (/[,_-]/.test(text)) {
    return roundOrSquare ? 'WUSS' : 'xrate'
  }
  return /[<>]/.test(text) && !roundOrSquare ? 'xrate' : 'dot-bracket'
}

/**
 * Parse a structure. Whitespace is ignored; anything other than brackets,
 * letters and the unpaired symbols is an error, as are unbalanced brackets.
 */
export function parseStructure(input: string): Structure {
  const text = input.replace(/\s+/g, '')
  const n = text.length
  const pairTable = new Array<number>(n).fill(-1)
  const stacks = new Map<string, number[]>()
  const groups = new Map<string, Pair[]>()

  for (let p = 0; p < n; p++) {
    const c = text[p]!
    if (UNPAIRED.has(c)) {
      continue
    }
    let open: string | undefined
    let close: string | undefined
    if (c in OPENERS) {
      open = c
    } else if (c in CLOSERS) {
      close = CLOSERS[c]
    } else if (isUpper(c)) {
      open = c
    } else if (isLower(c)) {
      close = c.toUpperCase()
    } else {
      throw new StructureError(`Unexpected character '${c}' at position ${p + 1}`, p + 1)
    }
    if (open !== undefined) {
      const stack = stacks.get(open) ?? []
      stack.push(p)
      stacks.set(open, stack)
    } else if (close !== undefined) {
      const i = stacks.get(close)?.pop()
      if (i === undefined) {
        throw new StructureError(
          `Unbalanced structure: '${c}' at position ${p + 1} has no matching '${close}'`,
          p + 1,
        )
      }
      pairTable[i] = p
      pairTable[p] = i
      const group = groups.get(close) ?? []
      group.push({ i, j: p })
      groups.set(close, group)
    }
  }
  for (const [open, stack] of stacks) {
    if (stack.length) {
      const p = stack[0]!
      const closer = OPENERS[open] ?? open.toLowerCase()
      throw new StructureError(
        `Unbalanced structure: '${open}' at position ${p + 1} has no matching '${closer}'` +
          (stack.length > 1 ? ` (${stack.length} unmatched '${open}' in all)` : ''),
        p + 1,
      )
    }
  }

  const nestedTable = nestedPart(n, groups)
  const nested: Pair[] = []
  const pseudoknots: Pair[] = []
  for (let i = 0; i < n; i++) {
    const j = pairTable[i]!
    if (j > i) {
      ;(nestedTable[i] === j ? nested : pseudoknots).push({ i, j })
    }
  }
  return structureFromPairs(n, nested, pseudoknots, detectNotation(text))
}

/**
 * A structure from its pairs, split into the nested part (which must not
 * cross) and the pseudoknotted pairs.
 */
export function structureFromPairs(
  n: number,
  nested: Pair[],
  pseudoknots: Pair[],
  notation: Notation = 'dot-bracket',
): Structure {
  const nestedTable = pairTableFromPairs(n, nested)
  const pairTable = pairTableFromPairs(n, [...nested, ...pseudoknots])
  const sorted = (ps: Pair[]) => [...ps].sort((a, b) => a.i - b.i)
  return {
    length: n,
    notation,
    pairTable,
    nestedTable,
    pairs: sorted([...nested, ...pseudoknots]),
    pseudoknots: sorted(pseudoknots),
    dotBracket: toDotBracket(n, nestedTable, pseudoknots),
    helices: [...findHelices(nestedTable, false), ...findHelices(pairTableFromPairs(n, pseudoknots), true)].sort(
      (a, b) => a.i - b.i,
    ),
  }
}

/** Parse, returning the error instead of throwing it. */
export function tryParseStructure(input: string): { structure?: Structure; error?: string } {
  try {
    return { structure: parseStructure(input) }
  } catch (e) {
    return { error: e instanceof Error ? e.message : String(e) }
  }
}

// Each group of pairs (one per bracket type or letter) is nested within
// itself. Groups claim their pairs in GROUP_ORDER, then letters
// alphabetically; a pair that crosses a pair already claimed is a pseudoknot.
function nestedPart(n: number, groups: Map<string, Pair[]>) {
  const table = new Array<number>(n).fill(-1)
  const order = [...groups.keys()].sort((a, b) => rank(a) - rank(b) || a.localeCompare(b))
  for (const key of order) {
    for (const { i, j } of groups.get(key)!) {
      if (!crossesAny(table, i, j)) {
        table[i] = j
        table[j] = i
      }
    }
  }
  return table
}

function rank(key: string) {
  const r = GROUP_ORDER.indexOf(key)
  return r === -1 ? GROUP_ORDER.length : r
}

function crossesAny(table: number[], i: number, j: number) {
  for (let k = i + 1; k < j; k++) {
    const l = table[k]!
    if (l !== -1 && (l < i || l > j)) {
      return true
    }
  }
  return false
}

const PK_BRACKETS = ['[]', '{}', '<>']

/** Dot-bracket for a nested table and its pseudoknots, which get [] {} <> Aa Bb ... by level. */
export function toDotBracket(n: number, nestedTable: number[], pseudoknots: Pair[] = []) {
  const chars = new Array<string>(n).fill('.')
  for (let i = 0; i < n; i++) {
    const j = nestedTable[i]!
    if (j > i) {
      chars[i] = '('
      chars[j] = ')'
    }
  }
  // the lowest level at which a pseudoknotted pair crosses no pair already there
  const levels: number[][] = []
  for (const { i, j } of [...pseudoknots].sort((a, b) => a.i - b.i)) {
    let level = 0
    while (level < levels.length && crossesAny(levels[level]!, i, j)) {
      level++
    }
    levels[level] ??= new Array<number>(n).fill(-1)
    levels[level]![i] = j
    levels[level]![j] = i
    const bracket = PK_BRACKETS[level]
    const letter = String.fromCharCode(65 + level - PK_BRACKETS.length)
    chars[i] = bracket ? bracket[0]! : letter
    chars[j] = bracket ? bracket[1]! : letter.toLowerCase()
  }
  return chars.join('')
}

/** Maximal runs of stacked pairs (i, j), (i + 1, j - 1), ... */
export function findHelices(table: number[], pseudoknot = false): Helix[] {
  const helices: Helix[] = []
  const n = table.length
  for (let i = 0; i < n; i++) {
    const j = table[i]!
    if (j <= i) {
      continue
    }
    // start only at the outermost pair of a stack
    if (i > 0 && table[i - 1] === j + 1) {
      continue
    }
    let length = 1
    while (i + length < j - length && table[i + length] === j - length) {
      length++
    }
    helices.push({ i, j, length, pseudoknot })
  }
  return helices
}

/** A pair table from a list of pairs. */
export function pairTableFromPairs(n: number, pairs: Pair[]) {
  const table = new Array<number>(n).fill(-1)
  for (const { i, j } of pairs) {
    table[i] = j
    table[j] = i
  }
  return table
}
