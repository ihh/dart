// Secondary structure strings, in any of the notations that features carry.
//
// One parser reads them all, because they agree wherever they overlap:
//  - dot-bracket: '()' pairs, plus '[]', '{}', '<>' and Aa, Bb, ... for
//    pseudoknots (extended dot-bracket); '.' unpaired
//  - WUSS (Rfam's SS_cons): '<>', '()', '[]', '{}' pairs; Aa, Bb, ... for
//    pseudoknots (upper case opens, lower case closes); ':', ',', '_', '-',
//    '~' and '.' unpaired
//  - xrate's annotation rows: '<>' pairs; '.', ',', '_' and '-' unpaired

const OPENING: Record<string, string> = { '(': ')', '[': ']', '{': '}', '<': '>' }
const CLOSING: Record<string, string> = { ')': '(', ']': '[', '}': '{', '>': '<' }
const UNPAIRED = new Set(['.', ',', ':', '_', '-', '~'])

// The pairs of a structure, as 0-based indices [k, l] into the string with
// k < l, sorted by k. Throws an error that says where an unbalanced or
// unexpected character is (1-based), so that a bad attribute can be found.
export function parseStructure(structure: string): Array<[number, number]> {
  const text = structure.trim()
  // one stack per kind of bracket: pseudoknots cross other kinds of pairs
  const stacks = new Map<string, number[]>()
  const pairs: Array<[number, number]> = []
  for (let k = 0; k < text.length; k++) {
    const c = text[k]!
    if (UNPAIRED.has(c)) continue
    let opener: string | undefined
    let closes: string | undefined
    if (c in OPENING) opener = c
    else if (c in CLOSING) closes = CLOSING[c]
    else if (c >= 'A' && c <= 'Z') opener = c
    else if (c >= 'a' && c <= 'z') closes = c.toUpperCase()
    else throw new Error(`unexpected character '${c}' at position ${k + 1} of the structure`)

    if (opener !== undefined) {
      let stack = stacks.get(opener)
      if (!stack) stacks.set(opener, (stack = []))
      stack.push(k)
    } else {
      const open = stacks.get(closes!)?.pop()
      if (open === undefined) throw new Error(`unmatched '${c}' at position ${k + 1} of the structure`)
      pairs.push([open, k])
    }
  }
  const unclosed = [...stacks.values()].flat()
  if (unclosed.length) {
    const k = Math.min(...unclosed)
    throw new Error(`unmatched '${text[k]}' at position ${k + 1} of the structure`)
  }
  return pairs.sort((a, b) => a[0] - b[0])
}

// The pairs of a structure that covers a feature from start to end (0-based,
// half-open), as 0-based genome positions [i, j] with i < j. The structure
// reads 5' to 3' along the feature's strand, so on the minus strand its
// first character is the feature's last base.
export function structureGenomePairs(
  structure: string,
  start: number,
  end: number,
  strand?: number,
): Array<[number, number]> {
  const length = structure.trim().length
  if (length !== end - start) {
    throw new Error(`the structure has ${length} characters, but the feature is ${end - start} bases long`)
  }
  const position = strand === -1 ? (k: number) => end - 1 - k : (k: number) => start + k
  return parseStructure(structure)
    .map(([k, l]): [number, number] => {
      const a = position(k)
      const b = position(l)
      return a < b ? [a, b] : [b, a]
    })
    .sort((x, y) => x[0] - y[0])
}
