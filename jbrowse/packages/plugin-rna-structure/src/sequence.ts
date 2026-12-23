// Nucleotide sequences: RNA display, reverse complements, base-pair kinds.

const COMPLEMENT: Record<string, string> = {
  A: 'T', C: 'G', G: 'C', T: 'A', U: 'A', R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K',
  B: 'V', V: 'B', D: 'H', H: 'D', N: 'N',
}

/** Reverse complement of a DNA or RNA sequence (DNA letters out; IUPAC codes kept). */
export function reverseComplement(seq: string): string {
  let out = ''
  for (let k = seq.length - 1; k >= 0; k--) {
    const c = seq[k]!
    const upper = c.toUpperCase()
    const comp = COMPLEMENT[upper] ?? c
    out += c === upper ? comp : comp.toLowerCase()
  }
  return out
}

/** The sequence as RNA, upper case, with T read as U. */
export function toRna(seq: string): string {
  return seq.replace(/\s+/g, '').toUpperCase().replace(/T/g, 'U')
}

const GAPS = /[-.~_]/

export function hasGaps(seq: string) {
  return GAPS.test(seq)
}

export type PairKind = 'canonical' | 'wobble' | 'other' | 'unknown'

/** Watson-Crick, G-U wobble, or something else. */
export function pairKind(a: string | undefined, b: string | undefined): PairKind {
  if (!a || !b) {
    return 'unknown'
  }
  const p = (a + b).toUpperCase().replace(/T/g, 'U')
  if (!/^[ACGU]{2}$/.test(p)) {
    return 'unknown'
  }
  if (p === 'AU' || p === 'UA' || p === 'GC' || p === 'CG') {
    return 'canonical'
  }
  return p === 'GU' || p === 'UG' ? 'wobble' : 'other'
}
