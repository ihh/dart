// Demo data: a purine riboswitch (the first row of data/xrate/Purine.stock)
// on a small genome, with its consensus structure (SS_cons) as base pairs of
// made-up probabilities, plus some weaker alternative pairs.

import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'

const repo = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../../../..')
export const FLANK = 2450

export function purine() {
  const stockholm = fs.readFileSync(path.join(repo, 'data/xrate/Purine.stock'), 'utf8')
  const [, name, row] = /^(X83878\.1\/168-267)\s+(\S+)/m.exec(stockholm)
  const ss = /^#=GC SS_cons\s+(\S+)/m.exec(stockholm)[1]

  // alignment column -> position in the ungapped sequence
  const positions = []
  let n = 0
  for (const c of row) positions.push(/[-.]/.test(c) ? undefined : n++)
  const riboswitch = row.replace(/[-.]/g, '')

  // the consensus pairs that are in this sequence (both columns ungapped)
  const helices = []
  const stack = []
  for (let col = 0; col < ss.length; col++) {
    if (ss[col] === '<') stack.push(col)
    else if (ss[col] === '>') {
      const open = stack.pop()
      if (positions[open] !== undefined && positions[col] !== undefined) helices.push([positions[open], positions[col]])
    }
  }
  return { name, riboswitch, helices }
}

// chrT: the riboswitch between two FLANK-base stretches of pseudo-random
// sequence (long enough to zoom out to coarser bins); pairs as [i, j, p],
// 0-based positions on chrT.
export function demo() {
  const { name, riboswitch, helices } = purine()
  let seed = 11
  const random = (k) =>
    Array.from({ length: k }, () => 'ACGU'[(seed = (seed * 1103515245 + 12345) % 2147483648) % 4]).join('')
  const sequence = random(FLANK) + riboswitch + random(FLANK)

  const pairs = []
  // the consensus structure: strong, a little weaker at the helix ends
  helices.sort((a, b) => a[0] - b[0])
  for (const [i, j] of helices) {
    const end = !helices.some(([a, b]) => a === i - 1 && b === j + 1) || !helices.some(([a, b]) => a === i + 1 && b === j - 1)
    pairs.push([FLANK + i, FLANK + j, end ? 0.7 : (97 - ((i * 7) % 5)) / 100])
  }
  // alternatives: every third pair slipped by one base (weak), and a rival
  // hairpin in the 3' half (weaker still)
  for (const [i, j] of helices.filter((_, k) => k % 3 === 0)) pairs.push([FLANK + i, FLANK + j - 1, 0.08])
  for (let k = 0; k < 5; k++) pairs.push([FLANK + 62 + k, FLANK + 84 - k, (3 + k) / 100])
  return { name, sequence, pairs }
}
