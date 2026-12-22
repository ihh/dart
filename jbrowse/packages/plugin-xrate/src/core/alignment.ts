// Multiple alignments, as the analyses use them: read from Stockholm or
// aligned FASTA, cut into column ranges, reverse-complemented, and written
// as Stockholm for xrate.

import { GAP_CHARS, type ReferenceMapping, columnPositions, parseStockholm } from './annotations'

export interface Alignment {
  names: string[]
  // aligned sequences, all of the same length, in the order of names
  rows: string[]
  // the tree, in Newick format, if there is one
  tree?: string
}

// Where the alignment lies in the genome: one row (the reference) is the
// genome's sequence, from 1-based position start, on the forward strand or,
// if reverse, the reverse strand (positions then decrease along the row).
export interface Reference extends ReferenceMapping {
  row: string
}

export function columns(alignment: Alignment) {
  return alignment.rows[0]?.length ?? 0
}

// Reads the first alignment in a Stockholm file, or an aligned FASTA file.
export function parseAlignment(text: string): Alignment {
  if (text.trimStart().startsWith('>')) return parseFasta(text)
  const [stockholm] = parseStockholm(text)
  if (!stockholm || stockholm.rows.size === 0) {
    throw new Error('No alignment found: expected Stockholm format (# STOCKHOLM 1.0) or aligned FASTA')
  }
  const tree = stockholm.fileAnnotations.get('NH')?.replace(/\s+/g, '')
  return checked({ names: [...stockholm.rows.keys()], rows: [...stockholm.rows.values()], tree: tree || undefined })
}

export function parseFasta(text: string): Alignment {
  return checked(rawFasta(text))
}

// The records as they are written, with no check that they line up.
function rawFasta(text: string): Alignment {
  const names: string[] = []
  const rows: string[] = []
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith('>')) {
      names.push(line.slice(1).trim().split(/\s+/)[0] || `seq${names.length + 1}`)
      rows.push('')
    } else if (names.length && line.trim()) {
      rows[rows.length - 1] += line.trim()
    }
  }
  return { names, rows }
}

function checked(alignment: Alignment) {
  const problems = alignmentProblems(alignment)
  if (problems.length) throw new Error(problems.join('; '))
  return alignment
}

// Unaligned sequences: FASTA whose records are not all the same length, so
// they are not an alignment yet and an AlignmentSource has something to do.
// The first record is the one the rest are aligned to. Undefined when the
// text is not FASTA, holds fewer than two records, or already lines up.
export function parseUnalignedFasta(text: string) {
  if (!text.trimStart().startsWith('>')) return undefined
  let parsed: Alignment
  try {
    parsed = parseFasta(text)
    return undefined // it parsed as an alignment, so it is one
  } catch {
    parsed = rawFasta(text)
  }
  if (parsed.rows.length < 2) return undefined
  const lengths = new Set(parsed.rows.map((row) => row.length))
  if (lengths.size < 2) return undefined
  return parsed.names.map((name, i) => ({ name, sequence: parsed.rows[i]!.replace(/[-.]/g, '') }))
}

export function alignmentProblems(alignment: Alignment): string[] {
  const problems: string[] = []
  if (alignment.rows.length < 2) problems.push('An alignment needs at least two sequences')
  const length = columns(alignment)
  const uneven = alignment.names.filter((_, i) => alignment.rows[i]!.length !== length)
  if (uneven.length) problems.push(`Rows differ in length (${uneven.join(', ')} differ from ${alignment.names[0]})`)
  const seen = new Set<string>()
  for (const name of alignment.names) {
    if (seen.has(name)) problems.push(`Two rows are called ${name}`)
    seen.add(name)
  }
  const bad = alignment.names.filter((name) => /[\s(),:;]/.test(name))
  if (bad.length) problems.push(`Row names cannot contain spaces, parentheses, commas, colons or semicolons (${bad.join(', ')})`)
  // xrate matches rows to the tree by name, and it does not strip the
  // /start-end suffix: a row the tree does not name is not quietly dropped,
  // it changes the fit, so say so rather than return a wrong answer
  if (alignment.tree) {
    const leaves = treeLabels(alignment.tree)
    const unnamed = alignment.names.filter((name) => !leaves.has(name))
    if (unnamed.length) {
      problems.push(
        `The tree does not name ${unnamed.length === 1 ? 'the row' : 'the rows'} ${unnamed.slice(0, 4).join(', ')}${
          unnamed.length > 4 ? ` and ${unnamed.length - 4} more` : ''
        }. xrate matches rows to the tree by name, exactly as written, so a row the tree does not name changes the answer. ` +
          'Give the #=GF NH tree the same names as the rows (the start-end suffix included), or leave the tree out and one will be estimated.',
      )
    }
  }
  return problems
}

/** Every label in a Newick tree: leaves, named internal nodes and the root. */
export function treeLabels(tree: string) {
  return new Set(
    tree
      .replace(/:[-\d.eE+]+/g, '')
      .split(/[(),;]/)
      .map((label) => label.trim())
      .filter(Boolean),
  )
}

// The alignment in Stockholm format, with the tree (if any) and, optionally,
// #=GC lines.
export function toStockholm(alignment: Alignment, columnAnnotations: Record<string, string> = {}) {
  const tags = Object.keys(columnAnnotations).map((tag) => `#=GC ${tag}`)
  const width = Math.max(...alignment.names.map((name) => name.length), ...tags.map((tag) => tag.length), 7) + 1
  const lines = ['# STOCKHOLM 1.0']
  if (alignment.tree) lines.push(`${'#=GF NH'.padEnd(width)}${alignment.tree}`)
  alignment.names.forEach((name, i) => lines.push(`${name.padEnd(width)}${alignment.rows[i]}`))
  Object.entries(columnAnnotations).forEach(([tag, text]) => lines.push(`${`#=GC ${tag}`.padEnd(width)}${text}`))
  lines.push('//', '')
  return lines.join('\n')
}

// Columns [start, end) of the alignment.
export function sliceColumns(alignment: Alignment, start: number, end: number): Alignment {
  return { ...alignment, rows: alignment.rows.map((row) => row.slice(start, end)) }
}

const COMPLEMENT: Record<string, string> = {
  A: 'T', C: 'G', G: 'C', T: 'A', U: 'A', R: 'Y', Y: 'R', K: 'M', M: 'K', S: 'S', W: 'W', B: 'V', V: 'B', D: 'H', H: 'D', N: 'N',
}

// rna: complement A with U rather than T
export function reverseComplementSequence(sequence: string, rna = false) {
  let out = ''
  for (let i = sequence.length - 1; i >= 0; i--) {
    const c = sequence[i]!
    const upper = c.toUpperCase()
    const complement = rna && upper === 'A' ? 'U' : (COMPLEMENT[upper] ?? c)
    out += c === upper ? complement : complement.toLowerCase()
  }
  return out
}

// The reverse complement of every row, and the reference placed on the other
// strand: the analyses use this to look at the reverse strand.
export function reverseComplement(alignment: Alignment, reference: Reference): { alignment: Alignment; reference: Reference } {
  const row = alignment.rows[referenceIndex(alignment, reference)]!
  const residues = [...row].filter((c) => !GAP_CHARS.includes(c)).length
  const last = reference.reverse ? reference.start - residues + 1 : reference.start + residues - 1
  return {
    alignment: { ...alignment, rows: alignment.rows.map((r) => reverseComplementSequence(r, isRna(alignment))) },
    reference: { ...reference, start: last, reverse: !reference.reverse },
  }
}

// Whether the alignment is written with U rather than T.
export function isRna(alignment: Alignment) {
  return alignment.rows.some((row) => /[Uu]/.test(row)) && !alignment.rows.some((row) => /[Tt]/.test(row))
}

export function referenceIndex(alignment: Alignment, reference: Reference) {
  const index = alignment.names.indexOf(reference.row)
  if (index < 0) throw new Error(`The alignment has no row called "${reference.row}" (it has ${alignment.names.join(', ')})`)
  return index
}

// For each column, the 0-based genome position of the reference's residue,
// or -1 where the reference has a gap.
export function referencePositions(alignment: Alignment, reference: Reference) {
  return columnPositions(alignment.rows[referenceIndex(alignment, reference)]!, reference)
}

// The reference's sequence (without gaps) in columns [start, end), in the
// order of the alignment.
export function referenceResidues(alignment: Alignment, reference: Reference, start: number, end: number) {
  return [...alignment.rows[referenceIndex(alignment, reference)]!.slice(start, end)].filter((c) => !GAP_CHARS.includes(c)).join('')
}

// Removes the columns that are gaps in every row (xrate can't annotate them
// usefully, and alignments cut from a larger one often have some). Returns
// the alignment and, for each of its columns, the original column.
export function dropAllGapColumns(alignment: Alignment): { alignment: Alignment; kept: number[] } {
  const kept: number[] = []
  for (let column = 0; column < columns(alignment); column++) {
    if (alignment.rows.some((row) => !GAP_CHARS.includes(row[column]!))) kept.push(column)
  }
  return { alignment: { ...alignment, rows: alignment.rows.map((row) => kept.map((c) => row[c]).join('')) }, kept }
}
