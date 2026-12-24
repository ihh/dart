// Turning xrate's output into features on a reference genome.
//
// xrate annotates alignment columns. To show an annotation in a genome
// browser, one row of the alignment is taken as the reference: each column
// where that row has a residue maps to one position of the genome, and
// columns where it has a gap are dropped.

export const GAP_CHARS = '-._'

export interface StockholmAlignment {
  name: string
  // sequence rows, in file order, with the blocks of a wrapped file joined
  rows: Map<string, string>
  // per-column annotation (#=GC TAG ...), keyed by tag
  columnAnnotations: Map<string, string>
  // per-file annotation (#=GF TAG ...), keyed by tag (repeated tags joined)
  fileAnnotations: Map<string, string>
}

// Parses the alignments in a Stockholm file.
export function parseStockholm(text: string): StockholmAlignment[] {
  const alignments: StockholmAlignment[] = []
  let current: StockholmAlignment | undefined
  const start = () => {
    current = {
      name: `Alignment${alignments.length + 1}`,
      rows: new Map(),
      columnAnnotations: new Map(),
      fileAnnotations: new Map(),
    }
    return current
  }
  const append = (map: Map<string, string>, key: string, value: string, separator = '') => {
    map.set(key, map.has(key) ? map.get(key) + separator + value : value)
  }
  for (const line of text.split(/\r?\n/)) {
    if (/^# STOCKHOLM/.test(line)) {
      start()
    } else if (line.startsWith('//')) {
      if (current) alignments.push(current)
      current = undefined
    } else if (line.startsWith('#=GF')) {
      const match = /^#=GF\s+(\S+)\s?(.*)$/.exec(line)
      if (match) {
        const alignment = current ?? start()
        append(alignment.fileAnnotations, match[1]!, match[2]!, ' ')
        if (match[1] === 'ID') alignment.name = match[2]!.trim()
      }
    } else if (line.startsWith('#=GC')) {
      const match = /^#=GC\s+(\S+)\s+(\S+)/.exec(line)
      if (match) append((current ?? start()).columnAnnotations, match[1]!, match[2]!)
    } else if (line.startsWith('#') || !line.trim()) {
      // #=GS, #=GR and other comments are not needed here
    } else {
      const match = /^(\S+)\s+(\S+)/.exec(line)
      if (match) append((current ?? start()).rows, match[1]!, match[2]!)
    }
  }
  if (current && (current.rows.size || current.columnAnnotations.size)) alignments.push(current)
  return alignments
}

export interface WiggleTrack {
  name: string
  chrom: string
  // values[i] is the value for alignment column i (xrate writes one value
  // per column, starting at column 0)
  values: number[]
}

// Parses the fixedStep wiggle files that xrate writes (with -wig).
// xrate writes each track from the alignment's first column (as start=1;
// earlier versions wrote start=0 for the same column), so the start line is
// not needed: the k-th value is for column k, counting from 0.
export function parseWiggle(text: string): WiggleTrack[] {
  const tracks: WiggleTrack[] = []
  let name = ''
  let current: WiggleTrack | undefined
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith('track')) {
      name = /name=("[^"]*"|\S+)/.exec(line)?.[1]?.replace(/"/g, '') ?? ''
    } else if (line.startsWith('fixedStep')) {
      current = { name, chrom: /chrom=(\S+)/.exec(line)?.[1] ?? '', values: [] }
      tracks.push(current)
    } else if (current && line.trim()) {
      current.values.push(Number(line))
    }
  }
  return tracks
}

export interface GffRecord {
  seqname: string
  source: string
  type: string
  // alignment columns, 1-based and inclusive, as xrate writes them
  start: number
  end: number
  score?: number
  strand: string
  attributes: Record<string, string>
}

// Parses GFF (version 2 or 3) as written by xrate (with -gff).
export function parseGff(text: string): GffRecord[] {
  const records: GffRecord[] = []
  for (const line of text.split(/\r?\n/)) {
    if (!line.trim() || line.startsWith('#')) continue
    const fields = line.split('\t')
    if (fields.length < 8) continue
    const attributes: Record<string, string> = {}
    for (const part of (fields[8] ?? '').split(';')) {
      const match = /^\s*([^\s=]+)(?:\s*=\s*|\s+)"?([^"]*)"?\s*$/.exec(part)
      if (match) attributes[match[1]!] = match[2]!
    }
    const score = Number(fields[5])
    records.push({
      seqname: fields[0]!,
      source: fields[1]!,
      type: fields[2]!,
      start: Number(fields[3]),
      end: Number(fields[4]),
      score: fields[5] === '.' || Number.isNaN(score) ? undefined : score,
      strand: fields[6]!,
      attributes,
    })
  }
  return records
}

export interface ReferenceMapping {
  // the reference sequence's name in the genome
  refName: string
  // 1-based position, in the genome, of the row's first residue
  start: number
  // true if the row is the reverse complement of the genome's sequence:
  // positions then decrease from start
  reverse: boolean
}

// Reads "NAME/START-END" coordinates (as in Rfam and Pfam alignments) from a
// row name. START > END means the reverse strand.
export function parseRowName(name: string): ReferenceMapping | undefined {
  const match = /^(.+)\/(\d+)-(\d+)$/.exec(name)
  if (!match) return undefined
  const start = Number(match[2])
  const end = Number(match[3])
  return { refName: match[1]!, start, reverse: start > end }
}

// For each column of an aligned row, the 0-based genome position of its
// residue, or -1 for a gap.
export function columnPositions(row: string, mapping: ReferenceMapping, gapChars = GAP_CHARS): Int32Array {
  const positions = new Int32Array(row.length)
  let offset = 0
  for (let column = 0; column < row.length; column++) {
    if (gapChars.includes(row[column]!)) {
      positions[column] = -1
    } else {
      positions[column] = mapping.reverse ? mapping.start - 1 - offset : mapping.start - 1 + offset
      offset++
    }
  }
  return positions
}

export interface GenomeFeature {
  uniqueId: string
  refName: string
  // 0-based, half-open
  start: number
  end: number
  strand?: number
  type?: string
  name?: string
  score?: number
  source?: string
  [key: string]: unknown
}

// One feature per reference position, with the column's value as its score.
export function wiggleFeatures(
  values: number[],
  positions: Int32Array,
  refName: string,
  idPrefix: string,
  type = 'wiggle',
): GenomeFeature[] {
  const features: GenomeFeature[] = []
  const n = Math.min(values.length, positions.length)
  for (let column = 0; column < n; column++) {
    const position = positions[column]!
    if (position >= 0 && Number.isFinite(values[column])) {
      features.push({
        uniqueId: `${idPrefix}-${column}`,
        refName,
        start: position,
        end: position + 1,
        score: values[column]!,
        type,
        column: column + 1,
      })
    }
  }
  return features
}

// Features for the runs of identical characters in a #=GC line, over
// consecutive reference positions. A run of a digit has that digit as its
// score. Characters in skipChars (by default, gap characters) make no
// features.
export function columnAnnotationFeatures(
  annotation: string,
  positions: Int32Array,
  refName: string,
  tag: string,
  idPrefix: string,
  reverse = false,
  skipChars = GAP_CHARS,
): GenomeFeature[] {
  const features: GenomeFeature[] = []
  const n = Math.min(annotation.length, positions.length)
  let column = 0
  while (column < n) {
    const label = annotation[column]!
    const first = positions[column]!
    if (first < 0 || skipChars.includes(label)) {
      column++
      continue
    }
    let last = first
    const firstColumn = column
    column++
    // extend over gap columns of the reference too, as long as the label
    // continues and positions stay consecutive
    while (column < n && annotation[column] === label) {
      const position = positions[column]!
      if (position >= 0) {
        if (Math.abs(position - last) !== 1) break
        last = position
      }
      column++
    }
    const lo = Math.min(first, last)
    const hi = Math.max(first, last)
    features.push({
      uniqueId: `${idPrefix}-${firstColumn}`,
      refName,
      start: lo,
      end: hi + 1,
      strand: reverse ? -1 : 1,
      type: tag,
      name: label,
      score: /[0-9]/.test(label) ? Number(label) : undefined,
      firstColumn: firstColumn + 1,
      lastColumn: column,
    })
  }
  return features
}

// Maps GFF records, in alignment columns, to the genome. A record whose
// columns all fall in gaps of the reference row is dropped.
export function gffFeatures(
  records: GffRecord[],
  positions: Int32Array,
  refName: string,
  idPrefix: string,
  reverse = false,
): GenomeFeature[] {
  const features: GenomeFeature[] = []
  records.forEach((record, index) => {
    let lo = Infinity
    let hi = -Infinity
    for (let column = record.start - 1; column < Math.min(record.end, positions.length); column++) {
      const position = positions[column]!
      if (position >= 0) {
        lo = Math.min(lo, position)
        hi = Math.max(hi, position)
      }
    }
    if (lo > hi) return
    const strand = record.strand === '-' ? -1 : record.strand === '+' ? 1 : 0
    features.push({
      uniqueId: `${idPrefix}-${index}`,
      refName,
      start: lo,
      end: hi + 1,
      strand: reverse ? -strand : strand,
      type: record.type,
      source: record.source,
      name: record.attributes.Name ?? record.attributes.ID ?? record.type,
      score: record.score,
      firstColumn: record.start,
      lastColumn: record.end,
      ...record.attributes,
    })
  })
  return features
}

// What to show, from the adapter's "annotation" setting:
//   "wiggle" or "wiggle:NAME"  a wiggle track (the first, or the one named)
//   "gc:TAG"                   the #=GC TAG line
//   "gff" or "gff:TYPE"        GFF features (all, or of one type)
export interface AnnotationChoice {
  kind: 'wiggle' | 'gc' | 'gff'
  name: string
}

export function parseAnnotationChoice(text: string): AnnotationChoice {
  const match = /^\s*(wiggle|gc|gff)\s*(?::\s*(.*?))?\s*$/i.exec(text)
  if (!match) throw new Error(`xrate annotation should be "wiggle", "wiggle:NAME", "gc:TAG", "gff" or "gff:TYPE", not "${text}"`)
  const kind = match[1]!.toLowerCase() as AnnotationChoice['kind']
  const name = match[2] ?? ''
  if (kind === 'gc' && !name) throw new Error('xrate annotation "gc:TAG" needs a tag, e.g. gc:SS_cons')
  return { kind, name }
}

// A stretch of coding sequence on the reference, as a feature track gives it:
// half-open, in the reference's own coordinates.
// One transcript's coding sequence: the CDS parts that make it up, which an
// analysis splices together (core/splice.ts).
export interface CodingTranscript {
  id: string
  name: string
  parts: CodingRegion[]
}

export interface CodingRegion {
  start: number
  end: number
  // which base of its codon the region's first base is, for a region that
  // begins mid-codon (GFF3 calls this the phase)
  phase?: number
  // -1 for a region read on the reverse strand
  strand?: number
}

// The codon position of each alignment column, as a row for xrate to constrain
// a reading-frame annotation with: the digit a coding region gives, and '.',
// which matches any state, at every column no region covers or the reference
// does not reach. Overlapping regions are a real feature of viral genomes, and
// the first that covers a column wins, since one row can hold only one frame;
// pass them in the order they should take precedence.
export function frameAnnotation(
  positions: ArrayLike<number>,
  regions: CodingRegion[],
  reverse = false,
): string {
  let row = ''
  for (let c = 0; c < positions.length; c++) {
    const p = positions[c]!
    const region = p < 0 ? undefined : regions.find((r) => p >= r.start && p < r.end)
    if (region === undefined) {
      row += '.'
      continue
    }
    // on the reverse strand the codon is read from the region's last base, and
    // a reverse-complemented alignment has already flipped the sequence, so the
    // two reversals cancel
    const back = (region.strand ?? 1) < 0 !== reverse
    const offset = back ? region.end - 1 - p : p - region.start
    row += String((offset + (region.phase ?? 0)) % 3)
  }
  return row
}
