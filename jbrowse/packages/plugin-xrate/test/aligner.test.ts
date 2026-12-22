// The alignment-source extension point, and the pure parts of the Nextclade
// source: what it sends to the aligner and how it reads what comes back.
import { beforeEach, describe, expect, it } from 'vitest'

import {
  alignmentSource,
  alignmentSources,
  registerAlignmentSource,
  sourcesFor,
} from '../src/core/alignmentSource'
import {
  DEFAULT_MIN_SEED_COVER,
  NEXTCLADE_SOURCE_ID,
  alignmentFromOutput,
  nextcladeAlignmentSource,
  toFasta,
} from '../src/aligner/nextcladeSource'

import type { AlignmentRequest, AlignmentSource } from '../src/core/alignmentSource'

const request = (sequences: { name: string; sequence: string }[], reference = 'ACGTACGTAC'): AlignmentRequest => ({
  region: { refName: 'chr1', start: 100, end: 110 },
  reference: { name: 'ref', sequence: reference },
  sequences,
})

const stub = (id: string, accepts?: (r: AlignmentRequest) => boolean): AlignmentSource => ({
  id,
  name: id,
  description: id,
  accepts,
  align: () => Promise.reject(new Error('not used')),
})

describe('the alignment source registry', () => {
  beforeEach(() => {
    for (const source of alignmentSources()) registerAlignmentSource(stub(source.id))
  })

  it('registers a source and finds it by id', () => {
    registerAlignmentSource(stub('files'))
    expect(alignmentSource('files')?.id).toBe('files')
  })

  it('replaces a source registered under the same id, so a plugin can substitute one', () => {
    registerAlignmentSource(stub('files'))
    const replacement = { ...stub('files'), name: 'replaced' }
    registerAlignmentSource(replacement)
    expect(alignmentSource('files')?.name).toBe('replaced')
    expect(alignmentSources().filter((s) => s.id === 'files')).toHaveLength(1)
  })

  it('offers only the sources that accept the request', () => {
    registerAlignmentSource(stub('always'))
    registerAlignmentSource(stub('never', () => false))
    const ids = sourcesFor(request([{ name: 'a', sequence: 'ACGT' }])).map((s) => s.id)
    expect(ids).toContain('always')
    expect(ids).not.toContain('never')
  })
})

describe('the Nextclade source', () => {
  const source = nextcladeAlignmentSource()

  it('is registered under a stable id and relaxes the seed-cover default', () => {
    expect(source.id).toBe(NEXTCLADE_SOURCE_ID)
    // Nextclade's own default of 0.33 is set for variation within a lineage
    // and rejects most of a genus; see nextclade-align/README.md.
    expect(DEFAULT_MIN_SEED_COVER).toBeLessThan(0.33)
  })

  it('declines a request with nothing to align, or no reference', () => {
    expect(source.accepts?.(request([]))).toBe(false)
    expect(source.accepts?.(request([{ name: 'a', sequence: 'ACGT' }], ''))).toBe(false)
    expect(source.accepts?.(request([{ name: 'a', sequence: 'ACGT' }]))).toBe(true)
  })

  it('writes FASTA the aligner can read', () => {
    expect(toFasta([{ name: 'a', sequence: 'ACGT' }, { name: 'b', sequence: 'TTTT' }])).toBe('>a\nACGT\n>b\nTTTT\n')
    expect(toFasta([])).toBe('')
  })

  it('anchors the result on the region, with the reference as row 0', () => {
    const result = alignmentFromOutput(
      { names: ['ref', 'a'], rows: ['ACGTACGTAC', 'ACGT--GTAC'], rejected: [], warnings: [] },
      request([{ name: 'a', sequence: 'ACGTGTAC' }]),
      { description: 'test', key: 'k' },
    )
    expect(result.alignment.names).toEqual(['ref', 'a'])
    expect(result.reference.row).toBe('ACGTACGTAC')
    expect(result.reference.refName).toBe('chr1')
    // the region is 0-based half-open; a reference mapping is 1-based
    expect(result.reference.start).toBe(101)
    expect(result.reference.reverse).toBe(false)
    expect(result.provenance.sourceId).toBe(NEXTCLADE_SOURCE_ID)
  })

  it('carries rejections and warnings through rather than dropping them', () => {
    const result = alignmentFromOutput(
      {
        names: ['ref'],
        rows: ['ACGTACGTAC'],
        rejected: [{ name: 'far', reason: 'seed alignment covers 0.5%' }],
        warnings: [{ name: 'near', reason: 'band boundary reached' }],
      },
      request([{ name: 'far', sequence: 'TTTT' }]),
      { description: 'test', key: 'k' },
    )
    expect(result.rejected).toEqual([{ name: 'far', reason: 'seed alignment covers 0.5%' }])
    expect(result.warnings).toEqual([{ name: 'near', reason: 'band boundary reached' }])
  })
})
