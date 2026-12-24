import { describe, expect, it } from 'vitest'

import { parseAlignment, referencePositions, toStockholm } from '../src/core/alignment'
import { parseRowName } from '../src/core/annotations'
import { MAF_COLUMN_LIMIT, mafAlignment, mafTracks, treeFitsRows } from '../src/XrateAnalysisView/mafAlignment'

// A session holding one whole-genome alignment track, as
// jbrowse-plugin-mafviewer configures one, and an assembly to read the
// reference from. The RPC methods answer the way that plugin's do:
// MafGetSequences returns one aligned row per species and leaves the
// reference out, since it belongs to the assembly.
function session(options: {
  samples?: unknown
  rows?: string[]
  reference?: string
  nhLocation?: unknown
  calls?: { method: string; args: Record<string, unknown> }[]
} = {}) {
  const rows = options.rows ?? ['ACGTACGTAC', 'ACG-ACGTAT', 'ACGTACCTAC']
  return {
    tracks: [
      {
        trackId: 'hg38.100way',
        type: 'MafTrack',
        name: '100-way alignment',
        adapter: {
          type: 'BigMafAdapter',
          samples: options.samples ?? ['panTro4', 'mm10', 'rn5'],
          ...(options.nhLocation === undefined ? {} : { nhLocation: options.nhLocation }),
        },
      },
      { trackId: 'genes', type: 'FeatureTrack', name: 'Genes', adapter: { type: 'Gff3TabixAdapter' } },
    ],
    assemblyManager: {
      get: (name: string) =>
        name === 'hg38' ? { configuration: { sequence: { adapter: { type: 'BgzipFastaAdapter' } } } } : undefined,
    },
    rpcManager: {
      call: (_sessionId: string, method: string, args: Record<string, unknown>) => {
        options.calls?.push({ method, args })
        if (method === 'MafGetSequences') return Promise.resolve(rows)
        if (method === 'MafGetSamples') return Promise.resolve(['panTro4', 'mm10', 'rn5'])
        if (method === 'CoreGetSequence') return Promise.resolve(options.reference ?? 'ACGTACGTAC')
        return Promise.reject(new Error(`no such method ${method}`))
      },
    },
  }
}

const region = { refName: 'chr1', start: 1000, end: 1010 }

describe('alignments from a whole-genome alignment track', () => {
  it('offers the alignment tracks of the session and no others', () => {
    expect(mafTracks(session())).toEqual([{ trackId: 'hg38.100way', name: '100-way alignment' }])
    expect(mafTracks({ tracks: [] })).toEqual([])
    // mafviewer need not be installed: without its tracks there is nothing to offer
    expect(mafTracks({ tracks: [{ trackId: 'genes', adapter: { type: 'Gff3TabixAdapter' } }] })).toEqual([])
  })

  it('puts the reference first and the species after it', async () => {
    const { alignment, referenceRow, note } = await mafAlignment(session(), 'hg38.100way', region, 'hg38')
    // the row name carries the coordinates, so the view reads the reference
    // position off it as it does for a file
    expect(referenceRow).toBe('chr1/1001-1010')
    expect(alignment.names).toEqual(['chr1/1001-1010', 'panTro4', 'mm10', 'rn5'])
    expect(alignment.rows).toEqual(['ACGTACGTAC', 'ACGTACGTAC', 'ACG-ACGTAT', 'ACGTACCTAC'])
    expect(note).toMatch(/4 rows, 10 columns from 100-way alignment/)
  })

  it('asks for every residue, in the reference\u2019s own columns', async () => {
    const calls: { method: string; args: Record<string, unknown> }[] = []
    await mafAlignment(session({ calls }), 'hg38.100way', region, 'hg38')
    const sequences = calls.find((c) => c.method === 'MafGetSequences')!
    // a dot for a residue that matches the reference would be read as a gap,
    // and a column that is not a reference base has no genome position
    expect(sequences.args.showAllLetters).toBe(true)
    expect(sequences.args.includeInsertions).toBe(false)
    expect(sequences.args.regions).toEqual([{ ...region, assemblyName: 'hg38' }])
    // configurations go over RPC as data, not as nodes of the session's tree
    expect(sequences.args.adapterConfig).toMatchObject({ type: 'BigMafAdapter' })
    expect(calls.find((c) => c.method === 'CoreGetSequence')!.args.adapterConfig).toEqual({ type: 'BgzipFastaAdapter' })
    // the samples are configured, so there is no need to ask for them
    expect(calls.some((c) => c.method === 'MafGetSamples')).toBe(false)
  })

  it('asks the track for its species when none are configured', async () => {
    const calls: { method: string; args: Record<string, unknown> }[] = []
    const { alignment } = await mafAlignment(session({ samples: [], calls }), 'hg38.100way', region, 'hg38')
    expect(calls.some((c) => c.method === 'MafGetSamples')).toBe(true)
    expect(alignment.names.slice(1)).toEqual(['panTro4', 'mm10', 'rn5'])
  })

  it('takes the label of a species that has one', async () => {
    const samples = [{ id: 'panTro4', label: 'chimp' }, { id: 'mm10', label: 'mouse' }, { id: 'rn5' }]
    const { alignment } = await mafAlignment(session({ samples }), 'hg38.100way', region, 'hg38')
    expect(alignment.names.slice(1)).toEqual(['chimp', 'mouse', 'rn5'])
  })

  it('makes every name one Stockholm can carry, and keeps them distinct', async () => {
    const samples = [{ id: 'a', label: 'Pan troglodytes' }, { id: 'b', label: 'Pan troglodytes' }, { id: 'c', label: 'mm10/1-99' }]
    const { alignment } = await mafAlignment(session({ samples }), 'hg38.100way', region, 'hg38')
    // a name with a space in it would be two fields of a Stockholm line, and a
    // name shaped like coordinates would be read as a reference position
    expect(alignment.names.slice(1)).toEqual(['Pan_troglodytes', 'Pan_troglodytes_2', 'mm10/1-99_'])
  })

  it('leaves out a species that is not aligned in the region', async () => {
    const { alignment, note } = await mafAlignment(
      session({ rows: ['ACGTACGTAC', '----------', 'ACGTACCTAC'] }),
      'hg38.100way',
      region,
      'hg38',
    )
    // an all-gap row tells the analyses nothing and leaves the tree a branch
    // it cannot place
    expect(alignment.names).toEqual(['chr1/1001-1010', 'panTro4', 'rn5'])
    expect(note).toMatch(/not in this region: mm10/)
  })

  it('squares off a reference that runs out at the end of a contig', async () => {
    const { alignment } = await mafAlignment(session({ reference: 'ACGTAC' }), 'hg38.100way', region, 'hg38')
    expect(alignment.rows.map((row) => row.length)).toEqual([10, 10, 10, 10])
    expect(alignment.rows[0]).toBe('ACGTAC----')
  })

  it('estimates a tree when the track has none', async () => {
    const { alignment, note } = await mafAlignment(session(), 'hg38.100way', region, 'hg38')
    expect(alignment.tree).toBeUndefined()
    expect(note).toMatch(/no tree on the track, so one is estimated/)
  })

  it('does not take the placeholder the adapter is configured with for a tree', async () => {
    // BigMafAdapter's nhLocation defaults to /path/to/my.nh, which is not a file
    const placeholder = session({ nhLocation: { uri: '/path/to/my.nh', locationType: 'UriLocation' } })
    const { alignment, note } = await mafAlignment(placeholder, 'hg38.100way', region, 'hg38')
    expect(alignment.tree).toBeUndefined()
    expect(note).toMatch(/no tree on the track/)
  })

  it('uses the track\u2019s tree only when its leaves are the rows that are here', () => {
    const rows = ['chr1/1001-1010', 'panTro4', 'mm10', 'rn5']
    expect(treeFitsRows('(panTro4:0.1,(mm10:0.1,rn5:0.1):0.2);', rows)).toBe(true)
    // the tree of the whole alignment names species this region has not got
    expect(treeFitsRows('(panTro4:0.1,(mm10:0.1,(rn5:0.1,hg19:0.1):0.1):0.2);', rows)).toBe(false)
    expect(treeFitsRows('(panTro4:0.1,mm10:0.1);', rows)).toBe(false)
    // the reference is the first row and is not a leaf of the track's tree
    expect(treeFitsRows('(panTro4:0.1,(mm10:0.1,rn5:0.1):0.2);', ['chr1/1-10', 'panTro4', 'mm10'])).toBe(false)
  })

  it('gives every column a genome position, through the text the view holds', async () => {
    const { alignment, referenceRow } = await mafAlignment(session(), 'hg38.100way', region, 'hg38')
    // the view keeps the alignment as Stockholm and reads it back, as it does
    // for one that came from a file
    const reread = parseAlignment(toStockholm(alignment))!
    expect(reread.names).toEqual(alignment.names)
    expect(reread.rows).toEqual(alignment.rows)
    // the row name is where the reference position comes from, and because the
    // insertions are left out every column is one base of the reference
    const coordinates = parseRowName(referenceRow)!
    expect(coordinates).toEqual({ refName: 'chr1', start: 1001, reverse: false })
    const positions = referencePositions(reread, { row: referenceRow, ...coordinates })
    expect([...positions]).toEqual([1000, 1001, 1002, 1003, 1004, 1005, 1006, 1007, 1008, 1009])
  })

  it('says what it cannot do', async () => {
    await expect(mafAlignment(session(), 'nowhere', region, 'hg38')).rejects.toThrow(/no track "nowhere"/)
    await expect(mafAlignment(session(), 'genes', region, 'hg38')).rejects.toThrow(/not a whole-genome alignment track/)
    await expect(mafAlignment(session(), 'hg38.100way', { ...region, end: 1000 }, 'hg38')).rejects.toThrow(/no columns/)
    await expect(
      mafAlignment(session(), 'hg38.100way', { ...region, end: region.start + MAF_COLUMN_LIMIT + 1 }, 'hg38'),
    ).rejects.toThrow(new RegExp(`take ${MAF_COLUMN_LIMIT} or fewer`))
    // an assembly the session does not hold has no sequence to anchor on
    await expect(mafAlignment(session(), 'hg38.100way', region, 'mm10')).rejects.toThrow(/no sequence to anchor/)
    await expect(mafAlignment(session({ reference: '' }), 'hg38.100way', region, 'hg38')).rejects.toThrow(/returned no sequence/)
    // a track that answers a different number of rows than it has species
    // cannot be paired up with them
    await expect(mafAlignment(session({ rows: ['ACGT'] }), 'hg38.100way', region, 'hg38')).rejects.toThrow(/1 rows for 3 species/)
    await expect(
      mafAlignment(session({ rows: ['----------', '----------', '----------'] }), 'hg38.100way', region, 'hg38'),
    ).rejects.toThrow(/no species .* is aligned in that region/)
  })
})
