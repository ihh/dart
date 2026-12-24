// Interoperation with react-msaview: results onto an MSA view as column
// tracks, and an MSA view's alignment and tree back into an analysis.
import { describe, expect, it } from 'vitest'

import { MOST_ARCS, columnTracks, withoutQueryRow } from '../src/msa/columnTracks'
import {
  alignmentMismatch,
  canLaunchMsaView,
  launchMsaView,
  msaViewAlignment,
  msaViewReference,
  msaViews,
  sendColumnTracks,
  viewLabel,
} from '../src/msa/msaView'
import { basePairsTrack, valuesTrack } from '../src/core/results'
import { findAnalysis } from '../src/analyses'
import { runAnalysis } from '../src/core/analysis'
import { recordingExecutor, xrateRunner } from './simulate'

import type { Alignment, Reference } from '../src/core/alignment'
import type { AnalysisResult, ResultTrack } from '../src/core/results'
import type { MsaColumnTrack } from '../src/msa/columnTracks'
import type { MsaViewModel } from '../src/msa/msaView'

// the reference row has a gap at column 3 (0-based 2), so that column is on
// the alignment but nowhere on the genome
const gappy: Alignment = {
  names: ['ref', 'a', 'b'],
  rows: ['AC-GT', 'ACTGT', 'ACTGA'],
}
const reference: Reference = { row: 'ref', refName: 'chr1', start: 101, reverse: false }

const result = (tracks: ResultTrack[]): AnalysisResult => ({ tracks, summary: [], commands: [], files: {} })

const view = (over: Partial<MsaViewModel> = {}): MsaViewModel & { sent: MsaColumnTrack[][] } => {
  const sent: MsaColumnTrack[][] = []
  return {
    id: 'msa1',
    type: 'MsaView',
    rowSequences: [
      ['ref', 'AC-GT'],
      ['a', 'ACTGT'],
    ],
    treeNewick: '(ref:0.1,a:0.2);',
    setColumnTracks: (tracks) => sent.push(tracks),
    sent,
    ...over,
  }
}

describe('results as column tracks', () => {
  it('keeps the value of a column the reference has a gap in', () => {
    const perColumn = [0.1, 0.2, 0.3, 0.4, 0.5]
    const track = valuesTrack(gappy, reference, perColumn, { id: 'rate', name: 'Rate' })
    const { tracks } = columnTracks(result([track]))

    // the genome track has one value per genome position, and the gapped
    // column contributed none, so 0.3 is not in it
    expect(track.kind).toBe('values')
    if (track.kind !== 'values') throw new Error('expected a values track')
    expect(track.values).toEqual([0.1, 0.2, 0.4, 0.5])

    // the column track has one value per column, that column included
    expect(tracks).toHaveLength(1)
    expect(tracks[0]).toEqual({ id: 'rate', name: 'Rate', mark: 'bar', values: [0.1, 0.2, 0.3, 0.4, 0.5] })
  })

  it('agrees with the genome track wherever both have a value', () => {
    const perColumn = [0.1, 0.2, 0.3, 0.4, 0.5]
    const track = valuesTrack(gappy, reference, perColumn, { id: 'rate', name: 'Rate' })
    if (track.kind !== 'values') throw new Error('expected a values track')
    const { tracks } = columnTracks(result([track]))
    const columnValues = tracks[0]!.values!
    // column c (0-based) is genome position start-1+offset; the two readings
    // of the same result must not drift against each other
    let offset = 0
    for (let c = 0; c < gappy.rows[0]!.length; c++) {
      if (gappy.rows[0]![c] === '-') continue
      expect(track.values[reference.start - 1 + offset - track.start]).toBe(columnValues[c])
      offset++
    }
  })

  it('writes base pairs as arcs between 1-based columns', () => {
    const track = basePairsTrack(gappy, reference, [{ i: 0, j: 4, probability: 0.9 }, { i: 1, j: 3 }], {
      id: 'pairs',
      name: 'Base pairs',
      show: 'arcs',
    })
    const { tracks } = columnTracks(result([track]))
    expect(tracks[0]).toEqual({
      id: 'pairs',
      name: 'Base pairs',
      mark: 'link',
      arcs: [
        { start: 1, end: 5, value: 0.9 },
        { start: 2, end: 4 },
      ],
    })
  })

  it('keeps a pair whose column the reference has a gap in', () => {
    // column 3 is a gap in the reference, so the genome track drops this pair
    // and the alignment's own view keeps it
    const track = basePairsTrack(gappy, reference, [{ i: 2, j: 4 }], { id: 'pairs', name: 'Base pairs', show: 'arcs' })
    if (track.kind !== 'basePairs') throw new Error('expected a basePairs track')
    expect(track.pairs).toEqual([])
    expect(columnTracks(result([track])).tracks[0]!.arcs).toEqual([{ start: 3, end: 5 }])
  })

  it('writes features in the columns they were found in', () => {
    const track: ResultTrack = {
      id: 'regions',
      name: 'Structured regions',
      kind: 'features',
      features: [
        { uniqueId: 'r1', refName: 'chr1', start: 100, end: 104, name: 'stem', type: 'structured_region', score: 0.8, firstColumn: 1, lastColumn: 5 },
        // a feature from somewhere other than the alignment cannot be placed
        { uniqueId: 'r2', refName: 'chr1', start: 200, end: 210, name: 'elsewhere' },
      ],
    }
    const { tracks } = columnTracks(result([track]))
    expect(tracks[0]).toEqual({
      id: 'regions',
      name: 'Structured regions',
      mark: 'features',
      features: [{ start: 1, end: 5, name: 'stem', type: 'structured_region', score: 0.8 }],
    })
  })

  it('reports a track it cannot draw rather than dropping it quietly', () => {
    const { tracks, notices } = columnTracks(result([{ id: 'empty', name: 'Nothing', kind: 'features', features: [] }]))
    expect(tracks).toEqual([])
    expect(notices).toEqual(['Nothing has nothing to draw on the alignment'])
  })

  it('caps a probability track at the strongest arcs, and says so', () => {
    const many = Array.from({ length: MOST_ARCS + 10 }, (_, n) => ({ i: n, j: n + 2, probability: n / (MOST_ARCS + 10) }))
    const track = basePairsTrack({ names: ['ref'], rows: ['A'.repeat(MOST_ARCS + 20)] }, { ...reference, row: 'ref' }, many, {
      id: 'dots',
      name: 'Pair probabilities',
      show: 'probabilities',
    })
    const { tracks, notices } = columnTracks(result([track]))
    expect(tracks[0]!.arcs).toHaveLength(MOST_ARCS)
    // the weakest ten are the ones left out, and the arcs stay in column order
    expect(tracks[0]!.arcs!.every((arc, n, all) => n === 0 || all[n - 1]!.start <= arc.start)).toBe(true)
    expect(tracks[0]!.arcs![0]!.start).toBe(11)
    expect(notices).toEqual([`Pair probabilities: the ${MOST_ARCS} strongest of ${MOST_ARCS + 10} base pairs, which is as many arcs as the viewer draws`])
  })

  it('opts a track out of the query row, so its coordinates stay columns', () => {
    // a spec's query row is the row of every column track that names none,
    // which would read the column numbers as residues of that row
    expect(withoutQueryRow([{ id: 'rate', name: 'Rate', mark: 'bar', values: [1] }])).toEqual([
      { id: 'rate', name: 'Rate', mark: 'bar', values: [1], row: null },
    ])
  })
})

describe('an MSA view as an alignment source', () => {
  it('takes the rows it displays and the tree it draws', () => {
    expect(msaViewAlignment(view())).toEqual({
      names: ['ref', 'a'],
      rows: ['AC-GT', 'ACTGT'],
      tree: '(ref:0.1,a:0.2);',
    })
  })

  it('leaves out a tree that is not one', () => {
    expect(msaViewAlignment(view({ treeNewick: '' })).tree).toBeUndefined()
  })

  it('refuses rows that are not all the same length', () => {
    expect(() => msaViewAlignment(view({ rowSequences: [['ref', 'ACGT'], ['a', 'ACG']] }))).toThrow(/not all the same length/)
    expect(() => msaViewAlignment(view({ rowSequences: [] }))).toThrow(/no alignment loaded/)
  })

  it('finds a reference row by its coordinates, and none without one', () => {
    expect(msaViewReference({ names: ['hs', 'chr7/5001-5100'], rows: ['A', 'A'] })).toEqual({
      row: 'chr7/5001-5100',
      refName: 'chr7',
      start: 5001,
      reverse: false,
    })
    expect(msaViewReference({ names: ['hs', 'mm'], rows: ['A', 'A'] })).toBeUndefined()
  })

  it('lists the session\u2019s MSA views and nothing else', () => {
    const open = msaViews({ views: [{ type: 'LinearGenomeView' }, view(), { type: 'MsaView' }] })
    expect(open).toHaveLength(1)
    expect(viewLabel(open[0]!, 0)).toBe('MSA view 1')
    expect(viewLabel({ ...view(), displayName: 'Globins' }, 3)).toBe('Globins')
  })
})

describe('sending the tracks', () => {
  it('puts them on a view that is already open', () => {
    const target = view()
    sendColumnTracks(target, [{ id: 'rate', name: 'Rate', mark: 'bar', values: [1, 2] }])
    expect(target.sent).toHaveLength(1)
    expect(target.sent[0]![0]!.id).toBe('rate')
  })

  it('refuses a view that is showing a different alignment', () => {
    const target = view()
    // the same rows and the same width, so these results belong here
    expect(alignmentMismatch(target, gappy)).toBeUndefined()
    expect(alignmentMismatch(view({ rowSequences: [['ref', 'ACGTAC']] }), gappy)).toMatch(/6 columns and the analysis ran on 5/)
    expect(alignmentMismatch(view({ rowSequences: [['other', 'ACGTA']] }), gappy)).toMatch(/none of the rows/)
    expect(alignmentMismatch(view({ rowSequences: [] }), gappy)).toMatch(/no alignment loaded/)
    expect(() => sendColumnTracks(view({ rowSequences: [['ref', 'ACGTAC']] }), [], gappy)).toThrow(/would not line up/)
    // and with no alignment to check against, the view is taken as it is
    expect(() => sendColumnTracks(view({ rowSequences: [['ref', 'ACGTAC']] }), [])).not.toThrow()
  })

  it('launches a new view through the extension point', async () => {
    const calls: { name: string; args: Record<string, unknown> }[] = []
    const pluginManager = {
      extensionPointCallbackCount: () => 1,
      evaluateAsyncExtensionPoint: async (name: string, args: unknown) => {
        calls.push({ name, args: args as Record<string, unknown> })
        return args
      },
    }
    expect(canLaunchMsaView(pluginManager)).toBe(true)
    await launchMsaView(pluginManager, { id: 'session' }, {
      msa: '# STOCKHOLM 1.0\nref AC-GT\n//\n',
      tree: '(ref:0.1,a:0.2);',
      query: 'ref',
      tracks: [{ id: 'rate', name: 'Rate', mark: 'bar', values: [1] }],
      name: 'Rates on the alignment',
    })
    expect(calls).toHaveLength(1)
    expect(calls[0]!.name).toBe('LaunchView-MsaView')
    const args = calls[0]!.args
    expect(args.query).toBe('ref')
    expect(args.tree).toBe('(ref:0.1,a:0.2);')
    expect(args.displayName).toBe('Rates on the alignment')
    // the query row is named, so every track says it is about columns
    expect(args.columnTracks).toEqual([{ id: 'rate', name: 'Rate', mark: 'bar', values: [1], row: null }])
  })

  it('says what to install when no plugin provides an MSA view', async () => {
    const pluginManager = {
      extensionPointCallbackCount: () => 0,
      evaluateAsyncExtensionPoint: async () => undefined,
    }
    expect(canLaunchMsaView(pluginManager)).toBe(false)
    await expect(
      launchMsaView(pluginManager, {}, { msa: 'x', tracks: [{ id: 'a', name: 'A', mark: 'bar', values: [1] }] }),
    ).rejects.toThrow(/jbrowse-plugin-msaview/)
  })
})

describe('a real analysis\u2019s results', () => {
  it('convert to column tracks over the alignment it ran on', async () => {
    const runner = xrateRunner()
    const { run } = recordingExecutor(runner)
    const alignment: Alignment = {
      names: ['a', 'b', 'c', 'd'],
      rows: [
        'GGCUAGCCAUGCUAGCCAAAGGCUAGCAUGGCUAGCC',
        'GGCUAGCCAUGCUAGCCAAAGGCUAGCAUGGCUAGCC',
        'GGCUAGCCAUGCUAGCCAAAGGCUAGCAUGGCUAGCU',
        'GGCUAGCCAUGCUAGCCAAAGGCUAGCAUGGCUAGCC',
      ],
      tree: '((a:0.1,b:0.1):0.1,(c:0.1,d:0.1):0.1);',
    }
    const analysis = await findAnalysis('rna-structure').load()
    const output = await runAnalysis(
      analysis,
      { alignment, reference: { row: 'a', refName: 'chr1', start: 1, reverse: false } },
      {},
      { run },
    )
    const { tracks } = columnTracks(output)
    expect(tracks.length).toBeGreaterThan(0)
    // every track the viewer is given is one of the result's own
    const ids = new Set(output.tracks.map((t) => t.id))
    for (const track of tracks) {
      expect(ids.has(track.id)).toBe(true)
      const span = track.arcs ?? track.features ?? []
      for (const entry of span) {
        expect(entry.start).toBeGreaterThanOrEqual(1)
        expect(entry.end).toBeLessThanOrEqual(alignment.rows[0]!.length)
      }
      if (track.values) expect(track.values.length).toBeLessThanOrEqual(alignment.rows[0]!.length)
    }
  })
})
