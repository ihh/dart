// Restricting a run to part of the genome: the columns a region covers, the
// alignment cut down to them, and the menu items that choose one.
import { describe, expect, it } from 'vitest'

import { parseAlignment, regionColumns, restrictToRegion } from '../src/core/alignment'
import { DEFAULT_COLUMN_LIMIT, columnLimitProblems, superlinearCost } from '../src/analyses/training'
import { featureRegion, regionMenuItems, rubberBandRegion } from '../src/menus'

// row c runs 10..17 along the genome with a gap at column 2; row a is the
// same alignment read on the other strand, 19 down to 12
const stockholm = `# STOCKHOLM 1.0
#=GF NH ((a:0.1,b:0.2):0.1,c:0.3);
a  ACGU-ACGU
b  ACGUUACGU
c  AC-UUACGU
//
`
const forward = { row: 'c', refName: 'chr', start: 11, reverse: false }
const reverse = { row: 'a', refName: 'chr', start: 20, reverse: true }

describe('the columns a region covers', () => {
  const alignment = parseAlignment(stockholm)

  it('takes the columns whose reference residue is in the region', () => {
    // positions 12..14 are columns 3, 4, 5
    expect(regionColumns(alignment, forward, { refName: 'chr', start: 12, end: 15 })).toEqual({ start: 3, end: 6 })
  })

  it('includes a gap column that lies between two residues of the region', () => {
    // positions 10..12 are columns 0, 1 and 3, so column 2 (a gap) is inside
    expect(regionColumns(alignment, forward, { refName: 'chr', start: 10, end: 13 })).toEqual({ start: 0, end: 4 })
  })

  it('reads a row on the reverse strand, where positions decrease', () => {
    // positions 16..19 are columns 0..3 of row a
    expect(regionColumns(alignment, reverse, { refName: 'chr', start: 16, end: 20 })).toEqual({ start: 0, end: 4 })
  })

  it('gives nothing for another sequence, or for a region with no residue', () => {
    expect(regionColumns(alignment, forward, { refName: 'chr2', start: 10, end: 20 })).toBeUndefined()
    expect(regionColumns(alignment, forward, { refName: 'chr', start: 100, end: 200 })).toBeUndefined()
    expect(regionColumns(alignment, forward, { refName: 'chr', start: 12, end: 12 })).toBeUndefined()
  })
})

describe('cutting the alignment down to a region', () => {
  const alignment = parseAlignment(stockholm)

  it('keeps those columns and moves the reference start to the first of them', () => {
    const cut = restrictToRegion({ alignment, reference: forward }, { refName: 'chr', start: 12, end: 15 })
    expect(cut.alignment.rows).toEqual(['U-A', 'UUA', 'UUA'])
    // the slice's first reference residue is at position 12, so start is 13
    expect(cut.reference.start).toBe(13)
    expect(cut.reference.row).toBe('c')
  })

  it('places the start at the highest position when the row runs backwards', () => {
    const cut = restrictToRegion({ alignment, reference: reverse }, { refName: 'chr', start: 16, end: 20 })
    expect(cut.alignment.rows[0]).toBe('ACGU')
    // row a's first residue in the slice is at position 19
    expect(cut.reference.start).toBe(20)
    expect(cut.reference.reverse).toBe(true)
  })

  it('maps the cut alignment back to the same genome positions', async () => {
    const { referencePositions } = await import('../src/core/alignment')
    const region = { refName: 'chr', start: 12, end: 15 }
    const cut = restrictToRegion({ alignment, reference: forward }, region)
    const whole = referencePositions(alignment, forward)
    const part = referencePositions(cut.alignment, cut.reference)
    const range = regionColumns(alignment, forward, region)!
    expect([...part]).toEqual([...whole].slice(range.start, range.end))
  })

  it('says so when the region holds no reference residue', () => {
    expect(() => restrictToRegion({ alignment, reference: forward }, { refName: 'chr2', start: 1, end: 9 })).toThrow(
      /holds no residue of the reference row c/,
    )
  })
})

describe('which grammars cost more than linear to train', () => {
  // S -> a S~ a*: emits a terminal at each end, so the DP is over subsequences
  const paired = `(grammar (name p) (nonterminal (name S))
 (transform (from (S)) (to (a S~ a*)))
 (transform (from (S)) (to ()))
 (chain (update-policy parametric) (terminal (a)) (state (a)))
 (chain (update-policy parametric) (terminal (a a*)) (state (a a*))))`
  // S -> S S: continues as two nonterminals, so the DP sums over a split point
  const bifurcating = `(grammar (name b) (nonterminal (name S))
 (transform (from (S)) (to (S S)))
 (transform (from (S)) (to (a S)))
 (transform (from (S)) (to ()))
 (chain (update-policy parametric) (terminal (a)) (state (a))))`
  // one terminal per rule, no bifurcation: linear, whatever its length
  const regular = `(grammar (name q) (nonterminal (name S))
 (transform (from (S)) (to (a S)))
 (transform (from (S)) (to ()))
 (chain (update-policy parametric) (terminal (a)) (state (a))))`

  it('tells the quadratic cost from the cubic one, and names the rule shape', () => {
    expect(superlinearCost(paired)).toEqual({
      why: 'a rule that emits a terminal at each end',
      cost: 'quadratic in the alignment’s length, in time and in memory',
    })
    expect(superlinearCost(bifurcating)).toEqual({
      why: 'a rule that continues as two nonterminals',
      cost: 'cubic in the alignment’s length, and quadratic in memory',
    })
  })

  it('leaves a grammar whose cost is linear in length alone', () => {
    expect(superlinearCost(regular)).toBeUndefined()
    expect(columnLimitProblems(regular, 1000000, DEFAULT_COLUMN_LIMIT)).toEqual([])
  })

  it('refuses a superlinear grammar past the limit, naming the limit', () => {
    const problems = columnLimitProblems(paired, DEFAULT_COLUMN_LIMIT + 1, DEFAULT_COLUMN_LIMIT)
    expect(problems).toHaveLength(1)
    expect(problems[0]).toMatch(/quadratic in the alignment/)
    expect(problems[0]).toMatch(new RegExp(`at most ${DEFAULT_COLUMN_LIMIT} columns`))
    expect(problems[0]).toMatch(/cannot be split into windows/)
    expect(columnLimitProblems(bifurcating, 501, 500)[0]).toMatch(/cubic in the alignment/)
  })

  it('accepts one at the limit, and honours a limit of its own', () => {
    expect(columnLimitProblems(paired, DEFAULT_COLUMN_LIMIT, DEFAULT_COLUMN_LIMIT)).toEqual([])
    expect(columnLimitProblems(paired, 5000, 10000)).toEqual([])
    expect(columnLimitProblems(paired, 5000, 4999)).toHaveLength(1)
  })

  it('takes 0 as no limit at all', () => {
    expect(columnLimitProblems(paired, 10 ** 9, 0)).toEqual([])
    expect(columnLimitProblems(bifurcating, 10 ** 9, 0)).toEqual([])
  })

  it('leaves a grammar it cannot read to xrate', () => {
    expect(superlinearCost('(this is not a grammar')).toBeUndefined()
    expect(columnLimitProblems('(this is not a grammar', 100000, 500)).toEqual([])
  })
})

describe('choosing a region from the genome view', () => {
  it('reads the selection with the view’s own getSelectedRegions when it has one', () => {
    const asked: unknown[] = []
    const self = {
      leftOffset: { refName: 'chr', coord: 100 },
      rightOffset: { refName: 'chr', coord: 200 },
      getSelectedRegions: (left?: unknown, right?: unknown) => {
        asked.push(left, right)
        return [{ refName: 'chr', start: 99, end: 200 }]
      },
      rubberBandMenuItems: () => [],
    }
    expect(rubberBandRegion(self)).toEqual({ refName: 'chr', start: 99, end: 200 })
    expect(asked).toEqual([self.leftOffset, self.rightOffset])
  })

  it('takes the first region of a selection that spans several', () => {
    // an analysis runs on one stretch of one sequence
    const self = {
      leftOffset: { refName: 'chr', coord: 100 },
      rightOffset: { refName: 'chr2', coord: 50 },
      getSelectedRegions: () => [
        { refName: 'chr', start: 99, end: 400 },
        { refName: 'chr2', start: 0, end: 50 },
      ],
      rubberBandMenuItems: () => [],
    }
    expect(rubberBandRegion(self)).toEqual({ refName: 'chr', start: 99, end: 400 })
  })

  it('gives nothing when the view reports no region, or only empty ones', () => {
    const base = { leftOffset: { refName: 'chr', coord: 1 }, rightOffset: { refName: 'chr', coord: 9 }, rubberBandMenuItems: () => [] }
    expect(rubberBandRegion({ ...base, getSelectedRegions: () => [] })).toBeUndefined()
    expect(rubberBandRegion({ ...base, getSelectedRegions: () => [{ refName: 'chr', start: 5, end: 5 }] })).toBeUndefined()
  })

  it('falls back to the offsets on a view without getSelectedRegions', () => {
    const self = {
      leftOffset: { refName: 'chr', coord: 100 },
      rightOffset: { refName: 'chr', coord: 200 },
      rubberBandMenuItems: () => [],
    }
    expect(rubberBandRegion(self)).toEqual({ refName: 'chr', start: 99, end: 200 })
  })

  it('reads a selection dragged leftwards the same way', () => {
    const self = {
      leftOffset: { refName: 'chr', coord: 200 },
      rightOffset: { refName: 'chr', coord: 100 },
      rubberBandMenuItems: () => [],
    }
    expect(rubberBandRegion(self)).toEqual({ refName: 'chr', start: 99, end: 200 })
  })

  it('gives nothing for an incomplete selection, or one spanning two sequences', () => {
    const items = () => []
    expect(rubberBandRegion({ rubberBandMenuItems: items })).toBeUndefined()
    expect(
      rubberBandRegion({ leftOffset: { refName: 'chr', coord: 1 }, rightOffset: { refName: 'chr2', coord: 9 }, rubberBandMenuItems: items }),
    ).toBeUndefined()
    expect(
      rubberBandRegion({ leftOffset: { refName: 'chr', coord: 5 }, rightOffset: { refName: 'chr', coord: 5 }, rubberBandMenuItems: items }),
    ).toBeUndefined()
  })

  it('reads a feature as the region it covers', () => {
    const feature = (fields: Record<string, unknown>) => ({ get: (name: string) => fields[name] })
    expect(featureRegion(feature({ refName: 'chr', start: 10, end: 90 }))).toEqual({ refName: 'chr', start: 10, end: 90 })
    expect(featureRegion()).toBeUndefined()
    expect(featureRegion(feature({ refName: 'chr', start: 10 }))).toBeUndefined()
    expect(featureRegion(feature({ refName: 'chr', start: 10, end: 10 }))).toBeUndefined()
  })
})

describe('what a region offers', () => {
  const region = { refName: 'chr', start: 10, end: 90 }

  it('opens a view per analysis, restricted to the region', () => {
    const added: { type: string; snapshot: Record<string, unknown> }[] = []
    const session = {
      views: [],
      addView: (type: string, snapshot: Record<string, unknown>) => added.push({ type, snapshot }),
    } as never
    const items = regionMenuItems(session, () => region)
    expect(items).toHaveLength(1)
    const sub = (items[0] as { subMenu: { label: string; onClick: () => void }[] }).subMenu
    expect(sub.length).toBeGreaterThan(1)
    sub[0]!.onClick()
    expect(added).toEqual([
      {
        type: 'XrateAnalysisView',
        snapshot: { analysisId: 'conservation', refName: 'chr', regionRefName: 'chr', regionStart: 10, regionEnd: 90 },
      },
    ])
  })

  it('also offers the analysis views that are already open', () => {
    const set: (typeof region | undefined)[] = []
    const session = {
      views: [
        { id: 'v1', type: 'XrateAnalysisView', analysisId: 'conservation', setRegion: (r?: typeof region) => set.push(r) },
        { id: 'v2', type: 'LinearGenomeView' },
      ],
      addView: () => undefined,
    } as never
    const sub = (regionMenuItems(session, () => region)[0] as { subMenu: { label?: string; onClick?: () => void }[] }).subMenu
    const reuse = sub.filter((item) => item.label?.startsWith('Use this region in'))
    expect(reuse.map((item) => item.label)).toEqual(['Use this region in Conserved and accelerated regions'])
    reuse[0]!.onClick!()
    expect(set).toEqual([region])
  })

  it('does nothing when the region has gone', () => {
    const session = { views: [], addView: () => expect.fail('should not open a view') } as never
    const sub = (regionMenuItems(session, () => undefined)[0] as { subMenu: { onClick: () => void }[] }).subMenu
    expect(() => sub[0]!.onClick()).not.toThrow()
  })
})
