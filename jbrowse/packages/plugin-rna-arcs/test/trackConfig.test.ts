import { describe, expect, it } from 'vitest'

import { basePairDisplay, withBasePairDisplay } from '../src/trackConfig'

describe('track configuration', () => {
  const track = { type: 'FeatureTrack', trackId: 't', adapter: { type: 'BasePairAdapter' } }
  const displaysOf = (snapshot: object) => (withBasePairDisplay(snapshot) as { displays: ReturnType<typeof basePairDisplay>[] }).displays

  it('opens a base-pair track as links between the centres of the paired bases', () => {
    const displays = displaysOf(track)
    expect(displays).toEqual([basePairDisplay()])
    expect(displays[0]!.marks[0]).toMatchObject({
      mark: { type: 'link', interpolate: 'nested', bandPosition: 0.5 },
      encoding: { x2: { refName: 'mate.refName', pos: 'mate.start' }, color: { field: 'score' } },
    })
  })

  it('fills the arcs in around what a mark display entry of the track names', () => {
    const own = { ...track, displays: [{ type: 'LinearMarkDisplay', displayId: 't-1', height: 300 }] }
    expect(displaysOf(own)).toEqual([{ ...basePairDisplay(), displayId: 't-1', height: 300 }])
    const marks = { ...track, displays: [{ type: 'LinearMarkDisplay', marks: [{ mark: 'point' }] }] }
    expect(displaysOf(marks)[0]!.marks).toEqual([{ mark: 'point' }])
  })

  it("leaves a setting the track's displayDefaults gives for JBrowse to fold in", () => {
    const { height: _height, ...rest } = basePairDisplay()
    expect(displaysOf({ ...track, displayDefaults: { height: 300 } })).toEqual([rest])
  })

  it("writes every arc setting where displayDefaults' type names another display", () => {
    // the height reaches LinearBasicDisplay alone, so it says nothing about
    // the arcs and the arcs keep their own
    const other = { ...track, displayDefaults: { type: 'LinearBasicDisplay', height: 300 } }
    expect(displaysOf(other)).toEqual([basePairDisplay()])
    const { height: _height, ...rest } = basePairDisplay()
    expect(displaysOf({ ...track, displayDefaults: { type: 'LinearMarkDisplay', height: 300 } })).toEqual([rest])
  })

  it('keeps the arcs tooltip where displayDefaults names another member of it', () => {
    // JBrowse merges a tooltip member by member, so the field still names the
    // pair in a box the track turned off and on again
    expect(displaysOf({ ...track, displayDefaults: { tooltip: { show: false } } })).toEqual([basePairDisplay()])
    // the field itself, whether spelled out or as the tooltip's shorthand
    const { tooltip: _tooltip, ...rest } = basePairDisplay()
    expect(displaysOf({ ...track, displayDefaults: { tooltip: { field: 'id' } } })).toEqual([rest])
    expect(displaysOf({ ...track, displayDefaults: { tooltip: 'id' } })).toEqual([rest])
  })

  it('leaves the display a track names of its own first, and puts the arcs after it', () => {
    // a track opens on its first display, so naming LinearBasicDisplay still
    // opens as boxes
    const own = { ...track, displays: [{ type: 'LinearBasicDisplay' }] }
    expect(displaysOf(own)).toEqual([{ type: 'LinearBasicDisplay' }, basePairDisplay()])
    const genes = { type: 'FeatureTrack', trackId: 'g', adapter: { type: 'Gff3Adapter' } }
    expect(withBasePairDisplay(genes)).toBe(genes)
  })
})
