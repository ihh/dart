// An analysis's results as react-msaview column tracks.
//
// The results reach the genome through the reference row, but xrate works in
// alignment columns, and so does an MSA viewer: a column the reference has a
// gap in has a result and no genome position. So the conversion reads the
// per-column data the tracks carry beside the mapped data, and writes column
// coordinates, which are 1-based and inclusive in a spec.

import type { AnalysisResult, ResultTrack } from '../core/results'

/** One span of a features track, in 1-based inclusive alignment columns. */
export interface MsaSpan {
  start: number
  end: number
  name?: string
  description?: string
  type?: string
  color?: string
  [key: string]: string | number | undefined
}

/** One arc of a link track, between 1-based alignment columns. */
export interface MsaArc {
  start: number
  end: number
  value?: number
  name?: string
  color?: string
}

/**
 * A column track in react-msaview's own spelling, which `setColumnTracks`
 * takes as it stands and a launch spec passes through unexpanded. `row` is
 * left out, so the coordinates are alignment columns; a launch spec that
 * names a `query` row must write `row: null` on each, since the row of a
 * track that names none is the spec's query.
 */
export interface MsaColumnTrack {
  id: string
  name: string
  mark: 'bar' | 'features' | 'link'
  values?: number[]
  features?: MsaSpan[]
  arcs?: MsaArc[]
  height?: number
}

/**
 * The most arcs a link track is given. A base-pair probability track holds
 * one entry per pair above its threshold, which is thousands of arcs over a
 * structured RNA, and the viewer draws every one of them each frame.
 */
export const MOST_ARCS = 2000

function spans(track: ResultTrack & { kind: 'features' }) {
  const result: MsaSpan[] = []
  for (const feature of track.features) {
    const { firstColumn, lastColumn } = feature
    // the columns a feature was built from; a feature made some other way
    // has no column span and cannot be placed on the alignment
    if (typeof firstColumn !== 'number' || typeof lastColumn !== 'number') continue
    const span: MsaSpan = { start: firstColumn, end: lastColumn }
    if (feature.name !== undefined) span.name = feature.name
    if (feature.type !== undefined) span.type = feature.type
    if (typeof feature.color === 'string') span.color = feature.color
    if (typeof feature.score === 'number') span.score = feature.score
    result.push(span)
  }
  return result
}

/**
 * One result track as a column track, or undefined where there is nothing to
 * draw on the alignment. Anything dropped is reported through `notices`.
 */
export function columnTrack(track: ResultTrack, notices: string[]): MsaColumnTrack | undefined {
  const base = { id: track.id, name: track.name }
  if (track.kind === 'features') {
    const features = spans(track)
    if (!features.length) return undefined
    return { ...base, mark: 'features', features }
  }
  if (track.kind === 'values') {
    if (!track.columnValues?.length) return undefined
    return { ...base, mark: 'bar', values: track.columnValues }
  }
  const pairs = track.columnPairs ?? []
  if (!pairs.length) return undefined
  let kept = pairs
  if (pairs.length > MOST_ARCS) {
    // the strongest pairs, so a capped track is the structure's backbone
    // rather than its first columns
    kept = [...pairs].sort((a, b) => (b[2] ?? 1) - (a[2] ?? 1)).slice(0, MOST_ARCS)
    kept.sort((a, b) => a[0] - b[0] || a[1] - b[1])
    notices.push(`${track.name}: the ${MOST_ARCS} strongest of ${pairs.length} base pairs, which is as many arcs as the viewer draws`)
  }
  const arcs = kept.map(([i, j, probability]) => ({
    start: i + 1,
    end: j + 1,
    ...(probability === undefined ? {} : { value: probability }),
  }))
  return { ...base, mark: 'link', arcs }
}

/**
 * Every result track that can be drawn on the alignment, and what was left
 * out, for the caller to show.
 */
export function columnTracks(result: AnalysisResult) {
  const notices: string[] = []
  const tracks: MsaColumnTrack[] = []
  for (const track of result.tracks) {
    const converted = columnTrack(track, notices)
    if (converted) tracks.push(converted)
    else notices.push(`${track.name} has nothing to draw on the alignment`)
  }
  return { tracks, notices }
}

/** The same tracks for a launch spec that names a `query` row. */
export function withoutQueryRow(tracks: MsaColumnTrack[]) {
  // `row: null` is how a spec's track opts out of the query row, back to
  // alignment columns; a track that simply omits `row` takes the query's
  return tracks.map((track) => ({ ...track, row: null }))
}
