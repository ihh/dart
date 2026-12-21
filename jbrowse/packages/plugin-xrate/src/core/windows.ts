// Cutting long alignments into overlapping windows, and putting the per-
// column results back together.
//
// Each window has a core: the columns it is responsible for. Cores tile the
// alignment, and each boundary between cores is in the middle of the overlap
// of the two windows, so every column is annotated by a window that has at
// least overlap/2 columns of context on each side (except at the ends of the
// alignment). A base pair is kept from the window whose core contains its
// midpoint, so the overlap must be at least the longest base-pair span
// allowed (xrate's -l), for pairs to be seen whole by that window.

export interface Window {
  // columns [start, end) of the alignment
  start: number
  end: number
  // the columns this window annotates, [coreStart, coreEnd)
  coreStart: number
  coreEnd: number
}

export function planWindows(length: number, size: number, overlap: number): Window[] {
  if (!(size > 0)) throw new Error('Window size must be positive')
  if (!(overlap >= 0 && overlap < size)) throw new Error('Window overlap must be at least 0 and less than the window size')
  if (length <= size) return [{ start: 0, end: length, coreStart: 0, coreEnd: length }]
  const step = size - overlap
  const starts: number[] = []
  for (let start = 0; start + size < length; start += step) starts.push(start)
  // the last window ends at the end of the alignment, and is full size
  starts.push(length - size)
  const windows = starts.map((start) => ({ start, end: start + size, coreStart: 0, coreEnd: 0 }))
  windows.forEach((window, k) => {
    const next = windows[k + 1]
    window.coreStart = k === 0 ? 0 : windows[k - 1]!.coreEnd
    // the middle of the overlap with the next window
    window.coreEnd = next ? Math.floor((next.start + window.end) / 2) : length
  })
  return windows
}

// Joins per-column strings (annotation rows): column c is taken from the
// window whose core contains it. Columns of windows without the row, or not
// given (windows still running), are fill.
export function mergeRows(windows: Window[], rows: (string | undefined)[], length: number, fill = '.') {
  const merged = new Array<string>(length).fill(fill)
  windows.forEach((window, k) => {
    const row = rows[k]
    for (let c = window.coreStart; c < window.coreEnd; c++) merged[c] = row?.[c - window.start] ?? fill
  })
  return merged.join('')
}

export function mergeValues(windows: Window[], values: (number[] | undefined)[], length: number) {
  const merged = new Array<number>(length).fill(Number.NaN)
  windows.forEach((window, k) => {
    const v = values[k]
    if (!v) return
    for (let c = window.coreStart; c < window.coreEnd; c++) merged[c] = v[c - window.start] ?? Number.NaN
  })
  return merged
}

// Whether the window is responsible for something spanning columns [i, j]
// (in alignment coordinates): its midpoint is in the window's core.
export function ownsSpan(window: Window, i: number, j: number) {
  const middle = Math.floor((i + j) / 2)
  return middle >= window.coreStart && middle < window.coreEnd && i >= window.start && j < window.end
}
