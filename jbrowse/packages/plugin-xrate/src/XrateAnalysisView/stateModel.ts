import { ElementId } from '@jbrowse/core/util/types/mst'
import { types } from '@jbrowse/mobx-state-tree'

import type { AnalysisResult } from '../core/results'
import type { MenuItem } from '@jbrowse/core/ui'

// how many of the most recent log lines the panel keeps
const LOG_LINES = 2000

// A view that runs one of the built-in analyses (src/analyses/). The inputs
// and the ids of the tracks it added are saved with the session; the
// results themselves live in those tracks' configurations.
const stateModel = types
  .model('XrateAnalysisView', {
    id: ElementId,
    type: types.literal('XrateAnalysisView'),
    analysisId: types.string,
    displayName: types.optional(types.string, ''),
    alignment: types.optional(types.string, ''),
    referenceRow: types.optional(types.string, ''),
    refName: types.optional(types.string, ''),
    start: types.optional(types.number, 1),
    reverse: types.optional(types.boolean, false),
    assemblyName: types.optional(types.string, ''),
    params: types.optional(types.frozen<Record<string, number | boolean | string>>(), {}),
    // run on part of the genome only: empty refName means the whole
    // alignment. Coordinates are 0-based and the end is exclusive, as
    // JBrowse's own regions are.
    regionRefName: types.optional(types.string, ''),
    regionStart: types.optional(types.number, 0),
    regionEnd: types.optional(types.number, 0),
    trackIds: types.array(types.string),
    // reuse results of identical xrate runs, kept in the browser (IndexedDB)
    useCache: types.optional(types.boolean, true),
    // logging tags to turn on, as '-log TAG' (see src/util/logtags.txt);
    // and whether to mirror the log to the browser console as it arrives
    logTags: types.array(types.string),
    logToConsole: types.optional(types.boolean, false),
  })
  .volatile(() => ({
    width: 800,
    running: false,
    done: 0,
    total: 0,
    cached: 0,
    log: [] as string[],
    logTruncated: false,
    result: undefined as AnalysisResult | undefined,
    error: '',
  }))
  .actions((self) => ({
    setWidth(width: number) {
      self.width = width
    },
    setDisplayName(name: string) {
      self.displayName = name
    },
    setAlignment(text: string) {
      self.alignment = text
    },
    setReference(reference: { row?: string; refName?: string; start?: number; reverse?: boolean }) {
      if (reference.row !== undefined) self.referenceRow = reference.row
      if (reference.refName !== undefined) self.refName = reference.refName
      if (reference.start !== undefined) self.start = reference.start
      if (reference.reverse !== undefined) self.reverse = reference.reverse
    },
    setAssemblyName(name: string) {
      self.assemblyName = name
    },
    // Restrict the run to a stretch of the genome, or pass nothing to run on
    // the whole alignment again.
    setRegion(region?: { refName: string; start: number; end: number }) {
      self.regionRefName = region?.refName ?? ''
      self.regionStart = region?.start ?? 0
      self.regionEnd = region?.end ?? 0
    },
    setParam(key: string, value: number | boolean | string) {
      self.params = { ...self.params, [key]: value }
    },
    startRun() {
      self.running = true
      self.done = 0
      self.total = 0
      self.cached = 0
      self.log = []
      self.logTruncated = false
      self.result = undefined
      self.error = ''
    },
    setProgress({ done, total, cached }: { done: number; total: number; cached: number }) {
      self.done = done
      self.total = total
      self.cached = cached
    },
    setUseCache(use: boolean) {
      self.useCache = use
    },
    setLogTags(tags: string[]) {
      self.logTags.replace(tags)
    },
    setLogToConsole(to: boolean) {
      self.logToConsole = to
    },
    clearLog() {
      self.log = []
    },
    // tracks added while the run goes on (from partial results)
    addTrackIds(trackIds: string[]) {
      self.trackIds.push(...trackIds)
    },
    appendLog(line: string) {
      // keep the most recent lines: xrate can be chatty. A tag turned on at
      // a low level can run to tens of thousands of lines, so the console is
      // the place to read all of it; the panel keeps the tail.
      if (self.logToConsole) console.log(line)
      self.log = [...self.log.slice(-(LOG_LINES - 1)), line]
      if (self.log.length >= LOG_LINES) self.logTruncated = true
    },
    finishRun(result: AnalysisResult) {
      self.running = false
      self.result = result
    },
    failRun(message: string) {
      self.running = false
      self.error = message
    },
  }))
  .views((self) => ({
    // The stretch of the genome to run on, if the run is restricted.
    get region() {
      if (!self.regionRefName || self.regionEnd <= self.regionStart) return undefined
      return { refName: self.regionRefName, start: self.regionStart, end: self.regionEnd }
    },
    menuItems(): MenuItem[] {
      return []
    },
  }))

export default stateModel
