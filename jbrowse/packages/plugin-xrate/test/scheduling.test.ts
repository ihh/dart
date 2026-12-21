// Scheduling and caching of xrate jobs: the worker queue's priorities, the
// result cache, and windows in view running first. xrate itself is not run
// here (see analyses.test.ts).
import { describe, expect, it } from 'vitest'

import { MemoryStore, cachedExecutor, jobKey } from '../src/core/cache'
import { SlotQueue } from '../src/core/queue'
import { AnalysisRun, distanceFromFocus } from '../src/core/run'
import { mergeRows, planWindows } from '../src/core/windows'

import type { Alignment } from '../src/core/alignment'
import type { Executor, GenomeRegion } from '../src/core/run'
import type { XrateJob, XrateResult } from '../src/core/xrateOutput'

const tick = () => new Promise((resolve) => setTimeout(resolve, 0))

function result(stdout = '', exitCode = 0): XrateResult {
  return { exitCode, stdout, stderr: 'a log line\n', files: {}, elapsedMs: 1 }
}

describe('worker queue', () => {
  it('hands free slots out at once, then to the most urgent waiting job', async () => {
    let made = 0
    const queue = new SlotQueue(() => ++made, 1)
    const first = await queue.acquire()
    const started: string[] = []
    const urgency: Record<string, number> = { a: 3, b: 1, c: 2, d: 1 }
    let held = 0
    for (const name of Object.keys(urgency)) {
      void queue.acquire(() => urgency[name]!).then((slot) => {
        started.push(name)
        held = slot
      })
    }
    // the urgency is asked when the slot comes free, not when the job asked
    urgency.a = 0
    queue.release(first)
    await tick()
    expect(started).toEqual(['a'])
    // b and d are equally urgent: the one that asked first runs first
    for (const name of ['b', 'd', 'c']) {
      queue.release(held)
      await tick()
      expect(started.at(-1)).toBe(name)
    }
    expect(made).toBe(1)
  })

  it('rejects waiting jobs when cancelled', async () => {
    const queue = new SlotQueue(() => 1, 1)
    await queue.acquire()
    const waiting = queue.acquire()
    queue.rejectWaiting(() => new Error('Cancelled'))
    await expect(waiting).rejects.toThrow('Cancelled')
    expect(queue.pending).toBe(0)
  })
})

describe('result cache', () => {
  const job: XrateJob = { args: ['-g', 'g.eg', 'a.stk'], files: { 'a.stk': 'ALIGNMENT', 'g.eg': 'GRAMMAR' } }

  it('keys jobs by build, command line and input files', async () => {
    const key = await jobKey(job, 'build1')
    expect(key).toMatch(/^[0-9a-f]{64}$/)
    // the order the files are given in does not matter
    expect(await jobKey({ args: job.args, files: { 'g.eg': 'GRAMMAR', 'a.stk': 'ALIGNMENT' } }, 'build1')).toBe(key)
    for (const other of [
      jobKey(job, 'build2'),
      jobKey({ ...job, args: ['-l', '100', ...job.args] }, 'build1'),
      jobKey({ ...job, files: { ...job.files, 'a.stk': 'ALIGNMENT2' } }, 'build1'),
      jobKey({ ...job, files: { ...job.files, 'g.eg': 'GRAMMAR2' } }, 'build1'),
    ]) {
      expect(await other).not.toBe(key)
    }
  })

  it('answers a job run before from the store, replaying its log', async () => {
    const runs: XrateJob[] = []
    const run: Executor = async (j) => (runs.push(j), result(`output ${runs.length}`))
    const store = new MemoryStore()
    const cached = cachedExecutor(run, store, { build: 'b' })
    const first = await cached(job)
    expect(first).toMatchObject({ stdout: 'output 1' })
    expect(first.cached).toBeUndefined()
    const log: string[] = []
    const second = await cached(job, { onStderr: (line) => log.push(line) })
    expect(second).toMatchObject({ stdout: 'output 1', cached: true })
    expect(log).toEqual(['a log line'])
    expect(runs).toHaveLength(1)
    expect((await store.usage()).entries).toBe(1)
    // another build of xrate runs it again
    await cachedExecutor(run, store, { build: 'b2' })(job)
    expect(runs).toHaveLength(2)
  })

  it('does not keep failed runs, and always runs jobs marked cache: false', async () => {
    let runs = 0
    const store = new MemoryStore()
    const failing = cachedExecutor(async () => (runs++, result('', 1)), store, { build: 'b' })
    await failing(job)
    await failing(job)
    expect(runs).toBe(2)
    const uncached = cachedExecutor(async () => (runs++, result()), store, { build: 'b' })
    await uncached({ ...job, cache: false })
    await uncached({ ...job, cache: false })
    expect(runs).toBe(4)
    expect((await store.usage()).entries).toBe(0)
  })

  it('runs the job when the store fails', async () => {
    const broken = new MemoryStore()
    broken.get = () => Promise.reject(new Error('quota'))
    broken.put = () => Promise.reject(new Error('quota'))
    expect(await cachedExecutor(async () => result('ran'), broken, { build: 'b' })(job)).toMatchObject({ stdout: 'ran' })
  })
})

describe('windows in view first', () => {
  // 1000 columns, the reference ungapped from chrT:1001, in windows of 200
  // overlapping by 50
  const alignment: Alignment = { names: ['ref', 'other'], rows: ['A'.repeat(1000), 'C'.repeat(1000)] }
  const reference = { row: 'ref', refName: 'chrT', start: 1001, reverse: false }
  const windows = planWindows(1000, 200, 50)

  // an executor with one worker, recording which window each job was
  function oneWorker() {
    const queue = new SlotQueue(() => 'worker', 1)
    const order: number[] = []
    const run: Executor = async (job, options = {}) => {
      const slot = await queue.acquire(options.priority)
      order.push(Number(job.args.find((arg) => /^\d+$/.test(arg))))
      await tick()
      queue.release(slot)
      return result()
    }
    return { run, order }
  }

  it('measures distances from the regions in view', () => {
    const span = { refName: 'chrT', start: 100, end: 200 }
    expect(distanceFromFocus(span, [{ refName: 'chrT', start: 150, end: 160 }])).toBe(0)
    expect(distanceFromFocus(span, [{ refName: 'chrT', start: 300, end: 400 }, { refName: 'chrT', start: 0, end: 40 }])).toBe(60)
    expect(distanceFromFocus(span, [{ refName: 'chr1', start: 150, end: 160 }])).toBe(Number.POSITIVE_INFINITY)
    expect(distanceFromFocus(undefined, [span])).toBe(Number.POSITIVE_INFINITY)
  })

  it('runs windows in order without a view', async () => {
    const { run, order } = oneWorker()
    await new AnalysisRun({ run }).windows(alignment, 200, 50, (w, k) => ({ alignment: w, preset: 'x', args: [String(k)] }), { reference })
    expect(order).toEqual(windows.map((_, k) => k))
  })

  it('runs the windows in view first, then the nearest, following the view as it moves', async () => {
    const { run, order } = oneWorker()
    // in view: the reference's columns 700-760, in the core of window 4
    let focus: GenomeRegion[] = [{ refName: 'chrT', start: 1700, end: 1760 }]
    const k = windows.findIndex((w) => w.coreStart <= 700 && 760 <= w.coreEnd)
    const done: number[] = []
    const runner = new AnalysisRun({ run, focus: () => focus })
    const finished = runner.windows(alignment, 200, 50, (w, n) => ({ alignment: w, preset: 'x', args: [String(n)] }), {
      reference,
      onWindow: (sofar) => done.push(sofar.length),
    })
    // the view moves to the start of the alignment while the first job runs
    await tick()
    focus = [{ refName: 'chrT', start: 1000, end: 1010 }]
    const results = await finished
    expect(order[0]).toBe(k)
    expect(order[1]).toBe(0)
    expect(order.slice(2)).toEqual([...order.slice(2)].sort((a, b) => a - b))
    // the results come back in the windows' order, and onWindow saw each
    // window finish but the last
    expect(results.map((r) => r.window)).toEqual(windows)
    expect(done).toEqual(windows.slice(1).map((_, n) => n + 1))
  })

  it('merges the rows of the windows done so far at their own columns', () => {
    const some = [windows[0]!, windows[2]!]
    const rows = some.map((w) => 'x'.repeat(w.end - w.start))
    const merged = mergeRows(some, rows, 1000)
    expect(merged).toHaveLength(1000)
    for (let c = 0; c < 1000; c++) {
      const inCore = some.some((w) => w.coreStart <= c && c < w.coreEnd)
      expect(merged[c]).toBe(inCore ? 'x' : '.')
    }
  })
})
