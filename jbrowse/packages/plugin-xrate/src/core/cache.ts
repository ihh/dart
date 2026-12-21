// A persistent cache of xrate's results. xrate is deterministic, so a job
// (its command line and input files: the alignment, which carries its tree,
// and the grammar) run by the same build of xrate always gives the same
// result. The cache is keyed by a SHA-256 hash of all of these, so rerunning
// an analysis, or the windows of a long alignment that a changed parameter
// leaves unchanged, costs nothing.
//
// In the browser the results are kept in IndexedDB, which lasts between
// visits (the browser may still clear it when short of space); the least
// recently used are dropped beyond a size budget.

import type { Executor } from './run'
import type { XrateJob, XrateResult } from './xrateOutput'

export interface ResultStore {
  get(key: string): Promise<XrateResult | undefined>
  put(key: string, result: XrateResult): Promise<void>
  clear(): Promise<void>
  usage(): Promise<{ entries: number; bytes: number }>
}

function hex(buffer: ArrayBuffer) {
  return [...new Uint8Array(buffer)].map((b) => b.toString(16).padStart(2, '0')).join('')
}

// The job's key: a hash of xrate's build, the command line and every input
// file, by name. Undefined where the Web Crypto API is missing (pages served
// over plain HTTP from another computer); the job then runs uncached.
export async function jobKey(job: XrateJob, build: string): Promise<string | undefined> {
  const subtle = globalThis.crypto?.subtle
  if (!subtle) return undefined
  const names = Object.keys(job.files).sort()
  const canonical = JSON.stringify({ build, args: job.args, files: names.map((name) => [name, job.files[name]]) })
  return hex(await subtle.digest('SHA-256', new TextEncoder().encode(canonical)))
}

// The approximate size of a result in storage.
export function resultBytes(result: XrateResult) {
  let bytes = result.stdout.length + result.stderr.length
  for (const [name, content] of Object.entries(result.files)) bytes += name.length + (typeof content === 'string' ? content.length : content.byteLength)
  return bytes
}

export interface CacheOptions {
  // a hash of xrate's WebAssembly build, so a new build reruns everything
  build: string
}

// Wraps an executor so that jobs run before are answered from the store,
// marked cached: true, with their log replayed. Only successful runs are
// stored, and a job with cache: false always runs. A failing store never
// fails a job: the job just runs.
export function cachedExecutor(run: Executor, store: ResultStore, { build }: CacheOptions): Executor {
  return async (job, options = {}) => {
    const key = job.cache === false ? undefined : await jobKey(job, build).catch(() => undefined)
    if (key) {
      const hit = await store.get(key).catch(() => undefined)
      if (hit) {
        if (options.onStderr) for (const line of hit.stderr.split('\n')) if (line) options.onStderr(line)
        return { ...hit, cached: true }
      }
    }
    const result = await run(job, options)
    if (key && result.exitCode === 0) {
      const { cached: _cached, ...stored } = result
      await store.put(key, stored).catch(() => undefined)
    }
    return result
  }
}

// For tests, and where IndexedDB is missing.
export class MemoryStore implements ResultStore {
  readonly results = new Map<string, XrateResult>()
  async get(key: string) {
    return this.results.get(key)
  }
  async put(key: string, result: XrateResult) {
    this.results.set(key, result)
  }
  async clear() {
    this.results.clear()
  }
  async usage() {
    let bytes = 0
    for (const result of this.results.values()) bytes += resultBytes(result)
    return { entries: this.results.size, bytes }
  }
}

// Results are kept apart from their sizes and last uses, so that counting
// and evicting reads only the small records.
interface Entry {
  key: string
  bytes: number
  // when last read or written (ms since 1970)
  used: number
}

function request<T>(req: IDBRequest<T>): Promise<T> {
  return new Promise((resolve, reject) => {
    req.onsuccess = () => resolve(req.result)
    req.onerror = () => reject(req.error)
  })
}

function done(tx: IDBTransaction): Promise<void> {
  return new Promise((resolve, reject) => {
    tx.oncomplete = () => resolve()
    tx.onabort = tx.onerror = () => reject(tx.error)
  })
}

const RESULTS = 'results'
const ENTRIES = 'entries'

export class IndexedDbStore implements ResultStore {
  private db?: Promise<IDBDatabase>

  constructor(
    private name = 'jbrowse-plugin-xrate',
    // the most the cache keeps, roughly
    readonly budget = 256 * 2 ** 20,
  ) {}

  static available() {
    return typeof indexedDB !== 'undefined'
  }

  private open() {
    this.db ??= new Promise<IDBDatabase>((resolve, reject) => {
      const req = indexedDB.open(this.name, 1)
      req.onupgradeneeded = () => {
        req.result.createObjectStore(RESULTS)
        req.result.createObjectStore(ENTRIES, { keyPath: 'key' }).createIndex('used', 'used')
      }
      req.onsuccess = () => resolve(req.result)
      req.onerror = () => reject(req.error)
      req.onblocked = () => reject(new Error('The xrate result cache is in use by an older version of this page'))
    })
    return this.db
  }

  async get(key: string) {
    const db = await this.open()
    const tx = db.transaction([RESULTS, ENTRIES], 'readwrite')
    const result = (await request(tx.objectStore(RESULTS).get(key))) as XrateResult | undefined
    if (result) {
      const entries = tx.objectStore(ENTRIES)
      const entry = (await request(entries.get(key))) as Entry | undefined
      entries.put({ key, bytes: entry?.bytes ?? resultBytes(result), used: Date.now() })
    }
    await done(tx)
    return result
  }

  async put(key: string, result: XrateResult) {
    const db = await this.open()
    const tx = db.transaction([RESULTS, ENTRIES], 'readwrite')
    tx.objectStore(RESULTS).put(result, key)
    tx.objectStore(ENTRIES).put({ key, bytes: resultBytes(result), used: Date.now() } satisfies Entry)
    await done(tx)
    await this.evict()
  }

  // Drops the least recently used results beyond the budget.
  private async evict() {
    const db = await this.open()
    const tx = db.transaction([RESULTS, ENTRIES], 'readwrite')
    const results = tx.objectStore(RESULTS)
    const cursorRequest = tx.objectStore(ENTRIES).index('used').openCursor(null, 'prev')
    let total = 0
    await new Promise<void>((resolve, reject) => {
      cursorRequest.onerror = () => reject(cursorRequest.error)
      cursorRequest.onsuccess = () => {
        const cursor = cursorRequest.result
        if (!cursor) return resolve()
        const entry = cursor.value as Entry
        total += entry.bytes
        if (total > this.budget) {
          results.delete(entry.key)
          cursor.delete()
        }
        cursor.continue()
      }
    })
    await done(tx)
  }

  async clear() {
    const db = await this.open()
    const tx = db.transaction([RESULTS, ENTRIES], 'readwrite')
    tx.objectStore(RESULTS).clear()
    tx.objectStore(ENTRIES).clear()
    await done(tx)
  }

  async usage() {
    const db = await this.open()
    const tx = db.transaction(ENTRIES, 'readonly')
    const entries = (await request(tx.objectStore(ENTRIES).getAll())) as Entry[]
    return { entries: entries.length, bytes: entries.reduce((sum, entry) => sum + entry.bytes, 0) }
  }
}
