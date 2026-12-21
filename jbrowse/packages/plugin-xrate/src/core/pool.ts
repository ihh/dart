// A pool of Web Workers running xrate, so that the windows of a long
// alignment run in parallel. Each worker (an XrateClient) runs one job at a
// time; jobs wait for a free worker.

import { XrateClient } from '../xrate/xrate-client.js'

import type { Executor } from './run'
import type { XrateJob, XrateResult } from './xrateOutput'

interface Waiting {
  start: (client: XrateClient) => void
  reject: (error: Error) => void
}

function abortError() {
  const error = new Error('Cancelled')
  error.name = 'AbortError'
  return error
}

export class XratePool {
  private clients: XrateClient[] = []
  private idle: XrateClient[] = []
  private waiting: Waiting[] = []

  constructor(
    private workerUrl: string,
    // leave a core for the page; each xrate also needs its own memory
    readonly size = Math.max(1, Math.min(8, (globalThis.navigator?.hardwareConcurrency ?? 2) - 1)),
  ) {}

  private acquire(): Promise<XrateClient> {
    const client = this.idle.pop()
    if (client) return Promise.resolve(client)
    if (this.clients.length < this.size) {
      const fresh = new XrateClient({ workerUrl: this.workerUrl })
      this.clients.push(fresh)
      return Promise.resolve(fresh)
    }
    return new Promise((start, reject) => this.waiting.push({ start, reject }))
  }

  private release(client: XrateClient) {
    const next = this.waiting.shift()
    if (next) next.start(client)
    else this.idle.push(client)
  }

  run: Executor = async (job: XrateJob, options = {}): Promise<XrateResult> => {
    const client = await this.acquire()
    try {
      return await client.run({ args: job.args, files: job.files, onStderr: options.onStderr })
    } finally {
      this.release(client)
    }
  }

  // Stops every running and waiting job (their promises reject with an
  // AbortError). The workers are restarted when next needed.
  cancel() {
    for (const waiting of this.waiting.splice(0)) waiting.reject(abortError())
    for (const client of this.clients) client.cancel()
  }
}
