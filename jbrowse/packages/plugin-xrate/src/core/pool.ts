// A pool of Web Workers running xrate, so that the windows of a long
// alignment run in parallel. Each worker (an XrateClient) runs one job at a
// time; jobs wait for a free worker, the most urgent first.

import { XrateClient } from '../xrate/xrate-client.js'

import { SlotQueue } from './queue'

import type { Executor } from './run'
import type { XrateJob, XrateResult } from './xrateOutput'

function abortError() {
  const error = new Error('Cancelled')
  error.name = 'AbortError'
  return error
}

export class XratePool {
  private clients: XrateClient[] = []
  private queue: SlotQueue<XrateClient>

  constructor(
    workerUrl: string,
    // leave a core for the page; each xrate also needs its own memory
    readonly size = Math.max(1, Math.min(8, (globalThis.navigator?.hardwareConcurrency ?? 2) - 1)),
  ) {
    this.queue = new SlotQueue(() => {
      const client = new XrateClient({ workerUrl })
      this.clients.push(client)
      return client
    }, size)
  }

  // Jobs wait for a free worker; when one comes free, the waiting job with
  // the lowest priority() runs next.
  run: Executor = async (job: XrateJob, options = {}): Promise<XrateResult> => {
    const client = await this.queue.acquire(options.priority)
    try {
      return await client.run({ args: job.args, files: job.files, onStderr: options.onStderr })
    } finally {
      this.queue.release(client)
    }
  }

  // Stops every running and waiting job (their promises reject with an
  // AbortError). The workers are restarted when next needed.
  cancel() {
    this.queue.rejectWaiting(abortError)
    for (const client of this.clients) client.cancel()
  }
}
