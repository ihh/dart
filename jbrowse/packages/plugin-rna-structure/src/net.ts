// Shared plumbing for the web service clients: timeouts that combine with
// the caller's AbortSignal, and sleeps that can be cancelled.

export type ServiceErrorKind =
  | 'input' // the request cannot be sent as it is (no email, bad identifier)
  | 'network' // the service could not be reached
  | 'http' // the service answered with an error status
  | 'not-found' // nothing to show: an unknown job or identifier
  | 'no-match' // R2DT has no template for the sequence
  | 'failed' // the job ran and failed
  | 'timeout'
  | 'aborted'

export class ServiceError extends Error {
  readonly kind: ServiceErrorKind

  constructor(message: string, kind: ServiceErrorKind) {
    super(message)
    this.name = 'ServiceError'
    this.kind = kind
  }
}

export interface Deadline {
  signal: AbortSignal
  /** the error to report if the signal fired */
  reason(): ServiceError
  done(): void
}

/** A signal that fires when the caller's does, or after timeoutMs. */
export function deadline(service: string, timeoutMs: number, outer?: AbortSignal): Deadline {
  const controller = new AbortController()
  let timedOut = false
  const onAbort = () => controller.abort()
  if (outer?.aborted) {
    controller.abort()
  } else {
    outer?.addEventListener('abort', onAbort, { once: true })
  }
  const timer = setTimeout(() => {
    timedOut = true
    controller.abort()
  }, timeoutMs)
  return {
    signal: controller.signal,
    reason: () =>
      timedOut
        ? new ServiceError(`${service} did not answer within ${formatDuration(timeoutMs)}`, 'timeout')
        : new ServiceError('Cancelled', 'aborted'),
    done: () => {
      clearTimeout(timer)
      outer?.removeEventListener('abort', onAbort)
    },
  }
}

function formatDuration(ms: number) {
  return ms >= 60000 ? `${Math.round(ms / 60000)} min` : `${Math.round(ms / 1000)} s`
}

/** Wait, unless the signal fires first (then reject). */
export function sleep(ms: number, signal: AbortSignal): Promise<void> {
  return new Promise((resolve, reject) => {
    if (signal.aborted) {
      reject(new Error('aborted'))
      return
    }
    const onAbort = () => {
      clearTimeout(timer)
      reject(new Error('aborted'))
    }
    const timer = setTimeout(() => {
      signal.removeEventListener('abort', onAbort)
      resolve()
    }, ms)
    signal.addEventListener('abort', onAbort, { once: true })
  })
}

/**
 * Run fn with the deadline's signal, turning aborts into the deadline's
 * reason and network failures into ServiceErrors.
 */
export async function guarded<T>(service: string, d: Deadline, fn: (signal: AbortSignal) => Promise<T>): Promise<T> {
  // settle as soon as the signal fires, even if what fn awaits ignores it
  let onAbort = () => {}
  const aborted = new Promise<never>((_, reject) => {
    onAbort = () => reject(new Error('aborted'))
    if (d.signal.aborted) {
      onAbort()
    } else {
      d.signal.addEventListener('abort', onAbort, { once: true })
    }
  })
  try {
    return await Promise.race([fn(d.signal), aborted])
  } catch (e) {
    if (d.signal.aborted) {
      throw d.reason()
    }
    if (e instanceof ServiceError) {
      throw e
    }
    throw new ServiceError(`Could not reach ${service}: ${e instanceof Error ? e.message : String(e)}`, 'network')
  } finally {
    d.signal.removeEventListener('abort', onAbort)
    d.done()
  }
}

export type Fetch = (input: string, init?: RequestInit) => Promise<Response>
