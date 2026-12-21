// A fetch that answers from a table of routes, recording each request.

export interface Recorded {
  url: string
  method: string
  body?: string
  headers: Record<string, string>
}

export type Route = (request: Recorded, call: number) => Response | Promise<Response>

export function mockFetch(routes: [RegExp, Route][]) {
  const requests: Recorded[] = []
  const calls = new Map<RegExp, number>()
  const fetchFn = async (input: string, init: RequestInit = {}) => {
    const signal = init.signal
    if (signal?.aborted) {
      throw new DOMException('The operation was aborted.', 'AbortError')
    }
    const request: Recorded = {
      url: input,
      method: init.method ?? 'GET',
      body: typeof init.body === 'string' ? init.body : undefined,
      headers: Object.fromEntries(new Headers(init.headers).entries()),
    }
    requests.push(request)
    for (const [pattern, route] of routes) {
      if (pattern.test(input)) {
        const n = calls.get(pattern) ?? 0
        calls.set(pattern, n + 1)
        return route(request, n)
      }
    }
    return new Response('not found', { status: 404 })
  }
  return { fetch: fetchFn, requests }
}

export const text = (body: string, status = 200) => new Response(body, { status })
