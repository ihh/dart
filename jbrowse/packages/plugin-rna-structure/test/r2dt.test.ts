import { describe, expect, it } from 'vitest'

import { mockFetch, text } from './mockFetch'
import { ServiceError } from '../src/net'
import { isEmail, r2dtBody, r2dtFasta, rnaCanvasUrl, runR2dt } from '../src/r2dt'

const BASE = 'https://r2dt.test/rest/r2dt'
const JOB = 'r2dt-R20261221-123456-0001-12345678-p1m'
const SVG = '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"><circle r="3"/></svg>'
const request = { email: 'someone@example.org', name: 'hp 1', sequence: 'GGGAAACCC', structure: '(((...)))' }
const fast = { baseUrl: BASE, pollMs: 1, maxPollMs: 2 }

function service(statuses: string[], svg: Response | (() => Response) = () => text(SVG)) {
  return mockFetch([
    [/\/run$/, () => text(JOB)],
    [/\/status\//, (_r, n) => text(statuses[Math.min(n, statuses.length - 1)]!)],
    [/\/result\/.*\/svg$/, () => (typeof svg === 'function' ? svg() : svg)],
    [/\/result\/.*\/fasta$/, () => text('>hp_1\nGGGAAACCC\n(((...)))\n')],
    [/\/result\/.*\/tsv$/, () => text('hp_1\tRF00005\tRfam\n')],
  ])
}

describe('R2DT requests', () => {
  it('sends FASTA with the structure as a third line, form-encoded', () => {
    expect(r2dtFasta('hp 1', 'GGGAAACCC', '(((...)))')).toBe('>hp_1\nGGGAAACCC\n(((...)))\n')
    expect(r2dtFasta('', 'GGG')).toBe('>sequence\nGGG\n')
    const body = r2dtBody({ ...request, templateId: 'RF00005' })
    expect(body.get('email')).toBe('someone@example.org')
    expect(body.get('sequence')).toBe('>hp_1\nGGGAAACCC\n(((...)))\n')
    expect(body.get('template_id')).toBe('RF00005')
    expect(body.toString()).toContain('sequence=%3Ehp_1%0AGGGAAACCC%0A%28%28%28...%29%29%29%0A')
  })

  it('checks email addresses', () => {
    expect(isEmail('a@b.org')).toBe(true)
    expect(isEmail('a@b')).toBe(false)
    expect(isEmail('')).toBe(false)
  })

  it('links to RNAcanvas with the JSON output', () => {
    expect(rnaCanvasUrl(`${BASE}/result/${JOB}/json`)).toBe(
      `https://rnacanvas.app/?rna_2d_schema_url=${encodeURIComponent(`${BASE}/result/${JOB}/json`)}`,
    )
  })
})

describe('running R2DT', () => {
  it('submits, polls until finished, and returns the SVG with the structure drawn', async () => {
    const { fetch, requests } = service(['QUEUED', 'RUNNING', 'RUNNING', 'FINISHED'])
    const statuses: string[] = []
    const result = await runR2dt(request, { ...fast, fetch, onStatus: (s) => statuses.push(s) })
    expect(result).toEqual({
      jobId: JOB,
      svg: SVG,
      sequence: 'GGGAAACCC',
      dotBracket: '(((...)))',
      template: 'RF00005',
      source: 'Rfam',
      jsonUrl: `${BASE}/result/${JOB}/json`,
    })
    expect(statuses).toEqual(['QUEUED', 'RUNNING', 'RUNNING', 'FINISHED'])
    const run = requests[0]!
    expect(run.method).toBe('POST')
    expect(run.url).toBe(`${BASE}/run`)
    expect(run.headers['content-type']).toBe('application/x-www-form-urlencoded')
    expect(new URLSearchParams(run.body).get('email')).toBe('someone@example.org')
    expect(requests.filter((r) => r.url.includes('/status/'))).toHaveLength(4)
    expect(requests[1]!.url).toBe(`${BASE}/status/${JOB}`)
  })

  it('never sends a request without an email address', async () => {
    const { fetch, requests } = service(['FINISHED'])
    await expect(runR2dt({ ...request, email: '' }, { ...fast, fetch })).rejects.toMatchObject({ kind: 'input' })
    expect(requests).toHaveLength(0)
  })

  it('reports that no template matched (400 for the SVG)', async () => {
    const { fetch } = service(['FINISHED'], () => text('no results', 400))
    await expect(runR2dt(request, { ...fast, fetch })).rejects.toMatchObject({
      kind: 'no-match',
      message: 'R2DT found no template that matches this sequence',
    })
  })

  it('reports failed and expired jobs', async () => {
    for (const [status, kind] of [
      ['ERROR', 'failed'],
      ['FAILURE', 'failed'],
      ['NOT_FOUND', 'not-found'],
    ]) {
      const { fetch } = service(['RUNNING', status!])
      await expect(runR2dt(request, { ...fast, fetch })).rejects.toMatchObject({ kind })
    }
  })

  it("reports EBI's reason when it refuses a job", async () => {
    const { fetch } = mockFetch([
      [/\/run$/, () => text('<error><description>Invalid parameters: email</description></error>', 400)],
    ])
    await expect(runR2dt(request, { ...fast, fetch })).rejects.toMatchObject({
      kind: 'http',
      message: 'R2DT refused the job (400): Invalid parameters: email',
    })
  })

  it('reports network failures', async () => {
    const fetch = () => Promise.reject(new TypeError('Failed to fetch'))
    const error = await runR2dt(request, { ...fast, fetch }).catch((e: unknown) => e)
    expect(error).toBeInstanceOf(ServiceError)
    expect(error).toMatchObject({ kind: 'network', message: "Could not reach EMBL-EBI's R2DT service: Failed to fetch" })
  })

  it('can be cancelled while it waits', async () => {
    const { fetch } = service(['RUNNING'])
    const controller = new AbortController()
    const run = runR2dt(request, {
      ...fast,
      pollMs: 20,
      fetch,
      signal: controller.signal,
      onStatus: () => controller.abort(),
    })
    await expect(run).rejects.toMatchObject({ kind: 'aborted', message: 'Cancelled' })
  })

  it('gives up after its timeout', async () => {
    const { fetch } = service(['RUNNING'])
    await expect(runR2dt(request, { ...fast, timeoutMs: 30, fetch })).rejects.toMatchObject({
      kind: 'timeout',
      message: 'R2DT did not answer within 0 s',
    })
  })

  it('backs off between status checks', async () => {
    const { fetch, requests } = service(['RUNNING'])
    await runR2dt(request, { baseUrl: BASE, pollMs: 10, maxPollMs: 40, timeoutMs: 200, fetch }).catch(() => undefined)
    // waits of 10, 15, 22.5, 33.75, 40, 40, ... ms: about 6 or 7 checks in 200 ms, not 20
    const checks = requests.filter((r) => r.url.includes('/status/')).length
    expect(checks).toBeGreaterThan(3)
    expect(checks).toBeLessThan(12)
  })

  it('treats an unexpected status as an error rather than polling for ever', async () => {
    const { fetch } = service(['<html>maintenance</html>'])
    await expect(runR2dt(request, { ...fast, fetch })).rejects.toMatchObject({ kind: 'http' })
  })
})
