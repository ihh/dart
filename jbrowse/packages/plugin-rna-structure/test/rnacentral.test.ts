import { describe, expect, it } from 'vitest'

import { mockFetch, text } from './mockFetch'
import { fetchRnacentralDiagram, normalizeUrs, rnacentralPage } from '../src/rnacentral'

const BASE = 'https://rnacentral.test/api/v1'
const SVG = '<svg xmlns="http://www.w3.org/2000/svg"><text>tRNA</text></svg>'
const json = (body: unknown, status = 200) =>
  new Response(JSON.stringify(body), { status, headers: { 'Content-Type': 'application/json' } })

describe('RNAcentral identifiers', () => {
  it('drops the taxon and normalizes case', () => {
    expect(normalizeUrs('URS0000759CF4_9606')).toBe('URS0000759CF4')
    expect(normalizeUrs(' urs0000759cf4 ')).toBe('URS0000759CF4')
    expect(normalizeUrs('URS123')).toBeUndefined()
    expect(normalizeUrs('ENSG00000123')).toBeUndefined()
    expect(rnacentralPage('URS0000759CF4')).toBe('https://rnacentral.org/rna/URS0000759CF4')
  })
})

describe('RNAcentral diagrams', () => {
  it('fetches the 2D layout of a URS, sending only the identifier', async () => {
    const { fetch, requests } = mockFetch([
      [/\/rna\/URS0000759CF4\/2d\/$/, () => json({ data: { layout: SVG, secondary_structure: '((..))', model_id: 'RF00005' } })],
    ])
    const diagram = await fetchRnacentralDiagram('URS0000759CF4_9606', { baseUrl: BASE, fetch })
    expect(diagram).toEqual({ urs: 'URS0000759CF4', svg: SVG, dotBracket: '((..))', template: 'RF00005' })
    expect(requests).toHaveLength(1)
    expect(requests[0]!.url).toBe(`${BASE}/rna/URS0000759CF4/2d/`)
    expect(requests[0]!.method).toBe('GET')
  })

  it('reports identifiers without a diagram', async () => {
    const notFound = mockFetch([[/2d/, () => json({ detail: 'Not found.' }, 404)]])
    await expect(fetchRnacentralDiagram('URS0000000001', { baseUrl: BASE, fetch: notFound.fetch })).rejects.toMatchObject({
      kind: 'not-found',
      message: 'RNAcentral has no secondary structure diagram for URS0000000001',
    })
    const empty = mockFetch([[/2d/, () => json({ data: { layout: null } })]])
    await expect(fetchRnacentralDiagram('URS0000000001', { baseUrl: BASE, fetch: empty.fetch })).rejects.toMatchObject({
      kind: 'not-found',
    })
  })

  it('reports server errors and bad answers', async () => {
    const error = mockFetch([[/2d/, () => text('oops', 500)]])
    await expect(fetchRnacentralDiagram('URS0000000001', { baseUrl: BASE, fetch: error.fetch })).rejects.toMatchObject({
      kind: 'http',
      message: 'RNAcentral answered with an error (500)',
    })
    const html = mockFetch([[/2d/, () => text('<html>maintenance</html>')]])
    await expect(fetchRnacentralDiagram('URS0000000001', { baseUrl: BASE, fetch: html.fetch })).rejects.toMatchObject({
      kind: 'http',
      message: 'RNAcentral sent something that is not JSON',
    })
  })

  it('refuses identifiers that are not URS before sending anything', async () => {
    const { fetch, requests } = mockFetch([])
    await expect(fetchRnacentralDiagram('tRNA-Phe', { baseUrl: BASE, fetch })).rejects.toMatchObject({ kind: 'input' })
    expect(requests).toHaveLength(0)
  })

  it('can be cancelled, and times out', async () => {
    const slow = mockFetch([
      [
        /2d/,
        (_r) =>
          new Promise<Response>((resolve) => {
            setTimeout(() => resolve(json({ data: { layout: SVG } })), 200)
          }),
      ],
    ])
    const controller = new AbortController()
    const run = fetchRnacentralDiagram('URS0000000001', { baseUrl: BASE, fetch: slow.fetch, signal: controller.signal })
    controller.abort()
    await expect(run).rejects.toMatchObject({ kind: 'aborted' })
    await expect(
      fetchRnacentralDiagram('URS0000000001', { baseUrl: BASE, fetch: slow.fetch, timeoutMs: 20 }),
    ).rejects.toMatchObject({ kind: 'timeout' })
  })
})
