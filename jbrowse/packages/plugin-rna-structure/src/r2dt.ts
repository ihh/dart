// A client for R2DT (Sweeney et al. 2021), run by EMBL-EBI's Job Dispatcher,
// as used by r2dt-web: submit a job, poll its status, fetch the SVG.
// The sequence (and structure) are sent to EBI, with the user's email
// address, which EBI requires.

import { deadline, guarded, ServiceError, sleep } from './net'

import type { Fetch } from './net'

export const R2DT_URL = 'https://www.ebi.ac.uk/Tools/services/rest/r2dt'
const SERVICE = "EMBL-EBI's R2DT service"

export interface R2dtRequest {
  email: string
  sequence: string
  /** a dot-bracket structure: R2DT then draws this structure instead of folding the sequence to a template */
  structure?: string
  templateId?: string
  name?: string
}

export interface R2dtOptions {
  baseUrl?: string
  signal?: AbortSignal
  /** give up after this long (default 10 minutes) */
  timeoutMs?: number
  /** first wait between status checks (default 2 s), growing by half each time */
  pollMs?: number
  /** longest wait between status checks (default 15 s) */
  maxPollMs?: number
  fetch?: Fetch
  onStatus?: (status: string, jobId: string) => void
}

export interface R2dtResult {
  jobId: string
  svg: string
  /** R2DT's FASTA output: the sequence and the structure it drew */
  sequence?: string
  dotBracket?: string
  /** the template R2DT chose, and the database it comes from */
  template?: string
  source?: string
  /** R2DT's JSON output, which RNAcanvas can open */
  jsonUrl: string
}

const EMAIL = /^[^\s@]+@[^\s@]+\.[^\s@]+$/

export function isEmail(text: string) {
  return EMAIL.test(text.trim())
}

/** The FASTA R2DT reads: a header, the sequence, and optionally a dot-bracket line. */
export function r2dtFasta(name: string, sequence: string, structure?: string) {
  const header = name.replace(/\s+/g, '_') || 'sequence'
  return `>${header}\n${sequence}\n${structure ? `${structure}\n` : ''}`
}

export function r2dtBody(request: R2dtRequest) {
  const body = new URLSearchParams()
  body.set('email', request.email.trim())
  body.set('sequence', r2dtFasta(request.name ?? 'sequence', request.sequence, request.structure))
  if (request.templateId) {
    body.set('template_id', request.templateId)
  }
  return body
}

/** RNAcanvas, opened on an R2DT job's JSON output. */
export function rnaCanvasUrl(jsonUrl: string) {
  return `https://rnacanvas.app/?rna_2d_schema_url=${encodeURIComponent(jsonUrl)}`
}

async function text(fetchFn: Fetch, url: string, signal: AbortSignal, post?: string) {
  const response = await fetchFn(
    url,
    post === undefined
      ? { signal, headers: { Accept: 'text/plain' } }
      : {
          method: 'POST',
          signal,
          headers: { Accept: 'text/plain', 'Content-Type': 'application/x-www-form-urlencoded' },
          body: post,
        },
  )
  return { response, body: await response.text() }
}

/** Submit a job, wait for it, and return its SVG. Errors are ServiceErrors. */
export async function runR2dt(request: R2dtRequest, options: R2dtOptions = {}): Promise<R2dtResult> {
  if (!isEmail(request.email)) {
    throw new ServiceError('R2DT needs your email address: EBI requires one with every job', 'input')
  }
  if (!request.sequence) {
    throw new ServiceError('There is no sequence to send to R2DT', 'input')
  }
  const base = (options.baseUrl ?? R2DT_URL).replace(/\/$/, '')
  const fetchFn = options.fetch ?? ((input, init) => fetch(input, init))
  const d = deadline('R2DT', options.timeoutMs ?? 600000, options.signal)
  return guarded(SERVICE, d, async (signal) => {
    const submitted = await text(fetchFn, `${base}/run`, signal, r2dtBody(request).toString())
    if (!submitted.response.ok) {
      throw new ServiceError(`R2DT refused the job (${submitted.response.status}): ${errorText(submitted.body)}`, 'http')
    }
    const jobId = submitted.body.trim()
    if (!jobId) {
      throw new ServiceError('R2DT did not return a job identifier', 'http')
    }
    let wait = options.pollMs ?? 2000
    for (;;) {
      const status = await text(fetchFn, `${base}/status/${encodeURIComponent(jobId)}`, signal)
      if (!status.response.ok) {
        throw new ServiceError(`Could not get the status of R2DT job ${jobId} (${status.response.status})`, 'http')
      }
      const state = status.body.trim()
      options.onStatus?.(state, jobId)
      if (state === 'FINISHED') {
        break
      }
      if (state === 'NOT_FOUND') {
        throw new ServiceError(`R2DT job ${jobId} was not found; its results may have expired`, 'not-found')
      }
      if (state === 'ERROR' || state === 'FAILURE') {
        throw new ServiceError(`R2DT job ${jobId} failed (${state})`, 'failed')
      }
      if (state !== 'RUNNING' && state !== 'QUEUED') {
        throw new ServiceError(`Unexpected status from R2DT: ${state.slice(0, 100)}`, 'http')
      }
      await sleep(wait, signal)
      wait = Math.min(options.maxPollMs ?? 15000, wait * 1.5)
    }
    const result = `${base}/result/${encodeURIComponent(jobId)}`
    const svg = await text(fetchFn, `${result}/svg`, signal)
    if (svg.response.status === 400) {
      throw new ServiceError('R2DT found no template that matches this sequence', 'no-match')
    }
    if (!svg.response.ok || !svg.body.includes('<svg')) {
      throw new ServiceError(`R2DT did not return a diagram for job ${jobId} (${svg.response.status})`, 'http')
    }
    // the structure R2DT drew, and its template: nice to have, so failures are ignored
    const [fasta, tsv] = await Promise.all([
      text(fetchFn, `${result}/fasta`, signal).catch(() => undefined),
      text(fetchFn, `${result}/tsv`, signal).catch(() => undefined),
    ])
    const lines = fasta?.response.ok ? fasta.body.split(/\r?\n/).filter(Boolean) : []
    const fields = tsv?.response.ok ? tsv.body.trim().split('\t') : []
    return {
      jobId,
      svg: svg.body,
      sequence: lines[1],
      dotBracket: lines[2],
      template: fields[1],
      source: fields[2]?.trim(),
      jsonUrl: `${result}/json`,
    }
  })
}

// EBI's error responses are XML or HTML; keep a readable line
function errorText(body: string) {
  const description = /<description>([^<]*)<\/description>/i.exec(body)?.[1]
  return (description ?? body.replace(/<[^>]*>/g, ' ')).replace(/\s+/g, ' ').trim().slice(0, 200) || 'no reason given'
}
