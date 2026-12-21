// RNAcentral's precomputed secondary structure diagrams (drawn by R2DT):
// GET https://rnacentral.org/api/v1/rna/{URS}/2d/ returns JSON whose
// data.layout is an SVG and data.secondary_structure the dot-bracket.
// Only the identifier is sent.

import { deadline, guarded, ServiceError } from './net'

import type { Fetch } from './net'

export const RNACENTRAL_URL = 'https://rnacentral.org/api/v1'
const SERVICE = 'RNAcentral'

export interface RnacentralOptions {
  baseUrl?: string
  signal?: AbortSignal
  /** default 60 s */
  timeoutMs?: number
  fetch?: Fetch
}

export interface RnacentralDiagram {
  urs: string
  svg: string
  dotBracket?: string
  /** the template R2DT used, if RNAcentral says */
  template?: string
}

/** The URS identifier without a taxon suffix (URS0000759CF4_9606 -> URS0000759CF4), or undefined. */
export function normalizeUrs(id: string): string | undefined {
  const m = /^\s*(URS[0-9A-F]{10})(?:_\d+)?\s*$/i.exec(id)
  return m ? m[1]!.toUpperCase() : undefined
}

export function rnacentralPage(urs: string) {
  return `https://rnacentral.org/rna/${urs}`
}

interface Response2d {
  data?: {
    layout?: unknown
    secondary_structure?: unknown
    model_id?: unknown
    template?: unknown
  }
}

function str(v: unknown) {
  return typeof v === 'string' && v ? v : undefined
}

export async function fetchRnacentralDiagram(id: string, options: RnacentralOptions = {}): Promise<RnacentralDiagram> {
  const urs = normalizeUrs(id)
  if (!urs) {
    throw new ServiceError(`Not an RNAcentral identifier: ${id}`, 'input')
  }
  const base = (options.baseUrl ?? RNACENTRAL_URL).replace(/\/$/, '')
  const fetchFn = options.fetch ?? ((input, init) => fetch(input, init))
  const d = deadline(SERVICE, options.timeoutMs ?? 60000, options.signal)
  return guarded(SERVICE, d, async (signal) => {
    const response = await fetchFn(`${base}/rna/${urs}/2d/`, { signal, headers: { Accept: 'application/json' } })
    if (response.status === 404) {
      throw new ServiceError(`RNAcentral has no secondary structure diagram for ${urs}`, 'not-found')
    }
    if (!response.ok) {
      throw new ServiceError(`RNAcentral answered with an error (${response.status})`, 'http')
    }
    let json: Response2d
    try {
      json = (await response.json()) as Response2d
    } catch {
      throw new ServiceError('RNAcentral sent something that is not JSON', 'http')
    }
    const svg = str(json.data?.layout)
    if (!svg?.includes('<svg')) {
      throw new ServiceError(`RNAcentral has no secondary structure diagram for ${urs}`, 'not-found')
    }
    return {
      urs,
      svg,
      dotBracket: str(json.data?.secondary_structure),
      template: str(json.data?.model_id) ?? str(json.data?.template),
    }
  })
}
