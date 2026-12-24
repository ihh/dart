// Coding sequence read from a feature track of the session, for an analysis
// that can hold itself to a reading frame it is told (core/annotations.ts).

import { getAdapter } from '@jbrowse/core/data_adapters/dataAdapterCache'

import type PluginManager from '@jbrowse/core/PluginManager'
import type { CodingRegion } from '../core/annotations'

// The types a CDS goes by. A track may hold the coding sequence as features of
// its own or as the subfeatures of a transcript, so both are looked for.
const CDS_TYPES = new Set(['CDS', 'cds', 'coding_sequence'])

export interface FeatureLike {
  get(field: string): unknown
}

// A track's configuration, as the session holds it. Read as a plain object, as
// the result tracks are: a configuration node answers its slots by name.
interface TrackConf {
  trackId?: string
  type?: string
  name?: string
  adapter?: unknown
}

interface SessionLike {
  tracks?: unknown[]
  sessionTracks?: unknown[]
}

function confs(session: SessionLike): TrackConf[] {
  return [...(session.tracks ?? []), ...(session.sessionTracks ?? [])] as unknown as TrackConf[]
}

// Every CDS at or under a feature, since a gene track nests them under
// transcripts and a plain annotation track does not.
function codingParts(feature: FeatureLike, into: CodingRegion[]) {
  if (CDS_TYPES.has(String(feature.get('type') ?? ''))) {
    const start = Number(feature.get('start'))
    const end = Number(feature.get('end'))
    if (Number.isFinite(start) && Number.isFinite(end) && end > start) {
      const phase = Number(feature.get('phase'))
      into.push({
        start,
        end,
        // GFF3's phase counts the bases to skip to reach the next codon, so the
        // codon position of the first base is what remains of a codon after it
        phase: Number.isFinite(phase) && phase > 0 ? (3 - phase) % 3 : 0,
        strand: Number(feature.get('strand')) < 0 ? -1 : 1,
      })
    }
  }
  const children = feature.get('subfeatures')
  if (Array.isArray(children)) for (const child of children) codingParts(child as FeatureLike, into)
}

export interface TrackChoice {
  trackId: string
  name: string
}

// The feature tracks of the session, for the view to offer. A results track of
// one of our own runs is never the annotation, so it is left out.
export function featureTracks(session: SessionLike): TrackChoice[] {
  return confs(session)
    .filter((conf) => conf.trackId && !conf.trackId.startsWith('xrate-') && /FeatureTrack/.test(String(conf.type ?? '')))
    .map((conf) => ({ trackId: conf.trackId!, name: conf.name || conf.trackId! }))
}

// Everything a feature adapter answers for a region, collected. The adapter
// returns an observable, and this is its one use in the plugin, so it is
// subscribed to here rather than through a library.
function collect(observable: unknown): Promise<FeatureLike[]> {
  return new Promise((resolve, reject) => {
    const features: FeatureLike[] = []
    const subscribe = (observable as { subscribe?: unknown }).subscribe
    if (typeof subscribe !== 'function') {
      reject(new Error('the track\'s adapter answered nothing that can be read'))
      return
    }
    subscribe.call(observable, {
      next: (feature: FeatureLike) => features.push(feature),
      error: (error: unknown) => reject(error instanceof Error ? error : new Error(String(error))),
      complete: () => resolve(features),
    })
  })
}

// The coding sequence a list of features holds, longest first, so that where
// two reading frames overlap, as they do in a compact viral genome, the longer
// one wins the columns they share.
export function codingRegionsOf(features: FeatureLike[]): CodingRegion[] {
  const found: CodingRegion[] = []
  for (const feature of features) codingParts(feature, found)
  return found.sort((a, b) => b.end - b.start - (a.end - a.start))
}

// The coding sequence a track reports over a region. A track that holds no CDS
// there gives an empty list, which leaves the run unconstrained rather than
// failing it; a track that is not in the session, or cannot be read, throws,
// since the reader asked for it by name.
export async function codingRegions(
  session: SessionLike,
  pluginManager: PluginManager,
  trackId: string,
  region: { refName: string; start: number; end: number; assemblyName?: string },
): Promise<CodingRegion[]> {
  const conf = confs(session).find((c) => c.trackId === trackId)
  if (!conf) throw new Error(`the session has no track "${trackId}"`)
  const { dataAdapter } = await getAdapter(pluginManager, trackId, conf.adapter as never)
  return codingRegionsOf(await collect((dataAdapter as { getFeatures: (r: unknown) => unknown }).getFeatures(region)))
}
