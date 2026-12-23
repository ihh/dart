import { BaseFeatureDataAdapter, cachedSetup, isFeatureAdapter } from '@jbrowse/core/data_adapters/BaseAdapter'
import { SimpleFeature, fetchAndMaybeUnzipText } from '@jbrowse/core/util'
import { openLocation } from '@jbrowse/core/util/io'
import { ObservableCreate } from '@jbrowse/core/util/rxjs'

import { structureGenomePairs } from '../notation'
import { type BasePair, basePairFeatureData, inlinePairs, parseBedpe } from '../pairs'

import type { BaseOptions } from '@jbrowse/core/data_adapters/BaseAdapter'
import type { Feature, Region } from '@jbrowse/core/util'

interface Identified {
  pair: BasePair
  id: string
}

// the pairs on one sequence, sorted by i, and the longest span (j - i), so
// that a query need only look at pairs with i in [start - maxSpan, end)
interface RefPairs {
  pairs: Identified[]
  maxSpan: number
}

// rxjs is not among the modules JBrowse shares with plugins, so a
// subadapter's features are collected without it (rather than bundling it)
interface Observed<T> {
  subscribe(observer: { next: (value: T) => void; error: (e: unknown) => void; complete: () => void }): unknown
}

function collect<T>(observable: Observed<T>) {
  return new Promise<T[]>((resolve, reject) => {
    const values: T[] = []
    observable.subscribe({ next: (v) => values.push(v), error: reject, complete: () => resolve(values) })
  })
}

// attribute names: SimpleFeature has tags(), other features at least toJSON()
function attributeNames(feature: Feature) {
  const tags = (feature as { tags?: () => string[] }).tags
  return typeof tags === 'function' ? tags.call(feature) : Object.keys(feature.toJSON())
}

function overlaps(pair: BasePair, query: Region) {
  return pair.i < query.end && pair.j + 1 > query.start
}

// One feature per base pair (start = i, end = j + 1), from inline pairs, a
// BEDPE file, and the secondary structures of a subadapter's features.
export default class BasePairAdapter extends BaseFeatureDataAdapter {
  static capabilities = ['getFeatures', 'getRefNames']

  // the inline and BEDPE pairs, read once. JBrowse's own memo rather than a
  // promise of our own: it gives the read a signal of its own, which aborts
  // only once every caller waiting on it has, so one cancelled request cannot
  // fail another that was not cancelled, and it clears itself on a failed read
  // so the next request retries.
  private load = cachedSetup({ setup: (opts: BaseOptions) => this.read(opts) })

  // read from the configuration once, not per pair: an adapter is remade
  // when its configuration changes
  private cachedOptions?: { minProbability: number; structureAttributes: string[] }

  private get options() {
    if (!this.cachedOptions) {
      this.cachedOptions = {
        minProbability: Number(this.getConf('minProbability')) || 0,
        structureAttributes: (this.getConf('structureAttributes') as string[]).map((a) => a.toLowerCase()),
      }
    }
    return this.cachedOptions
  }

  private keep(pair: BasePair) {
    return pair.p === undefined || pair.p >= this.options.minProbability
  }

  private async read(opts?: BaseOptions) {
    const all: Identified[] = inlinePairs(this.getConf('pairs'), this.getConf('refName')).map((pair, n) => ({
      pair,
      id: `${this.id}-pairs-${n}`,
    }))
    const location = this.getConf('pairsLocation')
    if (location && (location.uri || location.localPath || location.blobId || location.handleId)) {
      const text = await fetchAndMaybeUnzipText(openLocation(location, this.pluginManager), opts)
      parseBedpe(text).forEach((pair, n) => all.push({ pair, id: `${this.id}-bedpe-${n}` }))
    }
    const byRef = new Map<string, RefPairs>()
    for (const entry of all) {
      if (!this.keep(entry.pair)) continue
      let ref = byRef.get(entry.pair.refName)
      if (!ref) byRef.set(entry.pair.refName, (ref = { pairs: [], maxSpan: 0 }))
      ref.pairs.push(entry)
      ref.maxSpan = Math.max(ref.maxSpan, entry.pair.j - entry.pair.i)
    }
    for (const ref of byRef.values()) ref.pairs.sort((a, b) => a.pair.i - b.pair.i)
    return byRef
  }

  private async subadapter() {
    const config = this.getConf('subadapter')
    if (!config || !this.getSubAdapter) return undefined
    const { dataAdapter } = await this.getSubAdapter(config)
    if (!isFeatureAdapter(dataAdapter)) throw new Error('the subadapter of BasePairAdapter must be a feature adapter')
    return dataAdapter
  }

  // the structure of a feature, from the first structure attribute it has
  private structureOf(feature: Feature) {
    const tags = attributeNames(feature)
    for (const name of this.options.structureAttributes) {
      const tag = tags.find((t) => t.toLowerCase() === name)
      if (tag === undefined) continue
      let value = feature.get(tag)
      // a GFF3 parser splits attribute values at commas, which WUSS uses
      if (Array.isArray(value)) value = value.join(',')
      if (typeof value === 'string' && value.trim()) return value
    }
    return undefined
  }

  private structurePairs(feature: Feature, pairs: Identified[]) {
    const structure = this.structureOf(feature)
    if (structure !== undefined) {
      const refName = feature.get('refName') as string
      const start = feature.get('start') as number
      const end = feature.get('end') as number
      const strand = feature.get('strand') as number | undefined
      const name = (feature.get('name') ?? feature.get('id')) as string | undefined
      let positions: Array<[number, number]>
      try {
        positions = structureGenomePairs(structure, start, end, strand)
      } catch (e) {
        const message = e instanceof Error ? e.message : String(e)
        throw new Error(`${name ?? 'feature'} (${refName}:${start + 1}-${end}): ${message}`)
      }
      for (const [i, j] of positions) {
        pairs.push({
          pair: { refName, i, j, strand: strand === -1 || strand === 1 ? strand : undefined, source: name },
          id: `${this.id}-${feature.id()}-${i}-${j}`,
        })
      }
    }
    // a structure may be on a subfeature (say, the ncRNA of a gene)
    for (const sub of (feature.get('subfeatures') as Feature[] | undefined) ?? []) {
      this.structurePairs(sub, pairs)
    }
  }

  async getRefNames(opts: BaseOptions = {}) {
    const [loaded, sub] = await Promise.all([this.load(opts), this.subadapter()])
    const names = new Set(loaded.keys())
    for (const name of (await sub?.getRefNames(opts)) ?? []) names.add(name)
    return [...names]
  }

  getFeatures(query: Region, opts: BaseOptions = {}) {
    return ObservableCreate<Feature>(async (observer) => {
      const emit = ({ pair, id }: Identified) => {
        observer.next(new SimpleFeature(basePairFeatureData(pair, id)))
      }

      const ref = (await this.load(opts)).get(query.refName)
      if (ref) {
        // first pair with i >= query.start - maxSpan (pairs before it end before the query)
        let lo = 0
        let hi = ref.pairs.length
        while (lo < hi) {
          const mid = (lo + hi) >> 1
          if (ref.pairs[mid]!.pair.i < query.start - ref.maxSpan) lo = mid + 1
          else hi = mid
        }
        for (let k = lo; k < ref.pairs.length && ref.pairs[k]!.pair.i < query.end; k++) {
          if (overlaps(ref.pairs[k]!.pair, query)) emit(ref.pairs[k]!)
        }
      }

      const sub = await this.subadapter()
      if (sub) {
        const pairs: Identified[] = []
        for (const feature of await collect<Feature>(sub.getFeatures(query, opts))) {
          this.structurePairs(feature, pairs)
        }
        for (const entry of pairs) {
          if (this.keep(entry.pair) && overlaps(entry.pair, query)) emit(entry)
        }
      }
      observer.complete()
    }, opts.signal)
  }

  freeResources() {}
}
