import { BaseFeatureDataAdapter } from '@jbrowse/core/data_adapters/BaseAdapter'
import { SimpleFeature } from '@jbrowse/core/util'
import { openLocation } from '@jbrowse/core/util/io'
import { ObservableCreate } from '@jbrowse/core/util/rxjs'

import { type BasePair, PairIndex, RESOLUTIONS, contactMatrices, parseBedpe, parseDotPlot, readPairs } from '../basePairs'

import type { BaseOptions } from '@jbrowse/core/data_adapters/BaseAdapter'
import type { Feature } from '@jbrowse/core/util'
import type { Region } from '@jbrowse/core/util/types'

interface ContactOptions extends BaseOptions {
  // the bin size in bp, one of the header's resolutions: the display picks it
  // from the zoom and its "Finer"/"Coarser" menu items
  resolution: number
}

// Pairs have no normalization to choose between, and Hi-C's name for that is
// NONE.
const NORMALIZATION = 'NONE'

// Serves base pairs to JBrowse's Hi-C track (HicTrack, LinearHicDisplay) as a
// contact matrix whose values are probabilities: getHeader and
// getMultiRegionContactRecords are what that display asks of its adapter.
export default class BasePairProbabilityAdapter extends BaseFeatureDataAdapter {
  private loaded?: Promise<Map<string, PairIndex>>

  private load() {
    if (!this.loaded) {
      this.loaded = this.readAll()
      this.loaded.catch(() => {
        this.loaded = undefined
      })
    }
    return this.loaded
  }

  private async readLocation(slot: string) {
    const location = this.getConf(slot)
    if (location && (location.uri || location.localPath || location.blobId || location.handleId)) {
      return (await openLocation(location, this.pluginManager).readFile('utf8')) as string
    }
    return undefined
  }

  private async readAll() {
    const refName: string = this.getConf('refName')
    const minProbability: number = this.getConf('minProbability')
    const byRef = new Map<string, BasePair[]>()
    const add = (ref: string, pairs: BasePair[]) => {
      if (!pairs.length) return
      if (!ref) throw new Error('BasePairProbabilityAdapter: set refName, the reference sequence the pairs are on')
      byRef.set(ref, [...(byRef.get(ref) ?? []), ...pairs])
    }

    add(refName, readPairs(this.getConf('pairs')))
    const [bedpe, dotPlot] = await Promise.all([this.readLocation('pairsLocation'), this.readLocation('dotPlotLocation')])
    if (bedpe !== undefined) {
      for (const [ref, pairs] of parseBedpe(bedpe)) {
        // with refName set, the track shows only that sequence's pairs
        if (!refName || ref === refName) add(ref, pairs)
      }
    }
    if (dotPlot !== undefined) {
      add(refName, parseDotPlot(dotPlot, this.getConf('start') - 1))
    }

    const indexed = new Map<string, PairIndex>()
    for (const [ref, pairs] of byRef) {
      // a pair of probability 0 would be drawn transparent, but still found
      // by the display's mouseover
      indexed.set(ref, new PairIndex(pairs.filter(({ p }) => p > 0 && p >= minProbability)))
    }
    return indexed
  }

  async getRefNames(_opts: BaseOptions = {}) {
    const refNames = new Set((await this.load()).keys())
    const refName: string = this.getConf('refName')
    if (refName) refNames.add(refName)
    return [...refNames]
  }

  // What LinearHicDisplay reads before it fetches anything (CoreGetInfo): the
  // bin sizes and normalizations on offer.
  async getHeader(_opts: BaseOptions = {}) {
    await this.load()
    return { norms: [NORMALIZATION], resolutions: RESOLUTIONS }
  }

  async getMultiRegionContactRecords(regions: Region[], { resolution }: ContactOptions) {
    const pairs = contactMatrices(await this.load(), regions, resolution).map((matrix) => ({
      ...matrix,
      appliedNormalization: NORMALIZATION,
    }))
    return {
      pairs,
      numContacts: pairs.reduce((total, { counts }) => total + counts.length, 0),
      appliedNormalizations: [NORMALIZATION],
    }
  }

  // Each pair as a feature from i to j (the HicTrack does not use these; they
  // serve JBrowse's generic feature machinery, e.g. exporting).
  getFeatures(region: Region, opts: BaseOptions = {}) {
    return ObservableCreate<Feature>(async (observer) => {
      const index = (await this.load()).get(region.refName)
      if (index) {
        for (const { i, j, p } of index.overlapping(region.start, region.end)) {
          observer.next(
            new SimpleFeature({
              uniqueId: `${this.id}-${i}-${j}`,
              refName: region.refName,
              start: i,
              end: j + 1,
              type: 'base_pair',
              name: `${i + 1}-${j + 1}`,
              score: p,
            }),
          )
        }
      }
      observer.complete()
    }, opts.signal)
  }

  freeResources() {}
}
