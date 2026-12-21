import { BaseFeatureDataAdapter } from '@jbrowse/core/data_adapters/BaseAdapter'
import { SimpleFeature } from '@jbrowse/core/util'
import { openLocation } from '@jbrowse/core/util/io'
import { ObservableCreate } from '@jbrowse/core/util/rxjs'

import { type XrateTrackSettings, runXrateHere, trackFeatures, xrateJob } from '../xrate'

import type { GenomeFeature } from '../core/annotations'
import type { BaseOptions } from '@jbrowse/core/data_adapters/BaseAdapter'
import type { Feature } from '@jbrowse/core/util'
import type { NoAssemblyRegion } from '@jbrowse/core/util/types'

interface Loaded {
  refName: string
  features: GenomeFeature[]
}

// Runs xrate once, when the track is first drawn (in JBrowse's RPC worker),
// and serves the features of the chosen annotation.
export default class XrateAdapter extends BaseFeatureDataAdapter {
  private loaded?: Promise<Loaded>

  private load() {
    if (!this.loaded) {
      this.loaded = this.run()
      this.loaded.catch(() => {
        this.loaded = undefined
      })
    }
    return this.loaded
  }

  private async readText(locationSlot: string, textSlot: string) {
    const location = this.getConf(locationSlot)
    if (location && (location.uri || location.localPath || location.blobId)) {
      return (await openLocation(location, this.pluginManager).readFile('utf8')) as string
    }
    return this.getConf(textSlot) as string
  }

  private async run(): Promise<Loaded> {
    const [alignment, grammar] = await Promise.all([
      this.readText('alignmentLocation', 'alignment'),
      this.readText('grammarLocation', 'grammar'),
    ])
    const settings: XrateTrackSettings = {
      alignment,
      grammar,
      preset: this.getConf('preset'),
      args: this.getConf('arguments'),
      annotation: this.getConf('annotation'),
      referenceRow: this.getConf('referenceRow'),
      refName: this.getConf('refName'),
      start: this.getConf('start'),
      reverse: this.getConf('reverse'),
    }
    const result = await runXrateHere(xrateJob(settings))
    const { refName, features } = trackFeatures(settings, result, this.id)
    features.sort((a, b) => a.start - b.start)
    return { refName, features }
  }

  async getRefNames(_opts: BaseOptions = {}) {
    return [(await this.load()).refName]
  }

  getFeatures(query: NoAssemblyRegion, opts: BaseOptions = {}) {
    return ObservableCreate<Feature>(async (observer) => {
      const { refName, features } = await this.load()
      if (query.refName === refName) {
        for (const feature of features) {
          if (feature.start >= query.end) break
          if (feature.end > query.start) {
            observer.next(new SimpleFeature({ ...feature, uniqueId: feature.uniqueId }))
          }
        }
      }
      observer.complete()
    }, opts.stopToken)
  }

  freeResources() {}
}
