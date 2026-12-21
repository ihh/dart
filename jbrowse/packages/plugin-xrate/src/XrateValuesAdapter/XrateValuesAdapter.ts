import { BaseFeatureDataAdapter } from '@jbrowse/core/data_adapters/BaseAdapter'
import { SimpleFeature } from '@jbrowse/core/util'
import { ObservableCreate } from '@jbrowse/core/util/rxjs'

import type { BaseOptions } from '@jbrowse/core/data_adapters/BaseAdapter'
import type { Feature } from '@jbrowse/core/util'
import type { NoAssemblyRegion } from '@jbrowse/core/util/types'

// Serves values held in the configuration as features with a score, one
// per run of equal values (so a wiggle display draws them as it would a
// bigWig).
export default class XrateValuesAdapter extends BaseFeatureDataAdapter {
  async getRefNames(_opts: BaseOptions = {}) {
    return [this.getConf('refName') as string]
  }

  getFeatures(query: NoAssemblyRegion, opts: BaseOptions = {}) {
    return ObservableCreate<Feature>(async (observer) => {
      const refName = this.getConf('refName') as string
      const start = this.getConf('start') as number
      const values = this.getConf('values') as (number | null)[]
      if (query.refName === refName) {
        const first = Math.max(0, query.start - start)
        const last = Math.min(values.length, query.end - start)
        let k = first
        while (k < last) {
          const value = values[k]
          let end = k + 1
          while (end < last && values[end] === value) end++
          if (value !== null && value !== undefined) {
            observer.next(new SimpleFeature({ uniqueId: `${this.id}-${start + k}`, refName, start: start + k, end: start + end, score: value }))
          }
          k = end
        }
      }
      observer.complete()
    }, opts.stopToken)
  }

  freeResources() {}
}
