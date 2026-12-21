import AdapterType from '@jbrowse/core/pluggableElementTypes/AdapterType'

import configSchema from './configSchema'

import type PluginManager from '@jbrowse/core/PluginManager'

export default function BasePairProbabilityAdapterF(pluginManager: PluginManager) {
  pluginManager.addAdapterType(
    () =>
      new AdapterType({
        name: 'BasePairProbabilityAdapter',
        displayName: 'RNA base-pair probabilities',
        configSchema,
        adapterMetadata: {
          category: 'RNA secondary structure',
          description: 'RNA base pairs and their probabilities, shown by a Hi-C track as a rotated dot plot',
        },
        getAdapterClass: () => import('./BasePairProbabilityAdapter').then((m) => m.default),
      }),
  )
}
