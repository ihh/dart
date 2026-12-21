import AdapterType from '@jbrowse/core/pluggableElementTypes/AdapterType'

import configSchema from './configSchema'

import type PluginManager from '@jbrowse/core/PluginManager'

export default function BasePairAdapterF(pluginManager: PluginManager) {
  pluginManager.addAdapterType(
    () =>
      new AdapterType({
        name: 'BasePairAdapter',
        displayName: 'RNA base pairs',
        configSchema,
        adapterMetadata: {
          category: 'RNA structure',
          description: 'RNA base pairs, from a list of pairs, a BEDPE file, or features with secondary structures',
        },
        getAdapterClass: () => import('./BasePairAdapter').then((m) => m.default),
      }),
  )
}
