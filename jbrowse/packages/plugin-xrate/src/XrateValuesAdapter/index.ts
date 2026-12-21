import AdapterType from '@jbrowse/core/pluggableElementTypes/AdapterType'

import configSchema from './configSchema'

import type PluginManager from '@jbrowse/core/PluginManager'

export default function XrateValuesAdapterF(pluginManager: PluginManager) {
  pluginManager.addAdapterType(
    () =>
      new AdapterType({
        name: 'XrateValuesAdapter',
        displayName: 'xrate analysis values',
        configSchema,
        getAdapterClass: () => import('./XrateValuesAdapter').then((r) => r.default),
      }),
  )
}
