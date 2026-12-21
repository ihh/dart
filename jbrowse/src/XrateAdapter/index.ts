import AdapterType from '@jbrowse/core/pluggableElementTypes/AdapterType'

import configSchema from './configSchema'

import type PluginManager from '@jbrowse/core/PluginManager'

export default function XrateAdapterF(pluginManager: PluginManager) {
  pluginManager.addAdapterType(
    () =>
      new AdapterType({
        name: 'XrateAdapter',
        displayName: 'xrate phylo-grammar annotation',
        configSchema,
        adapterMetadata: {
          category: 'Multiple alignments',
          description: 'Annotation of a multiple alignment by an xrate phylo-grammar, mapped to the genome',
        },
        getAdapterClass: () => import('./XrateAdapter').then((m) => m.default),
      }),
  )
}
