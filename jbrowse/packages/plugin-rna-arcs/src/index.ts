import Plugin from '@jbrowse/core/Plugin'

import BasePairAdapterF from './BasePairAdapter'
import { withBasePairDisplay } from './trackConfig'
import { version } from './version'

import type PluginManager from '@jbrowse/core/PluginManager'

// Draws RNA base pairs as arcs over the genome. BasePairAdapter makes one
// feature per base pair (from a list of pairs, a BEDPE file, or features
// with a secondary structure), and JBrowse's own LinearMarkDisplay draws each
// as a link between the centres of the two bases, shaded by probability.
export default class RnaArcsPlugin extends Plugin {
  name = 'RnaArcsPlugin'
  version = version

  install(pluginManager: PluginManager) {
    BasePairAdapterF(pluginManager)
    pluginManager.addToExtensionPoint('Core-preProcessTrackConfig', withBasePairDisplay)
  }
}
