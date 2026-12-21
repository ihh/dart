import Plugin from '@jbrowse/core/Plugin'

import BasePairAdapterF from './BasePairAdapter'
import { basePairColor } from './color'
import { version } from './version'

import type PluginManager from '@jbrowse/core/PluginManager'

// Draws RNA base pairs as arcs over the genome. It adds no display of its
// own: BasePairAdapter makes one feature per base pair, in the form that
// JBrowse's LinearPairedArcDisplay draws (a feature with a mate), and the
// jexl function basePairColor colors the arcs by probability.
export default class RnaArcsPlugin extends Plugin {
  name = 'RnaArcsPlugin'
  version = version

  install(pluginManager: PluginManager) {
    BasePairAdapterF(pluginManager)
    pluginManager.jexl.addFunction('basePairColor', basePairColor)
  }
}
