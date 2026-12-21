import Plugin from '@jbrowse/core/Plugin'

import BasePairAdapterF from './BasePairAdapter'
import LinearBasePairArcDisplayF from './LinearBasePairArcDisplay'
import { basePairColor } from './color'
import { version } from './version'

import type PluginManager from '@jbrowse/core/PluginManager'

// Draws RNA base pairs as arcs over the genome. BasePairAdapter makes one
// feature per base pair (from a list of pairs, a BEDPE file, or features
// with a secondary structure); LinearBasePairArcDisplay draws each as an arc
// joining the centres of the two bases; the jexl function basePairColor
// colors the arcs by probability.
export default class RnaArcsPlugin extends Plugin {
  name = 'RnaArcsPlugin'
  version = version

  install(pluginManager: PluginManager) {
    BasePairAdapterF(pluginManager)
    LinearBasePairArcDisplayF(pluginManager)
    pluginManager.jexl.addFunction('basePairColor', basePairColor)
  }
}
