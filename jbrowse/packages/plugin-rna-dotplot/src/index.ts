import Plugin from '@jbrowse/core/Plugin'

import BasePairProbabilityAdapterF from './BasePairProbabilityAdapter'
import { withProbabilityDisplay } from './trackConfig'
import { version } from './version'

import type PluginManager from '@jbrowse/core/PluginManager'

// RNA base-pair probabilities as a rotated dot plot: an adapter that feeds
// JBrowse's own Hi-C track (HicTrack, LinearHicDisplay, HicRenderer), which
// does the drawing.
export default class RnaDotplotPlugin extends Plugin {
  name = 'RnaDotplotPlugin'
  version = version

  install(pluginManager: PluginManager) {
    BasePairProbabilityAdapterF(pluginManager)
    // give such tracks a color scale of probabilities (see trackConfig.ts)
    pluginManager.addToExtensionPoint('Core-preProcessTrackConfig', (snapshot: unknown) => withProbabilityDisplay(snapshot))
  }
}
