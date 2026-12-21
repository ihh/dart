import Plugin from '@jbrowse/core/Plugin'
import { isAbstractMenuManager } from '@jbrowse/core/util'

import { configSchema, PLUGIN_NAME } from './config'
import FeaturePanelF from './FeaturePanel'
import RnaStructureViewF from './RnaStructureView'
import { version } from './version'

import type PluginManager from '@jbrowse/core/PluginManager'
import type { AbstractSessionModel } from '@jbrowse/core/util'

// Draws RNA secondary structures:
//  - a "Secondary structure" section in the details of features that carry
//    a structure (Core-extraFeaturePanel)
//  - RnaStructureView, a larger diagram with a choice of renderer, opened
//    from that section or from Add → RNA secondary structure
export default class RnaStructurePlugin extends Plugin {
  name = PLUGIN_NAME
  version = version
  configurationSchema = configSchema

  install(pluginManager: PluginManager) {
    RnaStructureViewF(pluginManager)
    FeaturePanelF(pluginManager)
  }

  configure(pluginManager: PluginManager) {
    // no menus in RPC workers, or in embedded views
    if (isAbstractMenuManager(pluginManager.rootModel)) {
      pluginManager.rootModel.appendToMenu('Add', {
        label: 'RNA secondary structure',
        onClick: (session: AbstractSessionModel) => {
          session.addView('RnaStructureView', { editing: true })
        },
      })
    }
  }
}
