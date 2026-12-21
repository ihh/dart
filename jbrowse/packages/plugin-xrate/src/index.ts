import Plugin from '@jbrowse/core/Plugin'
import { isAbstractMenuManager } from '@jbrowse/core/util'

import XrateAdapterF from './XrateAdapter'
import XrateViewF from './XrateView'
import { version } from './version'
import './xrateBase'

import type PluginManager from '@jbrowse/core/PluginManager'
import type { AbstractSessionModel } from '@jbrowse/core/util'

// Runs xrate (phylogenetic grammars, compiled to WebAssembly) in JBrowse:
//  - XrateView, an interactive panel (Add → xrate phylo-grammar analysis)
//  - XrateAdapter, which shows an xrate annotation of an alignment as a
//    track on the reference genome
export default class XratePlugin extends Plugin {
  name = 'XratePlugin'
  version = version

  install(pluginManager: PluginManager) {
    XrateAdapterF(pluginManager)
    XrateViewF(pluginManager)
  }

  configure(pluginManager: PluginManager) {
    // no menus in RPC workers, or in embedded views
    if (isAbstractMenuManager(pluginManager.rootModel)) {
      pluginManager.rootModel.appendToMenu('Add', {
        label: 'xrate phylo-grammar analysis',
        onClick: (session: AbstractSessionModel) => {
          session.addView('XrateView', {})
        },
      })
    }
  }
}
