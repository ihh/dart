import Plugin from '@jbrowse/core/Plugin'
import { isAbstractMenuManager } from '@jbrowse/core/util'

import { nextcladeAlignmentSource } from './aligner/nextcladeSource'
import { ANALYSES } from './analyses'
import { registerAlignmentSource } from './core/alignmentSource'
import { registerTreeSource } from './core/treeSource'
import { fastTreeSource } from './tree/fastTreeSource'
import XrateAdapterF from './XrateAdapter'
import XrateAnalysisViewF from './XrateAnalysisView'
import installMenus from './menus'
import XrateValuesAdapterF from './XrateValuesAdapter'
import XrateViewF from './XrateView'
import { version } from './version'
import './alignerBase'
import './fastTreeBase'
import './grammarsBase'
import './xrateBase'

import type PluginManager from '@jbrowse/core/PluginManager'
import type { AbstractSessionModel } from '@jbrowse/core/util'

// Runs xrate (phylogenetic grammars, compiled to WebAssembly) in JBrowse:
//  - XrateAnalysisView, which runs one of the built-in analyses (Add →
//    xrate analyses → ...) and adds its results as tracks
//  - XrateView, an interactive panel for any grammar and options
//  - XrateAdapter, which shows an xrate annotation of an alignment as a
//    track on the reference genome
//  - XrateValuesAdapter, which holds an analysis's per-position values
export default class XratePlugin extends Plugin {
  name = 'XratePlugin'
  version = version

  install(pluginManager: PluginManager) {
    registerAlignmentSource(nextcladeAlignmentSource())
    // asked for a topology only when its WebAssembly is in this build, and
    // the analyses fall back to xrate's own neighbor-joining when it is not
    registerTreeSource(fastTreeSource)
    XrateAdapterF(pluginManager)
    XrateValuesAdapterF(pluginManager)
    XrateViewF(pluginManager)
    XrateAnalysisViewF(pluginManager)
    // the rubber-band and feature menus, which open an analysis on a region
    installMenus(pluginManager)
  }

  configure(pluginManager: PluginManager) {
    // no menus in RPC workers, or in embedded views
    if (isAbstractMenuManager(pluginManager.rootModel)) {
      pluginManager.rootModel.appendToMenu('Add', {
        label: 'xrate analyses',
        subMenu: [
          ...ANALYSES.map((analysis) => ({
            label: analysis.name,
            onClick: (session: AbstractSessionModel) => {
              session.addView('XrateAnalysisView', { analysisId: analysis.id })
            },
          })),
          {
            label: 'Any grammar (xrate phylo-grammar analysis)',
            onClick: (session: AbstractSessionModel) => {
              session.addView('XrateView', {})
            },
          },
        ],
      })
    }
  }
}
