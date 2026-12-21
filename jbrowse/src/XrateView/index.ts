import { lazy } from 'react'

import ViewType from '@jbrowse/core/pluggableElementTypes/ViewType'

import stateModel from './stateModel'

import type PluginManager from '@jbrowse/core/PluginManager'

export default function XrateViewF(pluginManager: PluginManager) {
  pluginManager.addViewType(
    () =>
      new ViewType({
        name: 'XrateView',
        displayName: 'xrate phylo-grammar analysis',
        stateModel,
        // the user interface is loaded only when a view is opened
        ReactComponent: lazy(() => import('./components/XrateView')),
      }),
  )
}
