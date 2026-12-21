import { lazy } from 'react'

import ViewType from '@jbrowse/core/pluggableElementTypes/ViewType'

import stateModel from './stateModel'

import type PluginManager from '@jbrowse/core/PluginManager'

export default function XrateAnalysisViewF(pluginManager: PluginManager) {
  pluginManager.addViewType(
    () =>
      new ViewType({
        name: 'XrateAnalysisView',
        displayName: 'xrate analysis',
        stateModel,
        ReactComponent: lazy(() => import('./components/AnalysisView')),
      }),
  )
}
