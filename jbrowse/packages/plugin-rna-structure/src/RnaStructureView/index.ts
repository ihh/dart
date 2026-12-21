import { lazy } from 'react'

import ViewType from '@jbrowse/core/pluggableElementTypes/ViewType'

import stateModel from './model'

import type PluginManager from '@jbrowse/core/PluginManager'

export default function RnaStructureViewF(pluginManager: PluginManager) {
  pluginManager.addViewType(
    () =>
      new ViewType({
        name: 'RnaStructureView',
        displayName: 'RNA secondary structure',
        stateModel,
        // the user interface is loaded only when a view is opened
        ReactComponent: lazy(() => import('./components/RnaStructureView')),
      }),
  )
}
