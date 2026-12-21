import React, { Suspense, lazy } from 'react'

import { LoadingEllipses } from '@jbrowse/core/ui'

import { structureAttributeNames } from '../config'
import { structureAttribute } from '../feature'

import type { FeatureLike } from '../feature'
import type PluginManager from '@jbrowse/core/PluginManager'

const FeatureStructurePanel = lazy(() => import('./FeatureStructurePanel'))

export interface PanelProps {
  feature: FeatureLike
  model?: unknown
}

// the panel's code is loaded when a feature with a structure is first shown
function LazyPanel(props: PanelProps) {
  return (
    <Suspense fallback={<LoadingEllipses />}>
      <FeatureStructurePanel {...props} />
    </Suspense>
  )
}

/** Adds a "Secondary structure" section to the details of features that have a structure. */
export default function FeaturePanelF(pluginManager: PluginManager) {
  pluginManager.addToExtensionPoint('Core-extraFeaturePanel', (extendee: unknown, props: Record<string, unknown>) => {
    const feature = props.feature as FeatureLike | undefined
    if (feature && structureAttribute(feature, structureAttributeNames(props.session))) {
      return { name: 'Secondary structure', Component: LazyPanel }
    }
    return extendee
  })
}
