import React, { Suspense, lazy } from 'react'

import { BaseCard } from '@jbrowse/core/BaseFeatureWidget/BaseFeatureDetail'
import { LoadingEllipses } from '@jbrowse/core/ui'
import { getSession } from '@jbrowse/core/util'

import { structureAttributeNames } from '../config'
import { structureAttribute } from '../feature'

import type PluginManager from '@jbrowse/core/PluginManager'
import type { FeaturePanelProps } from '@jbrowse/core/PluginManager'

const FeatureStructurePanel = lazy(() => import('./FeatureStructurePanel'))

// The "Secondary structure" card, for a feature or subfeature that has a
// structure. The panel's code is loaded when the first one is shown.
function StructureCard({ feature, model }: FeaturePanelProps) {
  return structureAttribute(feature, structureAttributeNames(getSession(model))) ? (
    <BaseCard title="Secondary structure">
      <Suspense fallback={<LoadingEllipses />}>
        <FeatureStructurePanel feature={feature} model={model} />
      </Suspense>
    </BaseCard>
  ) : null
}

/** Adds a "Secondary structure" section to the details of features that have a structure. */
export default function FeaturePanelF(pluginManager: PluginManager) {
  pluginManager.contributeToExtensionPoint('Core-extraFeaturePanel', () => StructureCard)
}
