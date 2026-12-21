import { lazy } from 'react'

import { ConfigurationReference, ConfigurationSchema } from '@jbrowse/core/configuration'
import { DisplayType } from '@jbrowse/core/pluggableElementTypes'
import { getContainingTrack, getContainingView, getSession, isSelectionContainer, isSessionModelWithWidgets } from '@jbrowse/core/util'
import { types } from '@jbrowse/mobx-state-tree'

import type { BasePairArcDisplayModel } from './types'
import type PluginManager from '@jbrowse/core/PluginManager'
import type { Feature } from '@jbrowse/core/util'
import type { IAnyModelType } from '@jbrowse/mobx-state-tree'

// Arcs between the centres of paired bases, in a FeatureTrack.
//
// It is JBrowse's LinearPairedArcDisplay (which fetches the features of the
// whole view and draws them as SVG, so arcs whose bases are both out of view
// are still drawn, each as tall as half its width up to the track's height)
// with two changes for base pairs:
// - an arc joins the centres of the two bases (LinearPairedArcDisplay joins
//   their left edges, right for the breakends of structural variants, which
//   lie between bases, but half a base off for base pairs);
// - it belongs to FeatureTrack, and a click opens the ordinary feature
//   details (not the variant details, with their "mate" section).
//
// Its state model and configuration extend LinearPairedArcDisplay's, taken
// from the plugin manager when display types are created (JBrowse's own
// plugins create theirs before plugins loaded at run time).
export default function LinearBasePairArcDisplayF(pluginManager: PluginManager) {
  pluginManager.addDisplayType(() => {
    const base = pluginManager.getDisplayType('LinearPairedArcDisplay')
    if (!base) throw new Error('LinearBasePairArcDisplay needs JBrowse\'s LinearPairedArcDisplay (the "arc" plugin)')
    const configSchema = ConfigurationSchema(
      'LinearBasePairArcDisplay',
      {
        color: {
          type: 'color',
          description: 'the color of an arc: by default, a shade of blue that darkens with the pair\'s probability (its score)',
          defaultValue: 'jexl:basePairColor(feature)',
          contextVariable: ['feature'],
        },
      },
      { baseConfiguration: base.configSchema, explicitlyTyped: true },
    )
    const stateModel = types
      .compose(
        'LinearBasePairArcDisplay',
        base.stateModel as IAnyModelType,
        types.model({
          type: types.literal('LinearBasePairArcDisplay'),
          configuration: ConfigurationReference(configSchema),
        }),
      )
      .actions((self) => ({
        selectFeature(feature: Feature) {
          const session = getSession(self)
          if (isSessionModelWithWidgets(session)) {
            const widget = session.addWidget('BaseFeatureWidget', 'baseFeature', {
              view: getContainingView(self),
              track: getContainingTrack(self),
              featureData: feature.toJSON(),
            })
            session.showWidget(widget)
          }
          if (isSelectionContainer(session)) session.setSelection(feature)
        },
        async renderSvg() {
          const { renderBasePairArcsSvg } = await import('./renderSvg')
          return renderBasePairArcsSvg(self as unknown as BasePairArcDisplayModel)
        },
      }))
    return new DisplayType({
      name: 'LinearBasePairArcDisplay',
      displayName: 'Base pairs (arcs)',
      helpText: 'Arcs joining paired bases, colored by the probability of each pair',
      configSchema,
      stateModel,
      trackType: 'FeatureTrack',
      viewType: 'LinearGenomeView',
      ReactComponent: lazy(() => import('./BasePairArcs')),
    })
  })
}
