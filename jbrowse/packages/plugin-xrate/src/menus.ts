// Starting an analysis from the genome: a stretch selected with the rubber
// band, or one feature of a track. Both put the same thing on the menu, which
// opens an analysis view already restricted to that stretch, or restricts one
// that is open.
//
// JBrowse offers no extension point for either menu, so this reaches them
// through Core-extendPluggableElement, which hands over the pluggable element
// before its state model is used: the model's own rubberBandMenuItems and
// contextMenuItems are wrapped, and the plugin's items are appended to
// whatever they return.

import { getSession } from '@jbrowse/core/util'

import { ANALYSES } from './analyses'

import type PluginManager from '@jbrowse/core/PluginManager'
import type { AbstractSessionModel } from '@jbrowse/core/util'
import type { MenuItem } from '@jbrowse/core/ui'

// The session a node belongs to, or nothing when it is not in one.
function getSessionOf(self: unknown): AbstractSessionModel | undefined {
  try {
    return getSession(self) as unknown as AbstractSessionModel
  } catch {
    return undefined
  }
}

interface Region {
  refName: string
  start: number
  end: number
}

interface AnalysisViewLike {
  id: string
  type: string
  displayName?: string
  analysisId?: string
  setRegion?: (region?: Region) => void
}

// The analysis views open in this session, which a region can be sent to.
function analysisViews(session: AbstractSessionModel) {
  return (session.views as unknown as AnalysisViewLike[]).filter((view) => view.type === 'XrateAnalysisView')
}

function viewLabel(view: AnalysisViewLike) {
  const analysis = ANALYSES.find((a) => a.id === view.analysisId)
  return view.displayName || analysis?.name || 'xrate analysis'
}

// What a region offers: a new view per analysis, and any view already open.
export function regionMenuItems(session: AbstractSessionModel, region: () => Region | undefined): MenuItem[] {
  const open = analysisViews(session)
  return [
    {
      label: 'Run an xrate analysis here',
      subMenu: [
        ...ANALYSES.map((analysis) => ({
          label: analysis.name,
          onClick: () => {
            const here = region()
            if (!here) return
            session.addView('XrateAnalysisView', {
              analysisId: analysis.id,
              refName: here.refName,
              regionRefName: here.refName,
              regionStart: here.start,
              regionEnd: here.end,
            })
          },
        })),
        ...(open.length
          ? [
              { type: 'divider' as const },
              ...open.map((view) => ({
                label: `Use this region in ${viewLabel(view)}`,
                onClick: () => {
                  const here = region()
                  if (here) view.setRegion?.(here)
                },
              })),
            ]
          : []),
      ],
    },
  ]
}

type Offset = { refName: string; coord: number } | undefined
type WithRubberBand = { leftOffset?: Offset; rightOffset?: Offset; rubberBandMenuItems: () => MenuItem[] }
type Feature = { get: (field: string) => unknown }
type WithContextMenu = { contextMenuFeature?: Feature; contextMenuItems: () => MenuItem[] }

// The stretch a rubber-band selection covers, as a 0-based region.
export function rubberBandRegion(self: WithRubberBand): Region | undefined {
  const left = self.leftOffset
  const right = self.rightOffset
  if (!left || !right || left.refName !== right.refName) return undefined
  const start = Math.min(left.coord, right.coord)
  const end = Math.max(left.coord, right.coord)
  // the offsets are 1-based positions of the bases under the handles
  return end > start ? { refName: left.refName, start: start - 1, end } : undefined
}

// The stretch a feature covers.
export function featureRegion(feature?: Feature): Region | undefined {
  if (!feature) return undefined
  const refName = feature.get('refName')
  const start = feature.get('start')
  const end = feature.get('end')
  if (typeof refName !== 'string' || typeof start !== 'number' || typeof end !== 'number') return undefined
  return end > start ? { refName, start, end } : undefined
}

export default function installMenus(pluginManager: PluginManager) {
  pluginManager.addToExtensionPoint('Core-extendPluggableElement', (element: unknown) => {
    const pluggable = element as { name?: string; stateModel?: { views: (fn: unknown) => unknown } }
    const name = pluggable.name
    const model = pluggable.stateModel
    if (!name || !model?.views) return element

    if (name === 'LinearGenomeView') {
      pluggable.stateModel = model.views((self: WithRubberBand & { session?: AbstractSessionModel }) => {
        const superItems = self.rubberBandMenuItems
        return {
          rubberBandMenuItems(): MenuItem[] {
            const items = superItems()
            const region = rubberBandRegion(self)
            if (!region) return items
            const session = getSessionOf(self)
            return session ? [...items, { type: 'divider' as const }, ...regionMenuItems(session, () => region)] : items
          },
        }
      }) as typeof model
      return element
    }

    // every linear display that carries a feature context menu
    if (/^Linear.*Display$/.test(name)) {
      pluggable.stateModel = model.views((self: WithContextMenu) => {
        const superItems = self.contextMenuItems
        if (typeof superItems !== 'function') return {}
        return {
          contextMenuItems(): MenuItem[] {
            const items = superItems()
            const region = featureRegion(self.contextMenuFeature)
            if (!region) return items
            const session = getSessionOf(self)
            return session ? [...items, { type: 'divider' as const }, ...regionMenuItems(session, () => region)] : items
          },
        }
      }) as typeof model
    }
    return element
  })
}
