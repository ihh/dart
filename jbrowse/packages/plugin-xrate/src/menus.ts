// Starting an analysis from the genome: a stretch selected with the rubber
// band, or a feature of a gene track. Both put the same thing on the menu,
// which opens an analysis view already restricted to that stretch, or restricts
// one that is open.

import { addDisplayMenuItems, addViewMenuItems } from '@jbrowse/core/pluggableElementTypes'
import { getContainingView, getSession } from '@jbrowse/core/util'

import { ANALYSES } from './analyses'

import type PluginManager from '@jbrowse/core/PluginManager'
import type { AbstractSessionModel } from '@jbrowse/core/util'
import type { MenuItem } from '@jbrowse/core/ui'
// for the menus and models these two register, by name
import type {} from '@jbrowse/plugin-features'
import type { LinearGenomeViewModel } from '@jbrowse/plugin-linear-genome-view'

interface Region {
  refName: string
  start: number
  end: number
}

// A region, and the assembly it is on, which the analysis view opens on: a
// session with views on two assemblies would otherwise run on whichever the
// view guessed, and its result tracks would belong to no view.
interface PlacedRegion extends Region {
  assemblyName?: string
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
export function regionMenuItems(session: AbstractSessionModel, region: PlacedRegion): MenuItem[] {
  const open = analysisViews(session)
  return [
    {
      label: 'Run an xrate analysis here',
      subMenu: [
        ...ANALYSES.map((analysis) => ({
          label: analysis.name,
          onClick: () => {
            session.addView('XrateAnalysisView', {
              analysisId: analysis.id,
              ...(region.assemblyName ? { assemblyName: region.assemblyName } : {}),
              refName: region.refName,
              regionRefName: region.refName,
              regionStart: region.start,
              regionEnd: region.end,
            })
          },
        })),
        ...(open.length
          ? [
              { type: 'divider' as const },
              ...open.map((view) => ({
                label: `Use this region in ${viewLabel(view)}`,
                onClick: () => view.setRegion?.(region),
              })),
            ]
          : []),
      ],
    },
  ]
}

type Selection = Pick<LinearGenomeViewModel, 'leftOffset' | 'rightOffset' | 'getSelectedRegions'>

// The stretch a rubber-band selection covers. The view returns one region per
// displayed region the selection crosses; an analysis runs on one stretch of
// one sequence, so the first is taken.
export function rubberBandRegion(view: Selection): PlacedRegion | undefined {
  const region = view.getSelectedRegions(view.leftOffset, view.rightOffset).find(({ start, end }) => end > start)
  return region
    ? { refName: region.refName, start: region.start, end: region.end, assemblyName: region.assemblyName }
    : undefined
}

export default function installMenus(pluginManager: PluginManager) {
  addViewMenuItems(pluginManager, 'LinearGenomeView', {
    menu: 'rubberBandLaunchMenuItems',
    items: (view) => {
      const region = rubberBandRegion(view)
      return region ? regionMenuItems(getSession(view), region) : undefined
    },
  })
  addDisplayMenuItems(pluginManager, 'LinearBasicDisplay', {
    menu: 'contextMenuItems',
    items: (display) => {
      const info = display.contextMenuInfo
      const displayed = info && (getContainingView(display) as LinearGenomeViewModel).displayedRegions[info.displayedRegionIndex]
      if (!info || !displayed) return undefined
      // The feature's own extent, not that of the transcripts drawn for it:
      // with transcripts.mode auto a multi-isoform gene collapses to one
      // transcript when zoomed out, and startBp/endBp then cover that
      // transcript alone. `wholeSpan` is what the host's own feature menu
      // reads; it is on JBrowse's main branch but not in the 5.0.0-rc.2
      // typings.
      // Checked rather than cast: a respelling upstream would still compile,
      // and the pair would then destructure to undefined.
      const { wholeSpan } = info.item as { wholeSpan?: unknown }
      const [start, end] =
        Array.isArray(wholeSpan) && wholeSpan.length === 2 ? (wholeSpan as [number, number]) : [info.item.startBp, info.item.endBp]
      return regionMenuItems(getSession(display), {
        refName: displayed.refName,
        start,
        end,
        assemblyName: displayed.assemblyName,
      })
    },
  })
}
