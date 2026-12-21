import React from 'react'

import { getContainingView, when } from '@jbrowse/core/util'

import { Arcs } from './BasePairArcs'

import type { ArcView, BasePairArcDisplayModel } from './types'

// The display in an SVG export of the view: the arcs, clipped to the track.
export async function renderBasePairArcsSvg(model: BasePairArcDisplayModel) {
  await when(() => !model.loading)
  const view = getContainingView(model as never) as unknown as ArcView
  const clipId = `base-pair-arcs-${model.id}`
  return (
    <>
      <defs>
        <clipPath id={clipId}>
          <rect x={0} y={0} width={view.dynamicBlocks.totalWidthPx} height={model.height} />
        </clipPath>
      </defs>
      <g clipPath={`url(#${clipId})`}>
        <Arcs model={model} exportSVG />
      </g>
    </>
  )
}
