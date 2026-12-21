import React, { useState } from 'react'

import { getConf } from '@jbrowse/core/configuration'
import { BaseTooltip, ErrorMessage, LoadingEllipses } from '@jbrowse/core/ui'
import { getContainingView, getSession, getStrokeProps } from '@jbrowse/core/util'
import { observer } from 'mobx-react'

import { arcEnds, arcPath } from './geometry'

import type { ArcView, BasePairArcDisplayModel } from './types'
import type { Feature } from '@jbrowse/core/util'

interface Assembly {
  getCanonicalRefName(refName: string): string | undefined
}

const STROKE_WIDTH = 3

const Arc = observer(function Arc({
  model,
  feature,
  view,
  assembly,
}: {
  model: BasePairArcDisplayModel
  feature: Feature
  view: ArcView
  assembly: Assembly
}) {
  const [hovered, setHovered] = useState(false)
  const { left, right } = arcEnds({
    refName: feature.get('refName'),
    start: feature.get('start'),
    end: feature.get('end'),
    mate: feature.get('mate'),
  })
  const canonical = (refName: string) => assembly.getCanonicalRefName(refName) ?? refName
  const p1 = view.bpToPx({ refName: canonical(left.refName), coord: left.coord })?.offsetPx
  const p2 = view.bpToPx({ refName: canonical(right.refName), coord: right.coord })?.offsetPx
  if (p1 === undefined || p2 === undefined || Math.abs(p2 - p1) <= 1) return null
  const color = getConf(model as never, 'color', { feature }) as string
  return (
    <>
      <path
        // the deepest arcs stay a stroke width above the bottom of the track
        d={arcPath(p1 - view.offsetPx, p2 - view.offsetPx, model.height - STROKE_WIDTH)}
        {...getStrokeProps(hovered ? 'black' : color)}
        strokeWidth={STROKE_WIDTH}
        fill="none"
        pointerEvents="stroke"
        onMouseOver={() => setHovered(true)}
        onMouseOut={() => setHovered(false)}
        onClick={() => model.selectFeature(feature)}
      />
      {hovered ? (
        <BaseTooltip>
          <div>{String(feature.get('name') ?? 'base pair')}</div>
        </BaseTooltip>
      ) : null}
    </>
  )
})

// The arcs, as an SVG element (or, for SVG export, its contents).
export const Arcs = observer(function Arcs({ model, exportSVG }: { model: BasePairArcDisplayModel; exportSVG?: boolean }) {
  const view = getContainingView(model as never) as unknown as ArcView
  const assembly = getSession(model as never).assemblyManager.get(view.assemblyNames[0]!) as Assembly | undefined
  if (!assembly) return null
  const arcs = model.features?.map((feature) => (
    <Arc key={feature.id()} model={model} feature={feature} view={view} assembly={assembly} />
  ))
  return exportSVG ? (
    <>{arcs}</>
  ) : (
    <svg width={Math.round(view.dynamicBlocks.totalWidthPx)} height={model.height} data-testid="base-pair-arcs">
      {arcs}
    </svg>
  )
})

const BasePairArcs = observer(function BasePairArcs({ model }: { model: BasePairArcDisplayModel }) {
  const { error, regionTooLarge, loading } = model
  if (error) return <ErrorMessage error={error} />
  if (regionTooLarge) return <>{model.regionCannotBeRendered()}</>
  return (
    <div style={{ position: 'relative' }}>
      <Arcs model={model} />
      {loading ? (
        <div style={{ position: 'absolute', left: 0, top: 0, padding: 2, background: 'rgba(255,255,255,0.7)' }}>
          <LoadingEllipses />
        </div>
      ) : null}
    </div>
  )
})

export default BasePairArcs
