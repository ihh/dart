import type { Feature } from '@jbrowse/core/util'
import type React from 'react'

// What the arcs need from the display's model (LinearPairedArcDisplay's,
// which comes from another plugin, so its type is not available here) and
// from its view.
export interface BasePairArcDisplayModel {
  id: string
  height: number
  features?: Feature[]
  loading: boolean
  error?: unknown
  regionTooLarge: boolean
  regionCannotBeRendered(): React.ReactNode
  selectFeature(feature: Feature): void
}

export interface ArcView {
  offsetPx: number
  assemblyNames: string[]
  dynamicBlocks: { totalWidthPx: number }
  bpToPx(location: { refName: string; coord: number }): { offsetPx: number } | undefined
}
