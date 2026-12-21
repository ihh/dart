import React, { useMemo } from 'react'

import StructureDiagram from './StructureDiagram'
import { flipLayout, layoutStructure } from '../layout'

import type { Numbering } from './StructureDiagram'
import type { PreparedStructure } from '../feature'
import type { LayoutKind } from '../layout'

export interface BuiltinDiagramProps {
  prepared: PreparedStructure
  kind?: LayoutKind
  flipped?: boolean
  numbering?: Numbering
  width: number
  maxScale?: number
  title?: string
  onHoverBase?: (base: number | undefined) => void
}

/** The structure drawn by the plugin itself (radiate or arc layout). */
export default function BuiltinDiagram(props: BuiltinDiagramProps) {
  const { prepared, kind = 'auto', flipped = false, numbering = 'rna' } = props
  const { structure } = prepared
  const layout = useMemo(() => {
    const l = layoutStructure(structure, kind)
    return flipped && l.kind === 'radiate' ? flipLayout(l) : l
  }, [structure, kind, flipped])
  return (
    <StructureDiagram
      layout={layout}
      sequence={prepared.sequence}
      probabilities={prepared.probabilities}
      genome={prepared.genome}
      numbering={numbering === 'genome' && !prepared.genome ? 'rna' : numbering}
      width={props.width}
      maxScale={props.maxScale}
      title={props.title}
      onHoverBase={props.onHoverBase}
    />
  )
}
