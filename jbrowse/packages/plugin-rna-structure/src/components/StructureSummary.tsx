import React from 'react'

import { Typography } from '@mui/material'

import type { Structure } from '../notation'

export function summarize(structure: Structure) {
  const nested = structure.pairs.length - structure.pseudoknots.length
  const helices = structure.helices.filter((h) => !h.pseudoknot).length
  const parts = [
    `${structure.length} nt`,
    `${nested} base pair${nested === 1 ? '' : 's'} in ${helices} heli${helices === 1 ? 'x' : 'ces'}`,
  ]
  if (structure.pseudoknots.length) {
    parts.push(`${structure.pseudoknots.length} pseudoknotted`)
  }
  return parts.join(', ')
}

export default function StructureSummary({ structure, attribute }: { structure: Structure; attribute?: string }) {
  return (
    <Typography variant="body2" color="text.secondary" data-testid="rna-structure-summary">
      {summarize(structure)} ({structure.notation} notation{attribute ? `, from the ${attribute} attribute` : ''})
    </Typography>
  )
}
