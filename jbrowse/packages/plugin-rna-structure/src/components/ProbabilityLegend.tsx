import React from 'react'

import { Typography } from '@mui/material'

import { RAMP_STOPS } from '../colors'

/** The color scale for pair probabilities. */
export default function ProbabilityLegend() {
  const gradient = `linear-gradient(to right, ${RAMP_STOPS.join(', ')})`
  return (
    <div style={{ display: 'flex', alignItems: 'center', gap: 6 }}>
      <Typography variant="caption">Pair probability: 0</Typography>
      <div style={{ width: 120, height: 10, background: gradient, borderRadius: 2 }} />
      <Typography variant="caption">1</Typography>
    </div>
  )
}
