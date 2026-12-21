import React, { useRef, useState } from 'react'

import { Alert, Button, FormControl, FormControlLabel, InputLabel, MenuItem, Select, Switch, Typography } from '@mui/material'
import { observer } from 'mobx-react'

import InputForm from './InputForm'
import R2dtPanel from './R2dtPanel'
import RnacentralPanel from './RnacentralPanel'
import { copyText, downloadText, fileName, svgFile } from '../../browser'
import BuiltinDiagram from '../../components/BuiltinDiagram'
import ProbabilityLegend from '../../components/ProbabilityLegend'
import StructureSummary from '../../components/StructureSummary'

import type { RnaStructureViewModel, Renderer } from '../model'

const RENDERER_NAMES: Record<Renderer, string> = {
  radiate: 'Built-in layout',
  arc: 'Arc diagram',
  r2dt: 'R2DT (sends the sequence to EBI)',
  rnacentral: 'RNAcentral diagram',
}

const Toolbar = observer(function Toolbar({
  model,
  onDownload,
}: {
  model: RnaStructureViewModel
  onDownload: () => void
}) {
  const [message, setMessage] = useState('')
  const value = model.prepared.value
  const builtin = model.renderer === 'radiate' || model.renderer === 'arc'
  return (
    <div style={{ display: 'flex', gap: 12, alignItems: 'center', flexWrap: 'wrap', padding: '4px 8px' }}>
      <FormControl size="small" style={{ minWidth: 220 }}>
        <InputLabel id={`${model.id}-renderer`}>Drawing</InputLabel>
        <Select
          labelId={`${model.id}-renderer`}
          label="Drawing"
          value={model.renderer}
          onChange={(e) => model.setRenderer(e.target.value as Renderer)}
          data-testid="rna-structure-renderer"
        >
          {(Object.keys(RENDERER_NAMES) as Renderer[]).map((r) => (
            <MenuItem key={r} value={r} disabled={r === 'rnacentral' && !model.urs}>
              {RENDERER_NAMES[r]}
              {r === 'rnacentral' && !model.urs ? ' (needs a URS identifier)' : ''}
            </MenuItem>
          ))}
        </Select>
      </FormControl>
      {builtin ? (
        <FormControl size="small" style={{ minWidth: 170 }}>
          <InputLabel id={`${model.id}-numbering`}>Numbering</InputLabel>
          <Select
            labelId={`${model.id}-numbering`}
            label="Numbering"
            value={model.numbering === 'genome' && !model.location ? 'rna' : model.numbering}
            onChange={(e) => model.setNumbering(e.target.value as 'rna' | 'genome' | 'none')}
          >
            <MenuItem value="rna">RNA positions</MenuItem>
            <MenuItem value="genome" disabled={!model.location}>
              Genome coordinates
            </MenuItem>
            <MenuItem value="none">None</MenuItem>
          </Select>
        </FormControl>
      ) : null}
      {model.renderer === 'radiate' ? (
        <FormControlLabel
          control={<Switch size="small" checked={model.flipped} onChange={(e) => model.setFlipped(e.target.checked)} />}
          label="Flip"
        />
      ) : null}
      <div>
        <Button size="small" onClick={() => model.setZoom(model.zoom / 1.25)} aria-label="Zoom out">
          −
        </Button>
        <Typography component="span" variant="body2">
          {Math.round(model.zoom * 100)}%
        </Typography>
        <Button size="small" onClick={() => model.setZoom(model.zoom * 1.25)} aria-label="Zoom in">
          +
        </Button>
      </div>
      {builtin && value ? (
        <Button size="small" variant="outlined" onClick={onDownload}>
          Download SVG
        </Button>
      ) : null}
      {value ? (
        <Button
          size="small"
          variant="outlined"
          onClick={() =>
            copyText(value.structure.dotBracket).then(
              () => setMessage('Dot-bracket copied'),
              (e: unknown) => setMessage(`Could not copy: ${e instanceof Error ? e.message : String(e)}`),
            )
          }
        >
          Copy dot-bracket
        </Button>
      ) : null}
      <Button size="small" onClick={() => model.setEditing(true)}>
        Edit
      </Button>
      {message ? <Typography variant="caption">{message}</Typography> : null}
    </div>
  )
})

/** The RNA structure view: a large diagram, with a choice of renderer. */
const RnaStructureView = observer(function RnaStructureView({ model }: { model: RnaStructureViewModel }) {
  const diagramRef = useRef<HTMLDivElement>(null)
  const { prepared } = model
  if (model.editing || !model.structure.trim()) {
    return <InputForm model={model} />
  }
  const download = () => {
    const svg = diagramRef.current?.querySelector('svg')
    if (svg) {
      downloadText(fileName(model.name, 'svg'), svgFile(svg))
    }
  }
  const value = prepared.value
  const width = Math.max(200, model.width - 24)
  return (
    <div data-testid="rna-structure-view">
      <Toolbar model={model} onDownload={download} />
      {prepared.error ? <Alert severity="error">{prepared.error}</Alert> : null}
      {value ? (
        <div style={{ padding: '0 8px' }}>
          <StructureSummary structure={value.structure} />
          {value.warnings.map((w) => (
            <Alert key={w} severity="warning">
              {w}
            </Alert>
          ))}
          {value.probabilities && (model.renderer === 'radiate' || model.renderer === 'arc') ? <ProbabilityLegend /> : null}
        </div>
      ) : null}
      <div ref={diagramRef} style={{ overflow: 'auto', maxHeight: '80vh', padding: 8 }}>
        {value && (model.renderer === 'radiate' || model.renderer === 'arc') ? (
          <BuiltinDiagram
            prepared={value}
            kind={model.renderer}
            flipped={model.flipped}
            numbering={model.numbering}
            width={width * model.zoom}
            maxScale={24 * model.zoom}
            title={model.name || undefined}
          />
        ) : null}
        {model.renderer === 'r2dt' ? <R2dtPanel model={model} /> : null}
        {model.renderer === 'rnacentral' ? <RnacentralPanel model={model} /> : null}
      </div>
    </div>
  )
})

export default RnaStructureView
