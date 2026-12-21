import React, { useEffect, useMemo, useState } from 'react'

import { getSession, isSessionWithAddTracks } from '@jbrowse/core/util'
import {
  Alert,
  Box,
  Button,
  Checkbox,
  FormControl,
  FormControlLabel,
  InputLabel,
  LinearProgress,
  MenuItem,
  Select,
  Table,
  TableBody,
  TableCell,
  TableRow,
  TextField,
  Typography,
} from '@mui/material'
import { getEnv } from '@jbrowse/mobx-state-tree'
import { observer } from 'mobx-react'

import { findAnalysis } from '../../analyses'
import { type Alignment, parseAlignment } from '../../core/alignment'
import { type Analysis, type ParamSpec, defaultParams, runAnalysis } from '../../core/analysis'
import { parseRowName } from '../../core/annotations'
import { XratePool } from '../../core/pool'
import { trackConfigurations } from '../../core/tracks'
import { version } from '../../version'
import { xrateBaseUrl } from '../../xrateBase'

import type stateModel from '../stateModel'
import type PluginManager from '@jbrowse/core/PluginManager'
import type { Instance } from '@jbrowse/mobx-state-tree'

type Model = Instance<typeof stateModel>

const mono = { fontFamily: 'monospace', fontSize: 12 }

// xrate runs in a pool of Web Workers, shared by all analysis views.
let pool: XratePool | undefined
function xratePool() {
  pool ??= new XratePool(`${xrateBaseUrl()}xrate-worker.js`)
  return pool
}

function download(name: string, text: string) {
  const url = URL.createObjectURL(new Blob([text], { type: 'text/plain' }))
  const link = document.createElement('a')
  link.href = url
  link.download = name
  link.click()
  setTimeout(() => URL.revokeObjectURL(url), 1000)
}

function readAlignment(text: string): { alignment?: Alignment; error?: string } {
  if (!text.trim()) return {}
  try {
    return { alignment: parseAlignment(text) }
  } catch (error) {
    return { error: error instanceof Error ? error.message : String(error) }
  }
}

async function run(model: Model, analysis: Analysis, alignment: Alignment) {
  const session = getSession(model)
  const { pluginManager } = getEnv<{ pluginManager: PluginManager }>(model)
  model.startRun()
  const reference = { row: model.referenceRow, refName: model.refName, start: model.start, reverse: model.reverse }
  try {
    const result = await runAnalysis(analysis, { alignment, reference }, model.params, {
      run: xratePool().run,
      progress: (done, total) => model.setProgress(done, total),
      log: (line) => model.appendLog(line),
    })
    const hasAdapter = (type: string) => {
      try {
        return Boolean(pluginManager.getAdapterType(type))
      } catch {
        return false
      }
    }
    const runId = `xrate-${analysis.id}-${Date.now()}`
    const tracks = trackConfigurations(result, {
      assemblyName: model.assemblyName,
      runId,
      analysisName: analysis.name,
      metadata: { analysis: analysis.id, parameters: model.params, plugin: version, commands: result.commands.map((c) => c.command) },
      hasAdapter,
    })
    if (isSessionWithAddTracks(session)) {
      for (const track of tracks) session.addTrackConf(track)
      for (const view of session.views as { type: string; showTrack?: (id: string, init?: object, options?: object) => void }[]) {
        if (view.type === 'LinearGenomeView' && view.showTrack) {
          // a Hi-C triangle is squeezed into the track's height, so long-range
          // pairs are not cut off
          for (const track of tracks) view.showTrack(track.trackId, {}, track.type === 'HicTrack' ? { mode: 'adjust' } : {})
        }
      }
    }
    model.finishRun(result, tracks.map((t) => t.trackId))
    session.notify(`${analysis.name}: added ${tracks.length} tracks`, 'success')
  } catch (error) {
    if (error instanceof Error && error.name === 'AbortError') model.failRun('Stopped')
    else model.failRun(error instanceof Error ? error.message : String(error))
  }
}

const ParamField = observer(function ParamField({ model, spec }: { model: Model; spec: ParamSpec }) {
  const value = model.params[spec.key] ?? spec.default
  if (spec.kind === 'boolean') {
    return (
      <FormControlLabel
        control={<Checkbox checked={Boolean(value)} onChange={(e) => model.setParam(spec.key, e.target.checked)} />}
        label={spec.label}
        title={spec.help}
      />
    )
  }
  if (spec.kind === 'choice') {
    return (
      <FormControl size="small" sx={{ minWidth: 220 }}>
        <InputLabel id={`${model.id}-${spec.key}`}>{spec.label}</InputLabel>
        <Select
          labelId={`${model.id}-${spec.key}`}
          label={spec.label}
          value={String(value)}
          onChange={(e) => model.setParam(spec.key, e.target.value)}
        >
          {spec.choices.map((choice) => (
            <MenuItem key={choice.value} value={choice.value}>
              {choice.label}
            </MenuItem>
          ))}
        </Select>
      </FormControl>
    )
  }
  return (
    <TextField
      size="small"
      type="number"
      label={spec.label}
      value={String(value)}
      helperText={spec.help}
      onChange={(e) => model.setParam(spec.key, Number(e.target.value))}
      slotProps={{ htmlInput: { min: spec.min, max: spec.max, step: spec.kind === 'number' ? (spec.step ?? 'any') : 1 } }}
      sx={{ width: spec.help ? 320 : 220 }}
    />
  )
})

const Inputs = observer(function Inputs({ model, analysis }: { model: Model; analysis: Analysis }) {
  const session = getSession(model)
  const { alignment, error } = useMemo(() => readAlignment(model.alignment), [model.alignment])
  const rows = alignment?.names ?? []

  const chooseRow = (row: string) => {
    const coordinates = parseRowName(row)
    model.setReference(coordinates ? { row, ...coordinates } : { row })
  }
  // pick a reference row, and the assembly, once there is something to pick
  useEffect(() => {
    if (rows.length && !rows.includes(model.referenceRow)) chooseRow(rows[0]!)
    if (!model.assemblyName && session.assemblyNames.length) model.setAssemblyName(session.assemblyNames[0]!)
  })

  const ready = Boolean(alignment && model.referenceRow && model.refName && model.assemblyName)
  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', gap: 1.5 }}>
      <Typography variant="body2">{analysis.description}</Typography>
      <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
        <Typography variant="subtitle2" sx={{ flex: 1 }}>
          Alignment (Stockholm or aligned FASTA)
        </Typography>
        <Button size="small" variant="outlined" component="label">
          Open file…
          <input
            type="file"
            hidden
            onChange={(event) => {
              const file = event.target.files?.[0]
              if (file) file.text().then((text) => model.setAlignment(text))
              event.target.value = ''
            }}
          />
        </Button>
      </Box>
      <TextField
        multiline
        minRows={5}
        maxRows={12}
        value={model.alignment}
        onChange={(e) => model.setAlignment(e.target.value)}
        placeholder="# STOCKHOLM 1.0 … (with a #=GF NH tree line, or one is estimated)"
        error={Boolean(error)}
        helperText={error || (alignment ? `${alignment.names.length} sequences, ${alignment.rows[0]!.length} columns${alignment.tree ? ', with a tree' : ', no tree (one will be estimated)'}` : undefined)}
        slotProps={{ input: { style: mono }, htmlInput: { spellCheck: false } }}
      />
      <Typography variant="subtitle2">Where the alignment is in the genome</Typography>
      <Box sx={{ display: 'flex', gap: 1, flexWrap: 'wrap', alignItems: 'center' }}>
        <FormControl size="small" sx={{ minWidth: 200 }}>
          <InputLabel id={`${model.id}-row`}>Reference row</InputLabel>
          <Select labelId={`${model.id}-row`} label="Reference row" value={rows.includes(model.referenceRow) ? model.referenceRow : ''} onChange={(e) => chooseRow(e.target.value)}>
            {rows.map((name) => (
              <MenuItem key={name} value={name}>
                {name}
              </MenuItem>
            ))}
          </Select>
        </FormControl>
        <FormControl size="small" sx={{ minWidth: 140 }}>
          <InputLabel id={`${model.id}-assembly`}>Assembly</InputLabel>
          <Select labelId={`${model.id}-assembly`} label="Assembly" value={model.assemblyName} onChange={(e) => model.setAssemblyName(e.target.value)}>
            {session.assemblyNames.map((name) => (
              <MenuItem key={name} value={name}>
                {name}
              </MenuItem>
            ))}
          </Select>
        </FormControl>
        <TextField size="small" label="Reference sequence" value={model.refName} onChange={(e) => model.setReference({ refName: e.target.value })} />
        <TextField
          size="small"
          label="Start (1-based)"
          type="number"
          value={String(model.start)}
          onChange={(e) => model.setReference({ start: Number(e.target.value) || 1 })}
          sx={{ width: 150 }}
        />
        <FormControlLabel
          control={<Checkbox checked={model.reverse} onChange={(e) => model.setReference({ reverse: e.target.checked })} />}
          label="Reverse strand"
        />
      </Box>
      <Typography variant="subtitle2">Parameters</Typography>
      <Box sx={{ display: 'flex', gap: 1.5, flexWrap: 'wrap', alignItems: 'flex-start' }}>
        {analysis.params.map((spec) => (
          <ParamField key={spec.key} model={model} spec={spec} />
        ))}
      </Box>
      <Box sx={{ display: 'flex', gap: 1, alignItems: 'center' }}>
        <Button variant="contained" disabled={model.running || !ready} onClick={() => run(model, analysis, alignment!)}>
          {model.running ? 'Running…' : 'Run'}
        </Button>
        {model.running ? (
          <Button variant="outlined" onClick={() => xratePool().cancel()}>
            Stop
          </Button>
        ) : null}
        {model.running && model.total ? (
          <Typography variant="body2" color="text.secondary">
            {model.done} of {model.total} xrate runs done
          </Typography>
        ) : null}
      </Box>
      {model.running ? <LinearProgress variant={model.total ? 'determinate' : 'indeterminate'} value={model.total ? (100 * model.done) / model.total : 0} /> : null}
    </Box>
  )
})

const Results = observer(function Results({ model }: { model: Model }) {
  const { result } = model
  const [showLog, setShowLog] = useState(false)
  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', gap: 1.5, minWidth: 0 }}>
      {model.error ? <Alert severity="error" sx={{ whiteSpace: 'pre-wrap' }}>{model.error}</Alert> : null}
      {result ? (
        <>
          <Typography variant="subtitle2">Summary</Typography>
          <Table size="small">
            <TableBody>
              {result.summary.map((item) => (
                <TableRow key={item.label}>
                  <TableCell>{item.label}</TableCell>
                  <TableCell>
                    {item.value}
                    {item.detail ? (
                      <Typography variant="caption" color="text.secondary" component="div">
                        {item.detail}
                      </Typography>
                    ) : null}
                  </TableCell>
                </TableRow>
              ))}
            </TableBody>
          </Table>
          <Typography variant="subtitle2">Tracks</Typography>
          <Box component="ul" sx={{ m: 0, pl: 3 }}>
            {result.tracks.map((track) => (
              <li key={track.id}>
                <Typography variant="body2">
                  <b>{track.name}</b>
                  {track.description ? ` — ${track.description}` : ''}
                </Typography>
              </li>
            ))}
          </Box>
          <Typography variant="subtitle2">Reproduce with the xrate program</Typography>
          <Box component="pre" sx={{ ...mono, m: 0, p: 1, bgcolor: 'action.hover', borderRadius: 1, overflow: 'auto' }}>
            {result.commands.map((c) => `# ${c.label}\n${c.command}`).join('\n')}
          </Box>
          <Box sx={{ display: 'flex', gap: 1, flexWrap: 'wrap' }}>
            {Object.entries(result.files).map(([name, text]) => (
              <Button key={name} size="small" variant="outlined" onClick={() => download(name, text)}>
                {name}
              </Button>
            ))}
          </Box>
        </>
      ) : !model.error ? (
        <Typography variant="body2" color="text.secondary">
          {model.running ? 'Running xrate…' : 'Results appear here, and as tracks in the genome view.'}
        </Typography>
      ) : null}
      {model.log.length ? (
        <Box>
          <Button size="small" onClick={() => setShowLog(!showLog)}>
            {showLog ? 'Hide' : 'Show'} xrate's log
          </Button>
          {showLog ? (
            <Box component="pre" sx={{ ...mono, m: 0, p: 1, bgcolor: 'action.hover', borderRadius: 1, overflow: 'auto', maxHeight: 240 }}>
              {model.log.join('\n')}
            </Box>
          ) : null}
        </Box>
      ) : null}
    </Box>
  )
})

const AnalysisView = observer(function AnalysisView({ model }: { model: Model }) {
  const [analysis, setAnalysis] = useState<Analysis>()
  const [error, setError] = useState('')
  useEffect(() => {
    let current = true
    try {
      findAnalysis(model.analysisId)
        .load()
        .then((loaded) => {
          if (!current) return
          setAnalysis(loaded)
          if (!model.displayName) model.setDisplayName(loaded.name)
          // fill in defaults for parameters the session doesn't have
          for (const [key, value] of Object.entries(defaultParams(loaded))) {
            if (!(key in model.params)) model.setParam(key, value)
          }
        })
        .catch((e: unknown) => setError(String(e)))
    } catch (e) {
      setError(String(e))
    }
    return () => {
      current = false
    }
  }, [model])
  if (error) return <Alert severity="error">{error}</Alert>
  if (!analysis) return <LinearProgress />
  const wide = model.width > 1000
  return (
    <Box sx={{ p: 2, display: 'grid', gap: 2, gridTemplateColumns: wide ? 'minmax(0, 3fr) minmax(0, 2fr)' : 'minmax(0, 1fr)' }}>
      <Inputs model={model} analysis={analysis} />
      <Results model={model} />
    </Box>
  )
})

export default AnalysisView
