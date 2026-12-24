import React, { useEffect, useMemo, useState } from 'react'

import { getSession, isSessionWithAddTracks, isSessionWithSessionTracks } from '@jbrowse/core/util'
import { isSameAssemblyName } from '@jbrowse/core/util/tracks'
import {
  Alert,
  Box,
  Button,
  Checkbox,
  FormControl,
  FormControlLabel,
  FormHelperText,
  InputLabel,
  Menu,
  LinearProgress,
  MenuItem,
  Select,
  Table,
  TableBody,
  TableCell,
  TableHead,
  TableRow,
  TextField,
  Typography,
} from '@mui/material'
import { getEnv } from '@jbrowse/mobx-state-tree'
import { observer } from 'mobx-react'

import GrammarField from './GrammarField'
import LogPanel from './LogPanel'
import { findAnalysis } from '../../analyses'
import { type Alignment, columns, parseAlignment, parseUnalignedFasta, regionColumns, restrictToRegion, toStockholm } from '../../core/alignment'
import { type AlignmentRequest, sourcesFor } from '../../core/alignmentSource'
import { type Analysis, type ParamSpec, defaultParams, runAnalysis } from '../../core/analysis'
import { type CodingRegion, type CodingTranscript, parseRowName } from '../../core/annotations'
import { codingRegions, codingTranscripts, featureTracks } from '../codingRegions'
import { mafAlignment, mafTracks } from '../mafAlignment'
import { columnTracks } from '../../msa/columnTracks'
import { type MsaViewModel, canLaunchMsaView, launchMsaView, msaViewAlignment, msaViews, sendColumnTracks, viewLabel } from '../../msa/msaView'
import type { AnalysisResult } from '../../core/results'
import type { GenomeRegion } from '../../core/run'
import { type ResultStore, IndexedDbStore, MemoryStore, cachedExecutor } from '../../core/cache'
import { XratePool } from '../../core/pool'
import { trackConfigurations } from '../../core/tracks'
import { xrateBuild } from '../../xrate/build.js'
import { version } from '../../version'
import { xrateBaseUrl } from '../../xrateBase'

import type stateModel from '../stateModel'
import type PluginManager from '@jbrowse/core/PluginManager'
import type { AssemblyNameResolver } from '@jbrowse/core/util/tracks'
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

// Unaligned sequences can be aligned here rather than elsewhere: the first
// record is the reference and the rest are aligned to it. Returns Stockholm,
// which is what the field holds and what xrate reads, and the provenance to
// show for it.
async function alignHere(text: string, region: GenomeRegion, annotations?: string) {
  const records = parseUnalignedFasta(text)
  if (!records) return undefined
  const [reference, ...sequences] = records
  const request: AlignmentRequest = { region, reference: reference!, sequences, annotations }
  const source = sourcesFor(request)[0]
  if (!source) return undefined

  const { alignment, provenance, rejected } = await source.align(request)
  const left = rejected?.length ? `; not aligned: ${rejected.map((r) => r.name).join(', ')}` : ''
  return { text: toStockholm(alignment), note: `${provenance.description}${left}` }
}

// Results of earlier runs, kept in the browser between visits.
let store: ResultStore | undefined
function resultStore() {
  store ??= IndexedDbStore.available() ? new IndexedDbStore() : new MemoryStore()
  return store
}

interface ViewLike {
  type: string
  initialized?: boolean
  assemblyNames?: string[]
  dynamicBlocks?: { contentBlocks: { assemblyName: string; refName: string; start: number; end: number }[] }
  showTrack?: (id: string) => void
}

// A genome view a track on `assemblyName` can be shown in. JBrowse refuses a
// track from another assembly, so a session holding views on two of them would
// otherwise raise an error per view and per result track. The names compare
// through the aliases, as showTrack itself compares them, so a run on hg38
// reaches a view opened on GRCh38.
function showsAssembly(
  view: ViewLike,
  assemblyName: string,
  assemblyManager: AssemblyNameResolver,
): view is ViewLike & { showTrack: (id: string) => void } {
  return (
    view.type === 'LinearGenomeView' &&
    !!view.showTrack &&
    !!view.assemblyNames?.some((name) => isSameAssemblyName(name, assemblyName, assemblyManager))
  )
}

// The config node of a result track, whose adapter later results are written
// into. Looked up by trackId for each write and never held: deleting the
// track leaves the node it added dead, so a write throws, and an undo or a
// session restore replaces sessionTracks with fresh nodes, so a write into the
// old one lands in a tree nothing draws.
interface TrackConf {
  trackId: string
  setSubschema: (slot: string, data: unknown) => unknown
}
// getTrackById answers a frozen entry, which has no setSubschema, so the live
// node is taken from sessionTracks, where this run's tracks are.
function resultTrackConf(session: unknown, trackId: string) {
  return isSessionWithSessionTracks(session)
    ? (session.sessionTracks as unknown as TrackConf[]).find((conf) => conf.trackId === trackId)
    : undefined
}

// The parts of `assemblyName` shown in the session's linear genome views. A
// block of another assembly is left out rather than taken for one of this
// one's: refNames collide across assemblies, so a session on two of them would
// otherwise focus the run on, or restrict it to, a chr1 that is not the
// alignment's.
function visibleRegions(views: ViewLike[], assemblyName: string, assemblyManager: AssemblyNameResolver): GenomeRegion[] {
  const regions: GenomeRegion[] = []
  for (const view of views) {
    if (view.type !== 'LinearGenomeView' || !view.initialized) continue
    for (const block of view.dynamicBlocks?.contentBlocks ?? []) {
      if (isSameAssemblyName(block.assemblyName, assemblyName, assemblyManager)) regions.push({ refName: block.refName, start: block.start, end: block.end })
    }
  }
  return regions
}

// how often partial results redraw the tracks
const PARTIAL_INTERVAL_MS = 1500

async function run(model: Model, analysis: Analysis, alignment: Alignment) {
  const session = getSession(model)
  const { pluginManager } = getEnv<{ pluginManager: PluginManager }>(model)
  model.startRun()
  let reference = { row: model.referenceRow, refName: model.refName, start: model.start, reverse: model.reverse }
  // a restricted run sees the columns of that region and nothing else, so the
  // analysis proceeds exactly as it would on a shorter alignment
  const region = model.region
  if (region) {
    try {
      ;({ alignment, reference } = restrictToRegion({ alignment, reference }, region))
    } catch (error) {
      model.failRun(error instanceof Error ? error.message : String(error))
      return
    }
  }
  // a parameter that names a feature track is resolved here, where the session
  // is, so that the analyses themselves never reach into JBrowse
  let regions: CodingRegion[] | undefined
  let transcripts: CodingTranscript[] | undefined
  for (const spec of analysis.params) {
    if (spec.kind !== 'track') continue
    const trackId = String(model.params[spec.key] ?? '')
    if (!trackId) continue
    const where = {
      refName: reference.refName,
      start: reference.start,
      end: reference.start + columns(alignment),
      assemblyName: model.assemblyName,
    }
    try {
      if (spec.reads === 'codingTranscripts') transcripts = await codingTranscripts(session as never, pluginManager, trackId, where)
      else regions = await codingRegions(session as never, pluginManager, trackId, where)
    } catch (error) {
      model.failRun(`${spec.label}: ${error instanceof Error ? error.message : String(error)}`)
      return
    }
    if (spec.reads === 'codingTranscripts') {
      if (!transcripts?.length) {
        model.failRun(`${spec.label}: that track holds no coding sequence here, so there is no gene to splice`)
        return
      }
      model.appendLog(`${spec.label}: ${transcripts.map((t) => t.name).join(', ')}`)
    } else if (!regions?.length) {
      model.appendLog(`${spec.label}: that track holds no coding sequence here, so the reading frame is left to the grammar`)
    }
  }

  const views = () => session.views as unknown as ViewLike[]
  const runId = `xrate-${analysis.id}-${Date.now()}`
  // the ids of the tracks added so far
  const added = new Set<string>()
  const show = (result: AnalysisResult) => {
    const tracks = trackConfigurations(result, {
      assemblyName: model.assemblyName,
      runId,
      analysisName: analysis.name,
      metadata: { analysis: analysis.id, parameters: model.params, plugin: version, commands: result.commands.map((c) => c.command) },
      hasAdapter: (type) => pluginManager.hasAdapterType(type),
    })
    if (!isSessionWithAddTracks(session)) return tracks
    const fresh = tracks.filter((track) => !added.has(track.trackId))
    for (const track of tracks) {
      if (!added.has(track.trackId)) {
        session.addSessionTrackConf(track)
        added.add(track.trackId)
      } else {
        // A later result holds more of the same analysis, so it is written
        // into the track's own configuration and the track redraws where it
        // is. updateTrackConfiguration would instead save it as a delta over
        // the first result, which drops whatever the reader has changed on the
        // track and leaves resetting its settings to bring the first result
        // back. A track the reader has deleted answers nothing and is left
        // alone.
        resultTrackConf(session, track.trackId)?.setSubschema('adapter', track.adapter)
      }
    }
    for (const view of views()) {
      if (!showsAssembly(view, model.assemblyName, session.assemblyManager)) continue
      for (const track of fresh) view.showTrack(track.trackId)
    }
    if (fresh.length) model.addTrackIds(fresh.map((t) => t.trackId))
    return tracks
  }
  // partial results, at most every PARTIAL_INTERVAL_MS
  let pending: AnalysisResult | undefined
  let timer: ReturnType<typeof setTimeout> | undefined
  let shown = 0
  const flush = () => {
    timer = undefined
    if (!pending || !model.running) return
    show(pending)
    pending = undefined
    shown = Date.now()
  }
  const pool = xratePool()
  try {
    const result = await runAnalysis(analysis, { alignment, reference, codingRegions: regions, codingTranscripts: transcripts }, model.params, {
      run: model.useCache ? cachedExecutor(pool.run, resultStore(), { build: xrateBuild }) : pool.run,
      progress: (progress) => model.setProgress(progress),
      log: (line) => model.appendLog(line),
      logTags: [...model.logTags],
      focus: () => visibleRegions(views(), model.assemblyName, session.assemblyManager),
      partial: (partial) => {
        pending = partial
        timer ??= setTimeout(flush, Math.max(0, shown + PARTIAL_INTERVAL_MS - Date.now()))
      },
    })
    clearTimeout(timer)
    const tracks = show(result)
    model.finishRun(result)
    session.notify(`${analysis.name}: ${tracks.length} tracks`, 'success')
  } catch (error) {
    clearTimeout(timer)
    if (error instanceof Error && error.name === 'AbortError') model.failRun('Stopped')
    else model.failRun(error instanceof Error ? error.message : String(error))
  }
}

function megabytes(bytes: number) {
  return bytes < 1e5 ? `${Math.ceil(bytes / 1e3)} kB` : `${(bytes / 1e6).toFixed(1)} MB`
}

// Whether to reuse saved results of identical xrate runs, and how much is
// saved.
const SavedResults = observer(function SavedResults({ model }: { model: Model }) {
  const [usage, setUsage] = useState<{ entries: number; bytes: number }>()
  const [generation, setGeneration] = useState(0)
  useEffect(() => {
    if (model.running) return
    let current = true
    resultStore()
      .usage()
      .then((u) => current && setUsage(u))
      .catch(() => current && setUsage(undefined))
    return () => {
      current = false
    }
  }, [model.running, generation])
  return (
    <Box sx={{ display: 'flex', gap: 1, alignItems: 'center', flexWrap: 'wrap' }}>
      <FormControlLabel
        control={<Checkbox size="small" checked={model.useCache} onChange={(e) => model.setUseCache(e.target.checked)} />}
        label={<Typography variant="body2">Reuse saved results of identical runs</Typography>}
        title="xrate gives the same result for the same alignment, grammar and options, so results are saved in this browser and reused"
      />
      {usage?.entries ? (
        <>
          <Typography variant="body2" color="text.secondary">
            {usage.entries} saved ({megabytes(usage.bytes)})
          </Typography>
          <Button
            size="small"
            disabled={model.running}
            onClick={() => {
              resultStore()
                .clear()
                .finally(() => setGeneration((g) => g + 1))
            }}
          >
            Clear
          </Button>
        </>
      ) : null}
    </Box>
  )
})

// Which part of the genome the run covers. A region comes from the view
// itself, from a rubber-band selection or from a feature's context menu; the
// run then sees only those columns.
const RegionRow = observer(function RegionRow({ model, alignment }: { model: Model; alignment?: Alignment }) {
  const region = model.region
  const reference = { row: model.referenceRow, refName: model.refName, start: model.start, reverse: model.reverse }
  let covers = ''
  if (region && alignment) {
    try {
      const range = regionColumns(alignment, reference, region)
      covers = range
        ? `${range.end - range.start} of the alignment's ${columns(alignment)} columns`
        : 'no column of the alignment: the reference row has no residue there'
    } catch {
      covers = ''
    }
  }
  const takeVisible = () => {
    const session = getSession(model)
    const regions = visibleRegions(session.views as unknown as ViewLike[], model.assemblyName, session.assemblyManager)
    const first = regions[0]
    if (!first) return
    // one span across the blocks on the same sequence as the first
    const same = regions.filter((r) => r.refName === first.refName)
    // the blocks' coordinates are fractional at some zoom levels
    model.setRegion({
      refName: first.refName,
      start: Math.max(0, Math.floor(Math.min(...same.map((r) => r.start)))),
      end: Math.ceil(Math.max(...same.map((r) => r.end))),
    })
  }
  return (
    <Box sx={{ display: 'flex', gap: 1, alignItems: 'center', flexWrap: 'wrap' }}>
      {region ? (
        <>
          <Typography variant="body2">
            Running on <b>{`${region.refName}:${(region.start + 1).toLocaleString()}-${region.end.toLocaleString()}`}</b>
            {covers ? ` — ${covers}` : ''}
          </Typography>
          <Button size="small" onClick={() => model.setRegion()}>
            Use the whole alignment
          </Button>
        </>
      ) : (
        <>
          <Typography variant="body2" color="text.secondary">
            Running on the whole alignment.
          </Typography>
          <Button size="small" onClick={takeVisible}>
            Restrict to the visible region
          </Button>
        </>
      )}
    </Box>
  )
})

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
  if (spec.kind === 'grammar') {
    return <GrammarField label={spec.label} help={spec.help} value={String(value)} onChange={(text) => model.setParam(spec.key, text)} />
  }
  if (spec.kind === 'track') {
    const choices = featureTracks(getSession(model) as never)
    return (
      <FormControl size="small" sx={{ minWidth: 260 }}>
        <InputLabel id={`${model.id}-${spec.key}`}>{spec.label}</InputLabel>
        <Select
          labelId={`${model.id}-${spec.key}`}
          label={spec.label}
          value={choices.some((c) => c.trackId === value) ? String(value) : ''}
          onChange={(e) => model.setParam(spec.key, e.target.value)}
        >
          <MenuItem value="">
            <em>none</em>
          </MenuItem>
          {choices.map((choice) => (
            <MenuItem key={choice.trackId} value={choice.trackId}>
              {choice.name}
            </MenuItem>
          ))}
        </Select>
        {spec.help ? <FormHelperText>{spec.help}</FormHelperText> : null}
      </FormControl>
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

  // Offered when the field holds unaligned sequences rather than an alignment.
  const unaligned = useMemo(() => Boolean(parseUnalignedFasta(model.alignment)), [model.alignment])
  const [aligning, setAligning] = useState(false)
  const [alignNote, setAlignNote] = useState('')
  const align = () => {
    setAligning(true)
    setAlignNote('')
    alignHere(model.alignment, { refName: model.refName || 'reference', start: model.start - 1, end: model.start })
      .then((result) => {
        if (result) {
          model.setAlignment(result.text)
          setAlignNote(result.note)
        } else {
          setAlignNote('No alignment source would take these sequences')
        }
      })
      .catch((e: unknown) => setAlignNote(e instanceof Error ? e.message : String(e)))
      .finally(() => setAligning(false))
  }

  const chooseRow = (row: string) => {
    const coordinates = parseRowName(row)
    model.setReference(coordinates ? { row, ...coordinates } : { row })
  }

  // Open MSA views (react-msaview): the alignment they display, and the tree
  // they draw, which is their own neighbor-joining one when no tree was given
  const views = msaViews(session as never)
  const [msaMenu, setMsaMenu] = useState<HTMLElement | undefined>(undefined)
  const takeFromMsaView = (view: MsaViewModel) => {
    setMsaMenu(undefined)
    try {
      const taken = msaViewAlignment(view)
      model.setAlignment(toStockholm(taken))
      chooseRow(taken.names[0]!)
      setAlignNote(
        taken.tree
          ? `${taken.names.length} rows and the tree the view draws`
          : `${taken.names.length} rows; the view draws no tree, so one is estimated`,
      )
    } catch (e: unknown) {
      setAlignNote(e instanceof Error ? e.message : String(e))
    }
  }

  // Whole-genome alignment tracks of the session (jbrowse-plugin-mafviewer):
  // a region of one is already an alignment in the reference's coordinates, so
  // it needs no aligning, only fetching.
  const maf = mafTracks(session as never)
  const [mafMenu, setMafMenu] = useState<HTMLElement | undefined>(undefined)
  const takeFromTrack = (trackId: string) => {
    setMafMenu(undefined)
    const region =
      model.region ??
      visibleRegions(session.views as unknown as ViewLike[], model.assemblyName, session.assemblyManager)[0]
    if (!region) {
      setAlignNote('Open a genome view at the region to take, or choose one with "Run on a region only"')
      return
    }
    setAligning(true)
    setAlignNote('')
    mafAlignment(session as never, trackId, region, model.assemblyName)
      .then(({ alignment: taken, referenceRow, note }) => {
        model.setAlignment(toStockholm(taken))
        chooseRow(referenceRow)
        setAlignNote(note)
      })
      .catch((e: unknown) => setAlignNote(e instanceof Error ? e.message : String(e)))
      .finally(() => setAligning(false))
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
        {unaligned && (
          <Button size="small" variant="contained" disabled={aligning} onClick={align}>
            {aligning ? 'Aligning…' : 'Align these sequences'}
          </Button>
        )}
        {maf.length > 0 && (
          <Button size="small" variant="outlined" disabled={aligning} onClick={(e) => setMafMenu(e.currentTarget)}>
            From alignment track…
          </Button>
        )}
        <Menu anchorEl={mafMenu} open={Boolean(mafMenu)} onClose={() => setMafMenu(undefined)}>
          {maf.map((track) => (
            <MenuItem key={track.trackId} onClick={() => takeFromTrack(track.trackId)}>
              {track.name}
            </MenuItem>
          ))}
        </Menu>
        {views.length > 0 && (
          <Button size="small" variant="outlined" onClick={(e) => setMsaMenu(e.currentTarget)}>
            From an MSA view…
          </Button>
        )}
        <Menu anchorEl={msaMenu} open={Boolean(msaMenu)} onClose={() => setMsaMenu(undefined)}>
          {views.map((view, index) => (
            <MenuItem key={view.id} onClick={() => takeFromMsaView(view)}>
              {viewLabel(view, index)}
            </MenuItem>
          ))}
        </Menu>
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
      {alignNote && (
        <Typography variant="caption" color="text.secondary">
          {alignNote}
        </Typography>
      )}
      <TextField
        multiline
        minRows={5}
        maxRows={12}
        value={model.alignment}
        onChange={(e) => model.setAlignment(e.target.value)}
        placeholder="# STOCKHOLM 1.0 … (with a #=GF NH tree line, or one is estimated), or unaligned FASTA to align here"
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
      <RegionRow model={model} alignment={alignment} />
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
            {model.cached ? ` (${model.cached} from saved results)` : ''}
          </Typography>
        ) : null}
      </Box>
      <SavedResults model={model} />
      {model.running ? <LinearProgress variant={model.total ? 'determinate' : 'indeterminate'} value={model.total ? (100 * model.done) / model.total : 0} /> : null}
    </Box>
  )
})

// Results on the alignment itself, through react-msaview: either onto a view
// that is already open or onto a new one. The coordinates are the alignment's
// own columns, so a column the reference has a gap in keeps its result, which
// the genome tracks cannot show.
const ShowOnAlignment = observer(function ShowOnAlignment({ model, result }: { model: Model; result: AnalysisResult }) {
  const { pluginManager } = getEnv<{ pluginManager: PluginManager }>(model)
  const session = getSession(model)
  const open = msaViews(session as never)
  const [menu, setMenu] = useState<HTMLElement | undefined>(undefined)
  const [note, setNote] = useState('')
  if (!open.length && !canLaunchMsaView(pluginManager as never)) return null

  const show = (view?: MsaViewModel) => {
    setMenu(undefined)
    const { tracks, notices } = columnTracks(result)
    if (!tracks.length) {
      setNote('These results have nothing that can be drawn on the alignment')
      return
    }
    // the alignment as it was run, which carries the tree the analysis used
    const msa = result.files['alignment.stk'] ?? model.alignment
    const parsed = parseAlignment(msa)
    const run = async () => {
      if (view) {
        sendColumnTracks(view, tracks, parsed)
        return `${tracks.length === 1 ? 'One track' : `${tracks.length} tracks`} on ${viewLabel(view, open.indexOf(view))}`
      }
      await launchMsaView(pluginManager as never, session, {
        msa,
        ...(parsed.tree ? { tree: parsed.tree } : {}),
        ...(model.referenceRow ? { query: model.referenceRow } : {}),
        tracks,
        name: `${findAnalysis(model.analysisId).name} on the alignment`,
      })
      return `${tracks.length === 1 ? 'One track' : `${tracks.length} tracks`} on a new MSA view`
    }
    run()
      .then((done) => setNote([done, ...notices].join('. ')))
      .catch((e: unknown) => setNote(e instanceof Error ? e.message : String(e)))
  }

  return (
    <>
      <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, flexWrap: 'wrap' }}>
        <Button size="small" variant="outlined" onClick={(e) => (open.length ? setMenu(e.currentTarget) : show())}>
          Show on the alignment…
        </Button>
        {note ? (
          <Typography variant="body2" color="text.secondary">
            {note}
          </Typography>
        ) : null}
      </Box>
      <Menu anchorEl={menu} open={Boolean(menu)} onClose={() => setMenu(undefined)}>
        {open.map((view, index) => (
          <MenuItem key={view.id} onClick={() => show(view)}>
            {viewLabel(view, index)}
          </MenuItem>
        ))}
        <MenuItem onClick={() => show()}>New MSA view</MenuItem>
      </Menu>
    </>
  )
})

const Results = observer(function Results({ model }: { model: Model }) {
  const { result } = model
  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', gap: 1.5, minWidth: 0 }}>
      {model.error ? <Alert severity="error" sx={{ whiteSpace: 'pre-wrap' }}>{model.error}</Alert> : null}
      {result ? (
        <>
          <Typography variant="subtitle2">Summary</Typography>
          {model.cached ? (
            <Typography variant="body2" color="text.secondary">
              {model.cached === model.total ? `All ${model.total}` : `${model.cached} of ${model.total}`} xrate runs reused saved results
            </Typography>
          ) : null}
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
          {(result.tables ?? []).map((table) => (
            <Box key={table.id}>
              <Typography variant="subtitle2">{table.name}</Typography>
              {table.description ? (
                <Typography variant="caption" color="text.secondary" component="div" sx={{ mb: 0.5 }}>
                  {table.description}
                </Typography>
              ) : null}
              {table.rows.length ? (
                <Table size="small">
                  <TableHead>
                    <TableRow>
                      {table.columns.map((column) => (
                        <TableCell key={column.key} title={column.help}>
                          {column.label}
                        </TableCell>
                      ))}
                    </TableRow>
                  </TableHead>
                  <TableBody>
                    {table.rows.map((row, i) => (
                      <TableRow key={i}>
                        {table.columns.map((column) => (
                          <TableCell key={column.key}>{row[column.key] ?? ''}</TableCell>
                        ))}
                      </TableRow>
                    ))}
                  </TableBody>
                </Table>
              ) : (
                <Typography variant="body2" color="text.secondary">
                  Nothing to show.
                </Typography>
              )}
            </Box>
          ))}
          {result.tracks.length ? (
            <>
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
            </>
          ) : null}
          <ShowOnAlignment model={model} result={result} />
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
      <LogPanel model={model} />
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
