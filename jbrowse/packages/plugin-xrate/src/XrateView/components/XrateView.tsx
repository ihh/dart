import React, { useMemo, useState } from 'react'

import { getSession, isSessionWithAddTracks } from '@jbrowse/core/util'
import { isSameAssemblyName } from '@jbrowse/core/util/tracks'
import {
  Alert,
  Box,
  Button,
  Checkbox,
  FormControl,
  FormControlLabel,
  InputLabel,
  MenuItem,
  Select,
  Tab,
  Tabs,
  TextField,
  Typography,
} from '@mui/material'
import { observer } from 'mobx-react'

import { parseRowName, parseStockholm } from '../../core/annotations'
import { splitArgs } from '../../args'
import { XrateClient } from '../../xrate/xrate-client.js'
import { xrateBaseUrl } from '../../xrateBase'

import type stateModel from '../stateModel'
import type { Instance } from '@jbrowse/mobx-state-tree'

type XrateViewModel = Instance<typeof stateModel>

const PRESETS: [string, string][] = [
  ['rev', 'general reversible nucleotide substitution'],
  ['irrev', 'general irreversible nucleotide substitution'],
  ['dinuc', 'dinucleotide substitution'],
  ['codon', 'codon substitution'],
  ['aa', 'amino acid substitution'],
  ['aa2', 'amino acids, 2 hidden rate classes'],
  ['aa3', 'amino acids, 3 hidden rate classes'],
  ['aa4', 'amino acids, 4 hidden rate classes'],
  ['pfold', 'RNA secondary structure (Pfold)'],
]

const ALIGNMENT_FILE = 'alignment.stk'
const GRAMMAR_FILE = 'grammar.eg'
const mono = { fontFamily: 'monospace', fontSize: 12 }

// xrate runs in a Web Worker of its own, shared by all xrate views.
let client: XrateClient | undefined
function xrate() {
  client ??= new XrateClient({ workerUrl: `${xrateBaseUrl()}xrate-worker.js` })
  return client
}

function commandLine(model: XrateViewModel) {
  const args = model.useGrammar ? ['-g', GRAMMAR_FILE] : ['-p', model.preset]
  return [...args, ...splitArgs(model.options), ALIGNMENT_FILE]
}

async function run(model: XrateViewModel) {
  model.startRun()
  const files: Record<string, string> = { [ALIGNMENT_FILE]: model.alignment }
  if (model.useGrammar) files[GRAMMAR_FILE] = model.grammar
  try {
    const result = await xrate().run({
      args: commandLine(model),
      files,
      onStderr: (line: string) => model.appendLog(line),
    })
    model.finishRun(result)
  } catch (error) {
    model.failRun(error instanceof Error ? error.message : String(error))
  }
}

function FileButton({ label, onText }: { label: string; onText: (text: string) => void }) {
  return (
    <Button size="small" variant="outlined" component="label">
      {label}
      <input
        type="file"
        hidden
        onChange={(event) => {
          const file = event.target.files?.[0]
          if (file) file.text().then(onText)
          event.target.value = ''
        }}
      />
    </Button>
  )
}

function download(name: string, text: string) {
  const url = URL.createObjectURL(new Blob([text], { type: 'text/plain' }))
  const link = document.createElement('a')
  link.href = url
  link.download = name
  link.click()
  setTimeout(() => URL.revokeObjectURL(url), 1000)
}

const Inputs = observer(function Inputs({ model }: { model: XrateViewModel }) {
  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', gap: 1.5 }}>
      <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
        <Typography variant="subtitle2" sx={{ flex: 1 }}>
          Alignment (Stockholm format)
        </Typography>
        <FileButton label="Open file…" onText={(text) => model.setAlignment(text)} />
      </Box>
      <TextField
        multiline
        minRows={6}
        maxRows={14}
        value={model.alignment}
        onChange={(event) => model.setAlignment(event.target.value)}
        placeholder="# STOCKHOLM 1.0 … (give the tree as a #=GF NH line, or add the option -nj)"
        slotProps={{ input: { style: mono }, htmlInput: { spellCheck: false } }}
      />
      <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, flexWrap: 'wrap' }}>
        <FormControlLabel
          control={<Checkbox checked={model.useGrammar} onChange={(event) => model.setUseGrammar(event.target.checked)} />}
          label="Use my own grammar"
        />
        {model.useGrammar ? (
          <FileButton label="Open grammar…" onText={(text) => model.setGrammar(text)} />
        ) : (
          <FormControl size="small" sx={{ minWidth: 260 }}>
            <InputLabel id={`${model.id}-preset`}>Built-in model</InputLabel>
            <Select
              labelId={`${model.id}-preset`}
              label="Built-in model"
              value={model.preset}
              onChange={(event) => model.setPreset(event.target.value)}
            >
              {PRESETS.map(([name, description]) => (
                <MenuItem key={name} value={name}>
                  {name}: {description}
                </MenuItem>
              ))}
            </Select>
          </FormControl>
        )}
      </Box>
      {model.useGrammar ? (
        <TextField
          multiline
          minRows={6}
          maxRows={14}
          value={model.grammar}
          onChange={(event) => model.setGrammar(event.target.value)}
          placeholder="An xrate grammar"
          slotProps={{ input: { style: mono }, htmlInput: { spellCheck: false } }}
        />
      ) : null}
      <TextField
        size="small"
        label="Options"
        value={model.options}
        onChange={(event) => model.setOptions(event.target.value)}
        placeholder="e.g. -s -t trained.eg -nj"
        slotProps={{ input: { style: mono }, htmlInput: { spellCheck: false } }}
      />
      <Typography variant="body2" sx={{ ...mono, color: 'text.secondary' }}>
        $ xrate {commandLine(model).join(' ')}
      </Typography>
      <Box sx={{ display: 'flex', gap: 1 }}>
        <Button variant="contained" disabled={model.running || !model.alignment.trim()} onClick={() => run(model)}>
          {model.running ? 'Running…' : 'Run xrate'}
        </Button>
        {model.running ? (
          <Button variant="outlined" onClick={() => xrate().cancel()}>
            Stop
          </Button>
        ) : null}
      </Box>
    </Box>
  )
})

const Results = observer(function Results({ model }: { model: XrateViewModel }) {
  const [tab, setTab] = useState(0)
  const { result } = model
  const outputs: [string, string][] = []
  if (result) {
    if (result.stdout) outputs.push(['xrate-output.stk', result.stdout])
    for (const [name, content] of Object.entries(result.files)) {
      if (typeof content === 'string') outputs.push([name, content])
    }
  }
  outputs.push(['xrate.log', result ? result.stderr : model.log])
  const index = Math.min(tab, outputs.length - 1)
  const [name, text] = outputs[index]!
  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', gap: 1, minWidth: 0 }}>
      {model.error ? <Alert severity="error">{model.error}</Alert> : null}
      {result && result.exitCode !== 0 ? (
        <Alert severity="error">xrate stopped with an error (exit status {result.exitCode}); see the log.</Alert>
      ) : null}
      <Box sx={{ display: 'flex', alignItems: 'center' }}>
        <Tabs value={index} onChange={(_, value: number) => setTab(value)} variant="scrollable" sx={{ flex: 1 }}>
          {outputs.map(([label]) => (
            <Tab key={label} label={label === 'xrate-output.stk' ? 'Output' : label === 'xrate.log' ? 'Log' : label} />
          ))}
        </Tabs>
        <Button size="small" disabled={!text} onClick={() => download(name, text)}>
          Download
        </Button>
      </Box>
      <Box
        component="pre"
        sx={{ ...mono, m: 0, p: 1, bgcolor: 'action.hover', borderRadius: 1, overflow: 'auto', maxHeight: 360, minHeight: 120 }}
      >
        {text || (model.running ? 'Running…' : 'Results appear here.')}
      </Box>
      {result && result.exitCode === 0 ? <AddTrack model={model} /> : null}
    </Box>
  )
})

// Adds a track that shows one of xrate's annotations on the genome.
const AddTrack = observer(function AddTrack({ model }: { model: XrateViewModel }) {
  const session = getSession(model)
  const rows = useMemo(() => [...(parseStockholm(model.alignment)[0]?.rows.keys() ?? [])], [model.alignment])
  const tags = useMemo(
    () => [...(parseStockholm(model.result?.stdout ?? '')[0]?.columnAnnotations.keys() ?? [])],
    [model.result],
  )
  const choices = [...tags.map((tag) => `gc:${tag}`), 'wiggle', 'gff']
  const [annotation, setAnnotation] = useState(choices[0]!)
  const [row, setRow] = useState(rows[0] ?? '')
  const fromName = parseRowName(row)
  const [assembly, setAssembly] = useState(session.assemblyNames[0] ?? '')
  const [refName, setRefName] = useState(fromName?.refName ?? '')
  const [start, setStart] = useState(fromName ? String(fromName.start) : '1')
  const [reverse, setReverse] = useState(fromName?.reverse ?? false)

  const chooseRow = (name: string) => {
    setRow(name)
    const coordinates = parseRowName(name)
    if (coordinates) {
      setRefName(coordinates.refName)
      setStart(String(coordinates.start))
      setReverse(coordinates.reverse)
    }
  }

  const add = () => {
    if (!isSessionWithAddTracks(session)) {
      session.notify('This JBrowse session cannot add tracks', 'error')
      return
    }
    const kind = annotation.split(':')[0]
    const trackId = `xrate-${model.id}-${Date.now()}`
    const label = model.useGrammar ? 'grammar' : model.preset
    session.addSessionTrackConf({
      type: kind === 'wiggle' ? 'QuantitativeTrack' : 'FeatureTrack',
      trackId,
      name: `xrate ${annotation} (${label})`,
      category: ['xrate'],
      assemblyNames: [assembly],
      adapter: {
        type: 'XrateAdapter',
        alignment: model.alignment,
        grammar: model.useGrammar ? model.grammar : '',
        preset: model.preset,
        arguments: splitArgs(model.options).filter((arg) => arg !== '-noa'),
        annotation,
        referenceRow: row,
        refName,
        start: Number(start) || 1,
        reverse,
      },
    })
    let shown = 0
    // only the views on the track's own assembly: JBrowse refuses a track from
    // another one, and a view that refused it has not shown it. The names
    // compare through the aliases, as showTrack itself compares them.
    for (const view of session.views as { type: string; assemblyNames?: string[]; showTrack?: (id: string) => void }[]) {
      if (
        view.type === 'LinearGenomeView' &&
        view.showTrack &&
        view.assemblyNames?.some((name) => isSameAssemblyName(name, assembly, session.assemblyManager))
      ) {
        view.showTrack(trackId)
        shown++
      }
    }
    session.notify(
      shown ? `Added the track "xrate ${annotation}"` : `Added the track; open a linear genome view on ${assembly} to see it`,
      'success',
    )
  }

  return (
    <Box sx={{ border: 1, borderColor: 'divider', borderRadius: 1, p: 1.5, display: 'flex', flexDirection: 'column', gap: 1.5 }}>
      <Typography variant="subtitle2">Show an annotation on the genome</Typography>
      <Typography variant="body2" color="text.secondary">
        The track maps alignment columns to the genome through one row of the alignment. xrate runs again when the
        track is drawn.
      </Typography>
      <Box sx={{ display: 'flex', gap: 1, flexWrap: 'wrap' }}>
        <FormControl size="small" sx={{ minWidth: 180 }}>
          <InputLabel id={`${model.id}-annotation`}>Annotation</InputLabel>
          <Select labelId={`${model.id}-annotation`} label="Annotation" value={annotation} onChange={(e) => setAnnotation(e.target.value)}>
            {choices.map((choice) => (
              <MenuItem key={choice} value={choice}>
                {choice.startsWith('gc:') ? `#=GC ${choice.slice(3)}` : choice === 'wiggle' ? 'Wiggle track (if the grammar has one)' : 'GFF features (if the grammar has them)'}
              </MenuItem>
            ))}
          </Select>
        </FormControl>
        <FormControl size="small" sx={{ minWidth: 180 }}>
          <InputLabel id={`${model.id}-row`}>Reference row</InputLabel>
          <Select labelId={`${model.id}-row`} label="Reference row" value={row} onChange={(e) => chooseRow(e.target.value)}>
            {rows.map((name) => (
              <MenuItem key={name} value={name}>
                {name}
              </MenuItem>
            ))}
          </Select>
        </FormControl>
        <FormControl size="small" sx={{ minWidth: 140 }}>
          <InputLabel id={`${model.id}-assembly`}>Assembly</InputLabel>
          <Select labelId={`${model.id}-assembly`} label="Assembly" value={assembly} onChange={(e) => setAssembly(e.target.value)}>
            {session.assemblyNames.map((name) => (
              <MenuItem key={name} value={name}>
                {name}
              </MenuItem>
            ))}
          </Select>
        </FormControl>
      </Box>
      <Box sx={{ display: 'flex', gap: 1, flexWrap: 'wrap', alignItems: 'center' }}>
        <TextField size="small" label="Reference sequence" value={refName} onChange={(e) => setRefName(e.target.value)} />
        <TextField
          size="small"
          label="Start (1-based)"
          type="number"
          value={start}
          onChange={(e) => setStart(e.target.value)}
          sx={{ width: 150 }}
        />
        <FormControlLabel
          control={<Checkbox checked={reverse} onChange={(e) => setReverse(e.target.checked)} />}
          label="Reverse strand"
        />
        <Button variant="contained" disabled={!assembly || !refName || !row} onClick={add}>
          Add track
        </Button>
      </Box>
    </Box>
  )
})

const XrateView = observer(function XrateView({ model }: { model: XrateViewModel }) {
  const wide = model.width > 1000
  return (
    <Box sx={{ p: 2, display: 'grid', gap: 2, gridTemplateColumns: wide ? 'minmax(0, 2fr) minmax(0, 3fr)' : 'minmax(0, 1fr)' }}>
      <Inputs model={model} />
      <Results model={model} />
    </Box>
  )
})

export default XrateView
