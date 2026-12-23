// xrate's log: which tags to turn on, and the lines they produced.

import React, { useMemo, useState } from 'react'

import {
  Autocomplete,
  Box,
  Button,
  Checkbox,
  Chip,
  FormControlLabel,
  TextField,
  Tooltip,
  Typography,
} from '@mui/material'
import { observer } from 'mobx-react'

import { type LogTag, logTags } from '../../logTags'

const mono = { fontFamily: 'monospace', fontSize: 12 }

// The tags a run is most often started with, offered as buttons so that the
// common cases need no scrolling through the whole list.
const SUGGESTED = ['XRATE', 'ECFG_EM', 'RATE_EM_PROGRESS', 'ECFGDP', 'ALLOC']

export interface LogModel {
  log: string[]
  logTruncated: boolean
  logTags: readonly string[]
  logToConsole: boolean
  running: boolean
  setLogTags(tags: string[]): void
  setLogToConsole(to: boolean): void
  clearLog(): void
}

function download(name: string, text: string) {
  const url = URL.createObjectURL(new Blob([text], { type: 'text/plain' }))
  const link = document.createElement('a')
  link.href = url
  link.download = name
  link.click()
  setTimeout(() => URL.revokeObjectURL(url), 1000)
}

const LogPanel = observer(function LogPanel({ model }: { model: LogModel }) {
  const [show, setShow] = useState(false)
  const [filter, setFilter] = useState('')
  const selected = useMemo(() => logTags.filter((t) => model.logTags.includes(t.name)), [model.logTags])

  // A filter that is a valid regular expression is used as one; one that is
  // not is matched literally, so that typing an unfinished '(' narrows the
  // lines rather than emptying them.
  const match = useMemo(() => {
    if (!filter) return undefined
    try {
      return new RegExp(filter, 'i')
    } catch {
      const literal = filter.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')
      return new RegExp(literal, 'i')
    }
  }, [filter])
  const lines = useMemo(() => (match ? model.log.filter((line) => match.test(line)) : model.log), [model.log, match])

  const toggle = (name: string) => {
    const on = model.logTags.includes(name)
    model.setLogTags(on ? model.logTags.filter((t) => t !== name) : [...model.logTags, name])
  }

  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', gap: 1 }}>
      <Typography variant="subtitle2">xrate's log</Typography>
      <Typography variant="body2" color="text.secondary">
        Messages above level 6 are shown whatever the tags. A tag turns on its own messages at every
        level, which for some runs to tens of thousands of lines: the panel keeps the last 2,000, and
        the console keeps all of them.
      </Typography>
      <Box sx={{ display: 'flex', gap: 0.5, flexWrap: 'wrap' }}>
        {SUGGESTED.map((name) => {
          const tag = logTags.find((t) => t.name === name)
          return tag ? (
            <Tooltip key={name} title={tag.description}>
              <Chip
                size="small"
                label={name}
                variant={model.logTags.includes(name) ? 'filled' : 'outlined'}
                color={model.logTags.includes(name) ? 'primary' : 'default'}
                onClick={() => toggle(name)}
                disabled={model.running}
              />
            </Tooltip>
          ) : null
        })}
      </Box>
      <Autocomplete
        multiple
        size="small"
        disabled={model.running}
        options={logTags}
        value={selected}
        isOptionEqualToValue={(a: LogTag, b: LogTag) => a.name === b.name}
        getOptionLabel={(tag: LogTag) => tag.name}
        onChange={(_event, tags: LogTag[]) => model.setLogTags(tags.map((t) => t.name))}
        filterOptions={(options: LogTag[], state: { inputValue: string }) => {
          const text = state.inputValue.toLowerCase()
          return text
            ? options.filter(
                (t) => t.name.toLowerCase().includes(text) || t.description.toLowerCase().includes(text),
              )
            : options
        }}
        renderOption={(props, tag: LogTag) => (
          <li {...props} key={tag.name}>
            <Box>
              <Typography variant="body2" sx={mono}>
                {tag.name}
              </Typography>
              <Typography variant="caption" color="text.secondary">
                {tag.description}
              </Typography>
            </Box>
          </li>
        )}
        renderInput={(params) => (
          <TextField
            {...params}
            label="Logging tags"
            placeholder={selected.length ? '' : 'Search by name or by what it shows'}
            helperText={`${logTags.length} tags; search matches the description too`}
          />
        )}
      />
      <Box sx={{ display: 'flex', gap: 1, alignItems: 'center', flexWrap: 'wrap' }}>
        <FormControlLabel
          control={
            <Checkbox
              size="small"
              checked={model.logToConsole}
              onChange={(e) => model.setLogToConsole(e.target.checked)}
            />
          }
          label={<Typography variant="body2">Also write to the browser console</Typography>}
        />
        {model.log.length ? (
          <>
            <Button size="small" onClick={() => setShow(!show)}>
              {show ? 'Hide' : 'Show'} {model.log.length.toLocaleString()} line
              {model.log.length === 1 ? '' : 's'}
            </Button>
            <Button size="small" onClick={() => download('xrate.log', model.log.join('\n'))}>
              Download
            </Button>
            <Button size="small" onClick={() => model.clearLog()} disabled={model.running}>
              Clear
            </Button>
          </>
        ) : null}
      </Box>
      {show && model.log.length ? (
        <>
          <TextField
            size="small"
            label="Filter"
            value={filter}
            onChange={(e) => setFilter(e.target.value)}
            placeholder="Text, or a regular expression"
            helperText={
              match
                ? `${lines.length.toLocaleString()} of ${model.log.length.toLocaleString()} lines match`
                : undefined
            }
          />
          {model.logTruncated ? (
            <Typography variant="caption" color="text.secondary">
              Earlier lines have been dropped: the panel keeps the most recent 2,000. Turn on the
              console to keep the whole log.
            </Typography>
          ) : null}
          <Box
            component="pre"
            sx={{ ...mono, m: 0, p: 1, bgcolor: 'action.hover', borderRadius: 1, overflow: 'auto', maxHeight: 320 }}
          >
            {lines.join('\n')}
          </Box>
        </>
      ) : null}
    </Box>
  )
})

export default LogPanel
