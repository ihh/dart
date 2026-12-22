// Choosing a grammar: one from the library, a file of your own, or the text
// itself. The library is served beside the plugin and fetched when the field
// is first opened, so a session that never trains never fetches it.

import React, { useEffect, useState } from 'react'

import { Autocomplete, Box, Button, TextField, Typography } from '@mui/material'

import { type LibraryGrammar, grammarLabel, grammarLibrary, libraryGrammar } from '../../core/grammarLibrary'
import { grammarParameters } from '../../core/xrateOutput'
import { grammarWindowing } from '../../core/mixing'

const mono = { fontFamily: 'monospace', fontSize: 12 }

// What the grammar is, read from the text: its class, whether it has
// base-pairing rules, and how many named parameters it declares.
function describe(text: string) {
  if (!text.trim()) return 'No grammar'
  let windowing
  try {
    windowing = grammarWindowing(text)
  } catch (error) {
    return error instanceof Error ? error.message : String(error)
  }
  const parameters = Object.keys(grammarParameters(text)).length
  const paired = windowing.pairEmissions || windowing.bifurcations
  return [
    `${windowing.emittingStates.length} emitting state${windowing.emittingStates.length === 1 ? '' : 's'}`,
    windowing.columnsPerEmission === 3 ? 'codon model' : undefined,
    paired ? 'base-pairing rules' : undefined,
    parameters ? `${parameters} named parameter${parameters === 1 ? '' : 's'}` : 'no named parameters (the rates are trained directly)',
  ]
    .filter(Boolean)
    .join(', ')
}

export default function GrammarField({
  label,
  help,
  value,
  onChange,
}: {
  label: string
  help?: string
  value: string
  onChange: (text: string) => void
}) {
  const [library, setLibrary] = useState<LibraryGrammar[]>()
  const [chosen, setChosen] = useState<LibraryGrammar | null>(null)
  const [problem, setProblem] = useState('')
  const [loading, setLoading] = useState(false)

  useEffect(() => {
    let live = true
    grammarLibrary()
      .then((l) => {
        if (live) setLibrary(l.grammars)
      })
      .catch((error: unknown) => {
        if (live) setProblem(error instanceof Error ? error.message : String(error))
      })
    return () => {
      live = false
    }
  }, [])

  const choose = (grammar: LibraryGrammar | null) => {
    setChosen(grammar)
    setProblem('')
    if (!grammar) return
    setLoading(true)
    libraryGrammar(grammar.path)
      .then(onChange)
      .catch((error: unknown) => setProblem(error instanceof Error ? error.message : String(error)))
      .finally(() => setLoading(false))
  }

  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', gap: 1, width: '100%' }}>
      <Box sx={{ display: 'flex', alignItems: 'center', gap: 1, flexWrap: 'wrap' }}>
        <Autocomplete
          size="small"
          sx={{ minWidth: 340, flex: 1 }}
          options={library ?? []}
          loading={!library && !problem}
          value={chosen}
          onChange={(_, grammar) => choose(grammar)}
          getOptionLabel={grammarLabel}
          isOptionEqualToValue={(a, b) => a.path === b.path}
          renderInput={(params) => (
            <TextField
              {...params}
              label={`${label} from the library`}
              helperText={problem || (library ? `${library.length} grammars` : 'loading…')}
              error={Boolean(problem)}
            />
          )}
        />
        <Button size="small" variant="outlined" component="label" disabled={loading}>
          Open grammar…
          <input
            type="file"
            hidden
            onChange={(event) => {
              const file = event.target.files?.[0]
              if (file)
                file.text().then((text) => {
                  setChosen(null)
                  onChange(text)
                })
              event.target.value = ''
            }}
          />
        </Button>
      </Box>
      <TextField
        multiline
        minRows={4}
        maxRows={14}
        value={value}
        onChange={(event) => {
          setChosen(null)
          onChange(event.target.value)
        }}
        label={label}
        helperText={describe(value)}
        slotProps={{ input: { style: mono }, htmlInput: { spellCheck: false } }}
      />
      {help ? (
        <Typography variant="caption" color="text.secondary">
          {help}
        </Typography>
      ) : null}
    </Box>
  )
}
