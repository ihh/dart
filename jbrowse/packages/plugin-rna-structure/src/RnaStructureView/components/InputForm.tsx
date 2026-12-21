import React, { useState } from 'react'

import { Alert, Button, TextField, Typography } from '@mui/material'

import { tryParseStructure } from '../../notation'
import { splitRecord } from '../../record'

import type { RnaStructureViewModel } from '../model'

/** Pasted sequence and structure, for drawing a structure that is not a feature. */
export default function InputForm({ model }: { model: RnaStructureViewModel }) {
  const [name, setName] = useState(model.name)
  const [sequence, setSequence] = useState(model.sequence)
  const [structure, setStructure] = useState(model.structure)
  const parsed = structure.trim() ? tryParseStructure(structure) : {}
  const submit = () => {
    // a FASTA or Vienna record pasted whole into the sequence box
    let inputs = { name, sequence, structure }
    if (!structure.trim() && /\n/.test(sequence.trim())) {
      const record = splitRecord(sequence)
      inputs = { name: name || record.name || '', sequence: record.sequence, structure: record.structure ?? '' }
    }
    model.setInputs(inputs)
    model.setEditing(false)
  }
  return (
    <div style={{ display: 'flex', flexDirection: 'column', gap: 8, padding: 8 }} data-testid="rna-structure-form">
      <Typography variant="body2">
        Paste a sequence and its structure in dot-bracket, WUSS or xrate notation (or a FASTA or Vienna record with the
        structure as its last line, in the sequence box).
      </Typography>
      <TextField size="small" label="Name" value={name} onChange={(e) => setName(e.target.value)} />
      <TextField
        label="Sequence"
        multiline
        minRows={2}
        value={sequence}
        onChange={(e) => setSequence(e.target.value)}
        slotProps={{ htmlInput: { spellCheck: false, style: { fontFamily: 'monospace' } } }}
      />
      <TextField
        label="Structure"
        multiline
        minRows={2}
        value={structure}
        onChange={(e) => setStructure(e.target.value)}
        error={Boolean(parsed.error)}
        helperText={parsed.error ?? (parsed.structure ? `${parsed.structure.length} positions, ${parsed.structure.pairs.length} base pairs` : ' ')}
        slotProps={{ htmlInput: { spellCheck: false, style: { fontFamily: 'monospace' } } }}
      />
      {parsed.structure && sequence.trim() && !/\n/.test(sequence.trim()) && sequence.replace(/\s+/g, '').length !== parsed.structure.length ? (
        <Alert severity="warning">
          The sequence has {sequence.replace(/\s+/g, '').length} bases and the structure {parsed.structure.length} positions.
        </Alert>
      ) : null}
      <div style={{ display: 'flex', gap: 8 }}>
        <Button variant="contained" onClick={submit} disabled={Boolean(parsed.error) || (!structure.trim() && !sequence.trim())}>
          Draw
        </Button>
        {model.structure ? (
          <Button variant="outlined" onClick={() => model.setEditing(false)}>
            Cancel
          </Button>
        ) : null}
      </div>
    </div>
  )
}
