import React, { useState } from 'react'

import { Alert, Button, Checkbox, FormControlLabel, Link, TextField, Typography } from '@mui/material'
import { observer } from 'mobx-react'

import { downloadText, fileName, storedEmail, storeEmail } from '../../browser'
import RemoteSvg from '../../components/RemoteSvg'
import { isEmail, rnaCanvasUrl } from '../../r2dt'

import type { RnaStructureViewModel } from '../model'

/** Drawing with R2DT: asks for the user's email and permission before sending anything. */
const R2dtPanel = observer(function R2dtPanel({ model }: { model: RnaStructureViewModel }) {
  const [email, setEmail] = useState(storedEmail)
  const [sendStructure, setSendStructure] = useState(true)
  const { r2dt } = model
  const sequence = model.prepared.value?.sequence
  const submit = () => {
    storeEmail(email.trim())
    void model.drawWithR2dt(email.trim(), sendStructure)
  }
  if (r2dt.state === 'done') {
    const { result } = r2dt
    return (
      <div data-testid="rna-structure-r2dt">
        <div style={{ display: 'flex', gap: 8, alignItems: 'center', flexWrap: 'wrap', marginBottom: 4 }}>
          <Typography variant="body2">
            R2DT job {result.jobId}
            {result.template ? `, template ${result.template}` : ''}
            {result.source ? ` (${result.source})` : ''}
          </Typography>
          <Button size="small" variant="outlined" onClick={() => downloadText(fileName(`${model.name || 'structure'}-r2dt`, 'svg'), result.svg)}>
            Download SVG
          </Button>
          <Link href={rnaCanvasUrl(result.jsonUrl)} target="_blank" rel="noopener noreferrer">
            Open in RNAcanvas
          </Link>
          <Button size="small" onClick={() => model.setR2dt({ state: 'idle' })}>
            New job
          </Button>
        </div>
        <RemoteSvg svg={result.svg} zoom={model.zoom} alt="Secondary structure drawn by R2DT" />
      </div>
    )
  }
  return (
    <div style={{ display: 'flex', flexDirection: 'column', gap: 8, maxWidth: 640, padding: 8 }} data-testid="rna-structure-r2dt">
      <Alert severity="info">
        R2DT draws structures in the standard layouts of its template library (rRNA, tRNA, RNase P, Rfam families).
        It runs on EMBL-EBI&apos;s servers: drawing with it sends this sequence
        {sendStructure ? ' and structure' : ''} to EBI, with your email address, which EBI requires. The address is kept
        in this browser only. See{' '}
        <Link href="https://www.ebi.ac.uk/about/terms-of-use" target="_blank" rel="noopener noreferrer">
          EBI&apos;s terms of use
        </Link>
        .
      </Alert>
      {!sequence ? <Alert severity="warning">There is no sequence to send.</Alert> : null}
      <TextField
        size="small"
        label="Your email address (for EBI)"
        type="email"
        value={email}
        onChange={(e) => setEmail(e.target.value)}
        error={email !== '' && !isEmail(email)}
      />
      <FormControlLabel
        control={<Checkbox checked={sendStructure} onChange={(e) => setSendStructure(e.target.checked)} />}
        label="Send this structure (R2DT draws these pairs rather than folding the sequence to a template)"
      />
      <div style={{ display: 'flex', gap: 8, alignItems: 'center' }}>
        <Button
          variant="contained"
          onClick={submit}
          disabled={!isEmail(email) || !sequence || r2dt.state === 'running'}
        >
          Send to EBI and draw
        </Button>
        {r2dt.state === 'running' ? (
          <>
            <Typography variant="body2">{r2dt.status}…</Typography>
            <Button onClick={() => model.cancel()}>Cancel</Button>
          </>
        ) : null}
      </div>
      {r2dt.state === 'error' ? (
        <Alert severity={r2dt.kind === 'no-match' ? 'warning' : 'error'} data-testid="rna-structure-r2dt-error">
          {r2dt.error}
        </Alert>
      ) : null}
    </div>
  )
})

export default R2dtPanel
