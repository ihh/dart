import React, { useEffect } from 'react'

import { Alert, Button, Link, Typography } from '@mui/material'
import { observer } from 'mobx-react'

import { downloadText, fileName } from '../../browser'
import RemoteSvg from '../../components/RemoteSvg'
import { rnacentralPage } from '../../rnacentral'

import type { RnaStructureViewModel } from '../model'

/** RNAcentral's precomputed diagram: only the URS identifier is sent. */
const RnacentralPanel = observer(function RnacentralPanel({ model }: { model: RnaStructureViewModel }) {
  const { rnacentral, urs } = model
  useEffect(() => {
    if (urs && model.rnacentral.state === 'idle') {
      void model.fetchRnacentral()
    }
  }, [model, urs])
  if (!urs) {
    return <Alert severity="info">This structure has no RNAcentral identifier (URS…).</Alert>
  }
  return (
    <div data-testid="rna-structure-rnacentral">
      <div style={{ display: 'flex', gap: 8, alignItems: 'center', flexWrap: 'wrap', marginBottom: 4 }}>
        <Typography variant="body2">
          RNAcentral&apos;s diagram of{' '}
          <Link href={rnacentralPage(urs.replace(/_\d+$/, ''))} target="_blank" rel="noopener noreferrer">
            {urs}
          </Link>{' '}
          (fetched from rnacentral.org; only the identifier is sent)
        </Typography>
        {rnacentral.state === 'done' ? (
          <Button size="small" variant="outlined" onClick={() => downloadText(fileName(`${urs}-rnacentral`, 'svg'), rnacentral.result.svg)}>
            Download SVG
          </Button>
        ) : null}
        {rnacentral.state === 'error' ? (
          <Button size="small" onClick={() => void model.fetchRnacentral()}>
            Try again
          </Button>
        ) : null}
      </div>
      {rnacentral.state === 'running' ? <Typography variant="body2">{rnacentral.status}…</Typography> : null}
      {rnacentral.state === 'error' ? (
        <Alert severity={rnacentral.kind === 'not-found' ? 'warning' : 'error'} data-testid="rna-structure-rnacentral-error">
          {rnacentral.error}
        </Alert>
      ) : null}
      {rnacentral.state === 'done' ? (
        <RemoteSvg svg={rnacentral.result.svg} zoom={model.zoom} alt={`Secondary structure of ${urs} from RNAcentral`} />
      ) : null}
    </div>
  )
})

export default RnacentralPanel
