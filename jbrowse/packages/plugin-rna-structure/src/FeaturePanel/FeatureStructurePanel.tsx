import React, { useEffect, useMemo, useRef, useState } from 'react'

import { getSession } from '@jbrowse/core/util'
import { Alert, Button, Typography } from '@mui/material'
import { observer } from 'mobx-react'

import { copyText, downloadText, fileName, svgFile } from '../browser'
import BuiltinDiagram from '../components/BuiltinDiagram'
import ProbabilityLegend from '../components/ProbabilityLegend'
import StructureSummary from '../components/StructureSummary'
import { useWidth } from '../components/useWidth'
import { structureAttributeNames } from '../config'
import { prepareStructure, sourceFromFeature, structureAttribute } from '../feature'
import { fetchGenomeSequence } from '../genomeSequence'

import type { PreparedStructure, StructureSource } from '../feature'
import type { PanelProps } from '.'
import type { AbstractSessionModel } from '@jbrowse/core/util'
import type { IAnyStateTreeNode } from '@jbrowse/mobx-state-tree'

interface WidgetLike {
  view?: { assemblyNames?: string[] }
}

type GenomeSequence = { state: 'none' } | { state: 'loading' } | { state: 'done'; seq: string } | { state: 'error'; error: string }

function useGenomeSequence(session: AbstractSessionModel | undefined, assemblyName: string | undefined, source?: StructureSource) {
  const [result, setResult] = useState<GenomeSequence>({ state: 'none' })
  const needed = source && !source.sequence && source.location && assemblyName ? source.location : undefined
  const key = needed ? `${assemblyName}:${needed.refName}:${needed.start}-${needed.end}:${needed.strand}` : ''
  useEffect(() => {
    if (!needed || !session || !assemblyName) {
      setResult({ state: 'none' })
      return undefined
    }
    let cancelled = false
    setResult({ state: 'loading' })
    fetchGenomeSequence(session, assemblyName, needed).then(
      (seq) => !cancelled && setResult({ state: 'done', seq }),
      (e: unknown) => !cancelled && setResult({ state: 'error', error: e instanceof Error ? e.message : String(e) }),
    )
    return () => {
      cancelled = true
    }
    // the key stands for the location
  }, [key, session])
  return result
}

/** The "Secondary structure" section of a feature's details. */
const FeatureStructurePanel = observer(function FeatureStructurePanel({ feature, model }: PanelProps) {
  const session = model ? getSession(model as IAnyStateTreeNode) : undefined
  // (compared as text, so that the memos below hold across renders)
  const namesKey = structureAttributeNames(session).join('\n')
  const assemblyName = (model as WidgetLike | undefined)?.view?.assemblyNames?.[0]
  const source = useMemo(
    () => sourceFromFeature(feature, namesKey.split('\n'), assemblyName),
    [feature, namesKey, assemblyName],
  )
  const attribute = structureAttribute(feature, namesKey.split('\n'))?.name
  const genome = useGenomeSequence(session, assemblyName, source)
  const [ref, width] = useWidth<HTMLDivElement>()
  const diagramRef = useRef<HTMLDivElement>(null)
  const [message, setMessage] = useState('')

  const prepared = useMemo((): { value?: PreparedStructure; error?: string } => {
    if (!source) {
      return {}
    }
    try {
      const sequence = source.sequence ?? (genome.state === 'done' ? genome.seq : undefined)
      return { value: prepareStructure({ ...source, sequence }) }
    } catch (e) {
      return { error: e instanceof Error ? e.message : String(e) }
    }
  }, [source, genome])

  if (!source) {
    return null
  }
  if (prepared.error || !prepared.value) {
    return (
      <Alert severity="error" data-testid="rna-structure-error">
        Cannot draw the structure{attribute ? ` in the ${attribute} attribute` : ''}: {prepared.error}
      </Alert>
    )
  }
  const value = prepared.value
  const sequence = value.sequence
  const openView = () => {
    session?.addView('RnaStructureView', {
      displayName: source.name ? `Structure of ${source.name}` : 'RNA structure',
      name: source.name ?? '',
      structure: value.structure.dotBracket,
      sequence: sequence ?? '',
      probabilities: value.probabilities,
      urs: source.urs ?? '',
      location: source.location,
    })
  }
  const download = () => {
    const svg = diagramRef.current?.querySelector('svg')
    if (svg) {
      downloadText(fileName(source.name, 'svg'), svgFile(svg))
    }
  }
  const copy = () => {
    copyText(value.structure.dotBracket).then(
      () => setMessage('Dot-bracket copied'),
      (e: unknown) => setMessage(`Could not copy: ${e instanceof Error ? e.message : String(e)}`),
    )
  }

  return (
    <div ref={ref} data-testid="rna-structure-panel">
      <StructureSummary structure={value.structure} attribute={attribute} />
      {genome.state === 'loading' ? <Typography variant="body2">Fetching the sequence from the genome…</Typography> : null}
      {genome.state === 'error' ? <Alert severity="warning">Could not get the sequence: {genome.error}</Alert> : null}
      {!sequence && !source.sequence && !source.location ? (
        <Alert severity="info">The feature has no sequence attribute and no location, so bases are not labelled.</Alert>
      ) : null}
      {value.warnings.map((w) => (
        <Alert key={w} severity="warning" data-testid="rna-structure-warning">
          {w}
        </Alert>
      ))}
      <div ref={diagramRef} style={{ overflow: 'auto', maxHeight: 600 }}>
        <BuiltinDiagram prepared={value} width={Math.max(200, width - 8)} maxScale={16} title={source.name} />
      </div>
      {value.probabilities ? <ProbabilityLegend /> : null}
      <div style={{ display: 'flex', gap: 8, flexWrap: 'wrap', alignItems: 'center', marginTop: 4 }}>
        <Button size="small" variant="contained" onClick={openView}>
          Open in RNA structure view
        </Button>
        <Button size="small" variant="outlined" onClick={download}>
          Download SVG
        </Button>
        <Button size="small" variant="outlined" onClick={copy}>
          Copy dot-bracket
        </Button>
        {message ? <Typography variant="caption">{message}</Typography> : null}
      </div>
    </div>
  )
})

export default FeatureStructurePanel
