// The built-in analyses. Each is loaded (with its grammars) only when used.

import type { Analysis } from '../core/analysis'

export interface AnalysisEntry {
  id: string
  name: string
  load: () => Promise<Analysis>
}

export const ANALYSES: AnalysisEntry[] = [
  {
    id: 'conservation',
    name: 'Conserved and accelerated regions',
    load: () => import('./conservation').then((m) => m.default),
  },
  {
    id: 'lineage',
    name: 'Lineage-specific acceleration',
    load: () => import('./lineage').then((m) => m.default),
  },
  {
    id: 'dnds',
    name: 'dN/dS (selection on a coding sequence)',
    load: () => import('./dnds').then((m) => m.default),
  },
  {
    id: 'rna-structure',
    name: 'RNA secondary structure (Pfold)',
    load: () => import('./rnaStructure').then((m) => m.default),
  },
  {
    id: 'xdecoder',
    name: 'RNA structure in coding regions (XDecoder)',
    load: () => import('./xdecoder').then((m) => m.default),
  },
  {
    id: 'training',
    name: 'Train a grammar',
    load: () => import('./training').then((m) => m.default),
  },
]

export function findAnalysis(id: string) {
  const entry = ANALYSES.find((a) => a.id === id)
  if (!entry) throw new Error(`No analysis called "${id}" (there are ${ANALYSES.map((a) => a.id).join(', ')})`)
  return entry
}
