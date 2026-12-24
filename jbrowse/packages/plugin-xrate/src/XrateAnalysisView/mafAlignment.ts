// Alignments taken from a whole-genome alignment track, as
// jbrowse-plugin-mafviewer serves them: BigMaf, MAF with tabix, or bgzipped
// TAF. Nothing is aligned here. The track already holds an alignment in the
// reference's coordinates, which is what the analyses want, so a region of it
// becomes a Stockholm alignment and the run proceeds as it would on a file.
//
// mafviewer need not be installed: the adapter types and the RPC methods are
// named as strings and looked for in the session, and mafTracks answers with
// nothing when they are absent.

import { getSnapshot, isStateTreeNode } from '@jbrowse/mobx-state-tree'

import { treeLabels } from '../core/alignment'

import type { Alignment } from '../core/alignment'
import type { GenomeRegion } from '../core/run'

// mafviewer's adapters, which all answer MafGetSequences
const MAF_ADAPTERS = new Set(['BigMafAdapter', 'MafTabixAdapter', 'BgzipTaffyAdapter'])

// How many columns to take in one go. The alignment is held as text in the
// view, which is saved with the session, so this bounds what a session carries
// rather than what the track can answer; the analyses window anything longer
// than they can run on at once.
export const MAF_COLUMN_LIMIT = 20000

// A configuration as data. Configurations are nodes of the session's tree,
// which cannot be sent over RPC, so what goes to a worker is a snapshot.
function plain(value: unknown): Record<string, unknown> | undefined {
  if (!value || typeof value !== 'object') return undefined
  return isStateTreeNode(value) ? (getSnapshot(value) as Record<string, unknown>) : (value as Record<string, unknown>)
}

interface TrackConf {
  trackId?: string
  type?: string
  name?: string
  adapter?: { type?: string; samples?: unknown; nhLocation?: unknown }
}

interface SessionLike {
  tracks?: unknown[]
  sessionTracks?: unknown[]
  rpcManager?: { call: (sessionId: string, method: string, args: Record<string, unknown>) => Promise<unknown> }
  assemblyManager?: { get: (name: string) => unknown }
}

function confs(session: SessionLike): TrackConf[] {
  return [...(session.tracks ?? []), ...(session.sessionTracks ?? [])] as unknown as TrackConf[]
}

export interface MafTrackChoice {
  trackId: string
  name: string
}

/** The whole-genome alignment tracks of the session. */
export function mafTracks(session: SessionLike): MafTrackChoice[] {
  return confs(session)
    .filter((conf) => conf.trackId && MAF_ADAPTERS.has(String(conf.adapter?.type ?? '')))
    .map((conf) => ({ trackId: conf.trackId!, name: conf.name || conf.trackId! }))
}

// The samples as mafviewer names them: the adapter's list, which is either
// names or {id, label} objects.
function sampleList(samples: unknown): { id: string; label?: string }[] {
  if (!Array.isArray(samples)) return []
  return samples.map((s) => (typeof s === 'string' ? { id: s } : (s as { id: string; label?: string })))
}

// A name Stockholm can carry: no whitespace, and distinct from the names
// already taken.
function stockholmName(name: string, taken: Set<string>, coordinates = false) {
  let clean = name.trim().replace(/\s+/g, '_') || 'unnamed'
  // a species name of this shape would be read as a reference position, which
  // is what the reference row's own name is for
  if (!coordinates && /\/\d+-\d+$/.test(clean)) clean += '_'
  let unique = clean
  for (let n = 2; taken.has(unique); n++) unique = `${clean}_${n}`
  taken.add(unique)
  return unique
}

/**
 * A region of a whole-genome alignment track, as an alignment anchored on the
 * reference. The reference's own sequence is the first row: mafviewer returns
 * one row per other species and leaves the reference to the assembly.
 *
 * Insertions relative to the reference are left out, so every column is a
 * reference base and the analyses' coordinates are the genome's.
 */
export async function mafAlignment(
  session: SessionLike,
  trackId: string,
  region: GenomeRegion,
  assemblyName: string,
): Promise<{ alignment: Alignment; referenceRow: string; note: string }> {
  const conf = confs(session).find((c) => c.trackId === trackId)
  if (!conf) throw new Error(`the session has no track "${trackId}"`)
  const adapterConfig = plain(conf.adapter)
  if (!MAF_ADAPTERS.has(String(conf.adapter?.type ?? ''))) {
    throw new Error(`"${conf.name || trackId}" is not a whole-genome alignment track`)
  }
  const rpcManager = session.rpcManager
  if (!rpcManager) throw new Error('this session has no RPC manager, so a track cannot be read')
  const columns = region.end - region.start
  if (columns <= 0) throw new Error('that region has no columns in it')
  if (columns > MAF_COLUMN_LIMIT) {
    throw new Error(`that region is ${columns} columns; take ${MAF_COLUMN_LIMIT} or fewer`)
  }

  const sessionId = `xrate-maf-${trackId}`
  const rpcRegion = { ...region, assemblyName }
  let samples = sampleList(conf.adapter?.samples)
  if (!samples.length) {
    // an adapter that was configured without a list can work them out itself
    const answered = await rpcManager.call(sessionId, 'MafGetSamples', {
      sessionId,
      regions: [rpcRegion],
      adapterConfig,
    })
    samples = sampleList(answered)
  }
  if (!samples.length) throw new Error(`"${conf.name || trackId}" reports no species in that region`)

  const assembly = session.assemblyManager?.get(assemblyName) as { configuration?: { sequence?: { adapter?: unknown } } } | undefined
  const sequenceAdapter = plain(assembly?.configuration?.sequence?.adapter)
  if (!sequenceAdapter) throw new Error(`the assembly "${assemblyName}" has no sequence to anchor the alignment on`)

  // the rows and the reference they are aligned to are two fetches that do not
  // wait on each other
  const [rows, reference] = (await Promise.all([
    rpcManager.call(sessionId, 'MafGetSequences', {
      sessionId,
      regions: [rpcRegion],
      adapterConfig,
      samples,
      // every residue written out, not a dot where it matches the reference
      showAllLetters: true,
      // keep the columns the reference's, so a column is a genome position
      includeInsertions: false,
    }),
    rpcManager.call(sessionId, 'CoreGetSequence', { region: rpcRegion, adapterConfig: sequenceAdapter }),
  ])) as unknown[]

  if (!Array.isArray(rows) || rows.length !== samples.length) {
    throw new Error(`"${conf.name || trackId}" answered ${Array.isArray(rows) ? rows.length : 'nothing'} rows for ${samples.length} species`)
  }
  if (typeof reference !== 'string' || !reference.length) {
    throw new Error(`the assembly "${assemblyName}" returned no sequence for that region`)
  }

  // the rows a species is absent from are all gaps, which tells the analyses
  // nothing and leaves the tree a branch it cannot place
  const absent: string[] = []
  const taken = new Set<string>()
  const names = [stockholmName(`${region.refName}/${region.start + 1}-${region.end}`, taken, true)]
  // one case throughout: the track's rows arrive lowercased, and a reference
  // is often soft-masked, which xrate has no notion of
  const kept = [reference.toUpperCase()]
  for (const [i, sample] of samples.entries()) {
    const row = String(rows[i] ?? '').toUpperCase()
    if (!/[^-.\s]/.test(row)) {
      absent.push(sample.label || sample.id)
      continue
    }
    names.push(stockholmName(sample.label || sample.id, taken))
    kept.push(row)
  }
  if (kept.length < 2) throw new Error(`no species of "${conf.name || trackId}" is aligned in that region`)

  const width = Math.max(...kept.map((row) => row.length))
  const alignment: Alignment = {
    names,
    // the reference may be shorter than the region at the end of a contig
    rows: kept.map((row) => row.padEnd(width, '-')),
  }

  const tree = await newickTree(conf)
  const usable = tree !== undefined && treeFitsRows(tree, names)
  if (usable) alignment.tree = tree

  const notes = [`${names.length} rows, ${width} columns from ${conf.name || trackId}`]
  if (absent.length) notes.push(`not in this region: ${absent.join(', ')}`)
  if (tree && !usable) notes.push('the track\u2019s tree does not name these rows, so one is estimated')
  else if (!tree) notes.push('no tree on the track, so one is estimated')
  return { alignment, referenceRow: names[0]!, note: notes.join('; ') }
}

/**
 * Whether the track's tree can be used as it stands. mafviewer draws the tree
 * of the whole alignment beside its rows; xrate needs one whose leaves are the
 * rows it is given, which a region some species are absent from will not have.
 * The reference is the first name and is the tree's root, not a leaf of it.
 */
export function treeFitsRows(tree: string, names: string[]): boolean {
  const labels = [...treeLabels(tree)]
  const rows = new Set(names.slice(1))
  return labels.length === rows.size && labels.every((label) => rows.has(label))
}

// The track's Newick tree, if it has one that can be fetched.
async function newickTree(conf: TrackConf): Promise<string | undefined> {
  const location = conf.adapter?.nhLocation as { uri?: string } | undefined
  // the adapter's default is a placeholder, not a file
  if (!location?.uri || location.uri.startsWith('/path/to/')) return undefined
  try {
    const { openLocation } = await import('@jbrowse/core/util/io')
    const text = await openLocation(location as never).readFile('utf8')
    return typeof text === 'string' && text.trim() ? text.trim() : undefined
  } catch {
    // a tree that cannot be read is not worth failing the alignment for: one
    // is estimated instead, and the note says so
    return undefined
  }
}
