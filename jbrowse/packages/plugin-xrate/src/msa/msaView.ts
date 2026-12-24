// Interoperation with react-msaview, in both directions: an analysis's
// results onto an open or new MSA view, and an MSA view's alignment and tree
// into an analysis.
//
// Nothing here imports the msaview plugin. The members used are the ones its
// model documents for other plugins to read, and they are read structurally,
// so this file compiles and the buttons stay hidden in a JBrowse that does
// not have it installed.

import { columns } from '../core/alignment'
import { parseRowName } from '../core/annotations'
import { withoutQueryRow } from './columnTracks'

import type { Alignment, Reference } from '../core/alignment'
import type { MsaColumnTrack } from './columnTracks'

export const MSA_VIEW = 'MsaView'
export const LAUNCH_MSA_VIEW = 'LaunchView-MsaView'

/** The parts of react-msaview's model this reads. */
export interface MsaViewModel {
  id: string
  type: string
  displayName?: string
  // each displayed row with an alignment row, as [name, sequence]
  rowSequences: [string, string][]
  // the tree as Newick in the order and with the root it is drawn
  treeNewick: string
  setColumnTracks: (tracks: MsaColumnTrack[]) => void
}

interface SessionLike {
  views?: unknown[]
}

interface PluginManagerLike {
  extensionPointCallbackCount: (name: string) => number
  evaluateAsyncExtensionPoint: (name: string, args: unknown) => Promise<unknown>
}

function isMsaView(view: unknown): view is MsaViewModel {
  if (!view || typeof view !== 'object') return false
  const model = view as Partial<MsaViewModel>
  return model.type === MSA_VIEW && typeof model.setColumnTracks === 'function'
}

/** The session's open MSA views, newest last, as the session holds them. */
export function msaViews(session: SessionLike): MsaViewModel[] {
  return (session.views ?? []).filter(isMsaView)
}

/** Whether a plugin is listening for a view to launch, i.e. msaview is installed. */
export function canLaunchMsaView(pluginManager: PluginManagerLike) {
  return pluginManager.extensionPointCallbackCount(LAUNCH_MSA_VIEW) > 0
}

export function viewLabel(view: MsaViewModel, index: number) {
  return view.displayName?.trim() || `MSA view ${index + 1}`
}

/**
 * Why the results cannot go on this view, if they cannot. The tracks are in
 * alignment columns, so they mean nothing on a view of another alignment,
 * and nothing about a column track says which alignment it is for.
 */
export function alignmentMismatch(view: MsaViewModel, alignment: Alignment): string | undefined {
  const width = view.rowSequences[0]?.[1].length ?? 0
  if (!width) return 'The MSA view has no alignment loaded yet'
  const mine = columns(alignment)
  if (width !== mine) {
    return `The MSA view shows ${width} columns and the analysis ran on ${mine}, so the results would not line up`
  }
  const names = new Set(view.rowSequences.map(([name]) => name))
  if (!alignment.names.some((name) => names.has(name))) {
    // the same width by coincidence; a view that renames rows still shares
    // some of them, so sharing none means another alignment
    return 'The MSA view shows none of the rows the analysis ran on, so it is showing a different alignment'
  }
  return undefined
}

/**
 * Put the tracks on a view that is already open, replacing what it has.
 * Refuses a view of a different alignment.
 */
export function sendColumnTracks(view: MsaViewModel, tracks: MsaColumnTrack[], alignment?: Alignment) {
  const problem = alignment && alignmentMismatch(view, alignment)
  if (problem) throw new Error(problem)
  view.setColumnTracks(tracks)
}

export interface LaunchOptions {
  /** the alignment as Stockholm or FASTA text, which the view reads inline */
  msa: string
  /** a Newick tree, which the view reads inline when it starts with "(" */
  tree?: string
  /** the row the results are about: the view's ruler and tooltips read it */
  query?: string
  tracks: MsaColumnTrack[]
  /** the view's title */
  name?: string
}

/**
 * Open a new MSA view on the alignment, with the results as column tracks.
 * Throws when no plugin is listening, so the caller can say what to install.
 */
export async function launchMsaView(pluginManager: PluginManagerLike, session: unknown, options: LaunchOptions) {
  if (!canLaunchMsaView(pluginManager)) {
    throw new Error('No plugin provides an MSA view. Install jbrowse-plugin-msaview to show results on the alignment itself.')
  }
  const { msa, tree, query, tracks, name } = options
  await pluginManager.evaluateAsyncExtensionPoint(LAUNCH_MSA_VIEW, {
    session,
    msa,
    ...(tree ? { tree } : {}),
    // a query row makes the view's ruler and tooltips read that row's
    // numbering, and retargets any column track that names no row, so the
    // tracks say they are about columns
    ...(query ? { query } : {}),
    columnTracks: query ? withoutQueryRow(tracks) : tracks,
    ...(name ? { displayName: name } : {}),
  })
}

/**
 * An MSA view's alignment as an analysis input: the rows it displays, and
 * the tree it draws, which is the one it built by neighbor-joining when no
 * tree file was given.
 */
export function msaViewAlignment(view: MsaViewModel): Alignment {
  const rows = view.rowSequences
  if (!rows.length) throw new Error('The MSA view has no alignment loaded yet')
  const width = rows[0]![1].length
  const ragged = rows.find(([, sequence]) => sequence.length !== width)
  if (ragged) {
    throw new Error(`The MSA view's rows are not all the same length: ${rows[0]![0]} has ${width} columns and ${ragged[0]} has ${ragged[1].length}`)
  }
  const tree = view.treeNewick.trim()
  return {
    names: rows.map(([name]) => name),
    rows: rows.map(([, sequence]) => sequence.toUpperCase()),
    // a view with no tree of its own still draws one, so this is the
    // neighbor-joining tree over the same rows
    ...(tree.startsWith('(') ? { tree } : {}),
  }
}

/**
 * Which row of an MSA view's alignment to measure the results against: the
 * first whose name carries NAME/START-END coordinates, as a row cut from a
 * genome does. Without one the results have no genome position, and the
 * caller asks for the reference instead.
 */
export function msaViewReference(alignment: Alignment): Reference | undefined {
  for (const name of alignment.names) {
    const mapping = parseRowName(name)
    if (mapping) return { row: name, ...mapping }
  }
  return undefined
}
