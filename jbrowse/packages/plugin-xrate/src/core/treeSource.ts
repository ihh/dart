// Where a tree comes from.
//
// Every analysis needs a tree. Without one, core/run.ts estimates it with
// xrate's own neighbor-joining, which is quick and adequate for a handful of
// sequences. A TreeSource offers a better topology for an alignment with more
// of them, and declines the ones it cannot improve on.
//
// A source gives a topology, not a tree to use as it stands: its branch
// lengths come from its own model rather than from the grammar the analysis is
// about to run, and xrate refits them (`-obl`). On the 37-sequence purine
// alignment, scored with grammars/rev.eg, FastTree's topology with refitted
// branch lengths is 376.6 bits better than xrate's own tree, while FastTree's
// own branch lengths are 2478.6 bits worse than it: the refit is what collects
// the improvement, not a tidying step.

import type { Alignment } from './alignment'

export interface TreeRequest {
  alignment: Alignment
  signal?: AbortSignal
}

export interface TreeSource {
  id: string
  // for the run summary, as the provenance of the tree
  name: string
  // Whether this source is worth asking for this alignment. A source that
  // needs an artefact the build may not have says so here.
  accepts(request: TreeRequest): Promise<boolean>
  // A Newick topology over the alignment's row names. Branch lengths are
  // refitted by the caller, so a source need not be careful with them.
  tree(request: TreeRequest): Promise<string>
}

const sources = new Map<string, TreeSource>()

// Registered at plugin install; a later registration of the same id replaces
// the earlier one, so a plugin can substitute a source.
export function registerTreeSource(source: TreeSource) {
  sources.set(source.id, source)
}

export function treeSources() {
  return [...sources.values()]
}

/** The first registered source that will take this alignment. */
export async function treeSourceFor(request: TreeRequest): Promise<TreeSource | undefined> {
  for (const source of sources.values()) {
    try {
      if (await source.accepts(request)) return source
    } catch {
      // a source that cannot say whether it is there is not used, and the
      // analysis falls back to xrate's own tree
    }
  }
  return undefined
}
