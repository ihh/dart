// FastTree as a source of tree topologies.
//
// FastTree 2.2.1 as WebAssembly (third_party/fasttree/, built by
// `make fasttree-wasm`). It is approximately-maximum-likelihood, and is what
// to use when there are more sequences than xrate's neighbor-joining can
// place well.
//
// The artefact is not part of the default build, because FastTree is
// GPL-2.0-or-later and xrate is dual-licensed; see
// third_party/fasttree/README.md. So this source reports itself unavailable
// rather than failing when the artefact is not there, and the analyses fall
// back to xrate's own tree.

import { fastTreeBaseUrl } from '../fastTreeBase'

import type { Alignment } from '../core/alignment'
import type { TreeRequest, TreeSource } from '../core/treeSource'

export const FASTTREE_SOURCE_ID = 'fasttree'

// With three sequences there is one unrooted topology and with two there is
// none, so there is nothing for FastTree to find below four.
export const FEWEST_SEQUENCES = 4

interface FastTreeModule {
  callMain: (args: string[]) => number
  FS: { writeFile: (path: string, data: string) => void }
}

type Factory = (options: {
  print?: (line: string) => void
  printErr?: (line: string) => void
  noInitialRun?: boolean
}) => Promise<FastTreeModule>

let loading: Promise<Factory | undefined> | undefined

// Loaded once, and the failure is remembered: a build without the artefact
// would otherwise try to fetch it for every run.
function factory(): Promise<Factory | undefined> {
  loading ??= import(/* @vite-ignore */ `${fastTreeBaseUrl()}fasttree-web.mjs`)
    .then((module: { default: Factory }) => module.default)
    .catch(() => undefined)
  return loading
}

/** Only for tests: forget the loaded module. */
export function resetFastTree() {
  loading = undefined
}

// FastTree reads FASTA, and cuts a name at the first space. Rather than
// depend on what a row is called, the rows go in as s0, s1, ... and the real
// names go back into the tree afterwards: a name out of a Stockholm file may
// hold characters Newick gives a meaning to, and a tree xrate cannot read is
// worse than no tree at all.
export function fasta(alignment: Alignment) {
  return alignment.rows.map((row, index) => `>s${index}\n${row.replace(/[._]/g, '-')}\n`).join('')
}

// A label appears after '(' or ',' and before its branch length, so only the
// placeholders are replaced, whatever the row names are.
export function withNames(tree: string, names: string[]) {
  return tree.replace(/([(,])s(\d+)(?=:)/g, (whole, before: string, index: string) => {
    const name = names[Number(index)]
    return name === undefined ? whole : `${before}${name}`
  })
}

/** Whether a nucleotide alphabet is the right one for these rows. */
export function isNucleotide(alignment: Alignment) {
  let residues = 0
  let nucleotides = 0
  for (const row of alignment.rows) {
    for (const character of row.toUpperCase()) {
      if (!/[A-Z]/.test(character)) continue
      residues++
      if ('ACGTUN'.includes(character)) nucleotides++
    }
  }
  return residues === 0 || nucleotides / residues >= 0.9
}

export const fastTreeSource: TreeSource = {
  id: FASTTREE_SOURCE_ID,
  name: 'FastTree 2.2.1',

  async accepts(request: TreeRequest) {
    if (request.alignment.rows.length < FEWEST_SEQUENCES) return false
    return (await factory()) !== undefined
  },

  async tree(request: TreeRequest) {
    const create = await factory()
    if (!create) throw new Error('FastTree is not part of this build (make fasttree-wasm)')
    let out = ''
    let err = ''
    const module = await create({
      print: (line) => {
        out += line + '\n'
      },
      printErr: (line) => {
        err += line + '\n'
      },
      noInitialRun: true,
    })
    request.signal?.throwIfAborted()
    module.FS.writeFile('/alignment.fa', fasta(request.alignment))
    // -nosupport: support values are node labels, which xrate's Newick reader
    // has no use for. -quiet and -nopr keep the progress off the output.
    const args = ['-quiet', '-nopr', '-nosupport', ...(isNucleotide(request.alignment) ? ['-nt'] : []), '/alignment.fa']
    const code = module.callMain(args)
    const tree = out.trim()
    if (code !== 0 || !tree.endsWith(';')) {
      throw new Error(`FastTree could not build a tree (exit ${code})${err.trim() ? `: ${err.trim().split('\n').slice(-2).join(' ')}` : ''}`)
    }
    return withNames(tree, request.alignment.names)
  },
}
