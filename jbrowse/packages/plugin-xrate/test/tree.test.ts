// The tree-source extension point, the pure parts of the FastTree source
// (what it writes for FastTree and how it reads the tree back), and the real
// WebAssembly where the build has it.
import { existsSync } from 'node:fs'
import { readFile } from 'node:fs/promises'
import { fileURLToPath } from 'node:url'

import { beforeEach, describe, expect, it } from 'vitest'

import { FASTTREE_SOURCE_ID, FEWEST_SEQUENCES, fasta, fastTreeSource, isNucleotide, withNames } from '../src/tree/fastTreeSource'
import { registerTreeSource, treeSourceFor, treeSources } from '../src/core/treeSource'
import { treeLabels } from '../src/core/alignment'

import type { Alignment } from '../src/core/alignment'
import type { TreeSource } from '../src/core/treeSource'

const alignment = (rows: string[]): Alignment => ({
  names: rows.map((_, index) => `seq${index + 1}`),
  rows,
})

const four = alignment(['ACGTACGTAC', 'ACGTACGTAT', 'ACGTACCTAC', 'ACGAACGTAC'])

describe('the tree-source extension point', () => {
  beforeEach(() => {
    for (const source of treeSources()) {
      // the registry is a module-level map; replacing by id is how a plugin
      // substitutes a source, so that is how the tests clear up after
      void source
    }
  })

  it('offers the first source that will take the alignment', async () => {
    const asked: string[] = []
    const source = (id: string, takes: boolean): TreeSource => ({
      id,
      name: id,
      accepts: async () => {
        asked.push(id)
        return takes
      },
      tree: async () => '(a:1,b:1);',
    })
    registerTreeSource(source('declines', false))
    registerTreeSource(source('takes', true))
    expect((await treeSourceFor({ alignment: four }))?.id).toBe('takes')
    expect(asked).toContain('declines')
  })

  it('passes over a source that cannot say whether it is there', async () => {
    registerTreeSource({
      id: 'declines',
      name: 'declines',
      accepts: () => Promise.reject(new Error('no artefact')),
      tree: () => Promise.reject(new Error('no artefact')),
    })
    registerTreeSource({ id: 'takes', name: 'takes', accepts: async () => true, tree: async () => '(a:1,b:1);' })
    // a source that throws is left out of it rather than failing the analysis
    expect((await treeSourceFor({ alignment: four }))?.id).toBe('takes')
  })
})

describe('what the FastTree source writes and reads', () => {
  it('writes the rows under placeholder names', () => {
    // FastTree cuts a name at the first space, and a name out of a Stockholm
    // file may hold characters Newick gives a meaning to
    expect(fasta(alignment(['ACGT', 'ACGA']))).toBe('>s0\nACGT\n>s1\nACGA\n')
  })

  it('writes every gap the way FastTree reads one', () => {
    expect(fasta(alignment(['AC.T', 'AC_T', 'AC-T']))).toBe('>s0\nAC-T\n>s1\nAC-T\n>s2\nAC-T\n')
  })

  it('puts the real names back into the tree', () => {
    const tree = '((s0:0.1,s1:0.2):0.3,(s2:0.4,s3:0.5):0.6);'
    expect(withNames(tree, ['a', 'b', 'c', 'd'])).toBe('((a:0.1,b:0.2):0.3,(c:0.4,d:0.5):0.6);')
    // names Newick would otherwise be read as structure come through whole
    expect(withNames('(s0:0.1,s1:0.2);', ['X83878.1/168-267', 'AP003130.2/132799-132898'])).toBe(
      '(X83878.1/168-267:0.1,AP003130.2/132799-132898:0.2);',
    )
  })

  it('leaves alone anything that is not a placeholder it has a name for', () => {
    // a label the source did not write is not something to rename
    expect(withNames('(s0:0.1,s9:0.2);', ['a', 'b'])).toBe('(a:0.1,s9:0.2);')
  })

  it('tells nucleotides from protein', () => {
    expect(isNucleotide(alignment(['ACGTACGT', 'ACGTACGA'])).valueOf()).toBe(true)
    expect(isNucleotide(alignment(['MKWVTFISLL', 'MKWVTFISLL']))).toBe(false)
    // gaps and ambiguity are not evidence either way
    expect(isNucleotide(alignment(['--NN--', '--NN--']))).toBe(true)
  })

  it('declines an alignment with no topology to find', async () => {
    expect(FEWEST_SEQUENCES).toBe(4)
    // two sequences have no topology and three have only one, so there is
    // nothing FastTree can say that neighbor-joining cannot
    expect(await fastTreeSource.accepts({ alignment: alignment(['ACGT', 'ACGA', 'ACGC']) })).toBe(false)
    expect(fastTreeSource.id).toBe(FASTTREE_SOURCE_ID)
  })
})

// The artefact is not part of the default build: FastTree is
// GPL-2.0-or-later and xrate is dual-licensed, so 'make fasttree-wasm' is a
// deliberate step. Where it has not been taken, there is nothing to test.
const wasm = fileURLToPath(new URL('../dist/fasttree/fasttree-web.mjs', import.meta.url))
const built = existsSync(wasm)

describe.skipIf(!built)('FastTree itself', () => {
  it('builds a tree over the alignment\u2019s own row names', async () => {
    const stockholm = await readFile(fileURLToPath(new URL('../../../../data/xrate/Purine.stock', import.meta.url)), 'utf8')
    const rows = new Map<string, string>()
    for (const line of stockholm.split('\n')) {
      if (!line || line.startsWith('#') || line.startsWith('//')) continue
      const [name, residues] = line.split(/\s+/)
      if (!name || !residues) continue
      rows.set(name, (rows.get(name) ?? '') + residues)
    }
    const purine: Alignment = { names: [...rows.keys()], rows: [...rows.values()] }
    expect(purine.names.length).toBe(37)

    const create = (await import(/* @vite-ignore */ wasm)).default as (options: Record<string, unknown>) => Promise<{
      callMain: (args: string[]) => number
      FS: { writeFile: (path: string, data: string) => void }
    }>
    let out = ''
    const module = await create({ print: (line: string) => { out += line + '\n' }, printErr: () => {}, noInitialRun: true })
    module.FS.writeFile('/alignment.fa', fasta(purine))
    expect(module.callMain(['-quiet', '-nopr', '-nosupport', '-nt', '/alignment.fa'])).toBe(0)

    const tree = withNames(out.trim(), purine.names)
    // every row is a leaf, and nothing else is
    expect([...treeLabels(tree)].sort()).toEqual([...purine.names].sort())
    // -nosupport, so the only labels are the leaves: a support value would be
    // a node label that xrate's Newick reader has no use for
    expect(tree).not.toMatch(/\)[0-9]/)
    expect(tree.endsWith(';')).toBe(true)
  })
})
