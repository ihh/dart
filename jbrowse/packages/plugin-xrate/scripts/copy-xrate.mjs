// Copies xrate's WebAssembly build and JavaScript interface into the plugin.
//   src/xrate/   xrate-runner.js and xrate-client.js, bundled into the plugin
//   dist/xrate/  the files loaded at run time: the worker script, the
//                runner it imports, and xrate-web.mjs/.wasm (built by
//                'make wasm' in the repository root), and the licenses
//   dist/aligner/ Nextclade's aligner as WebAssembly and its JavaScript
//                bindings (built by 'make aligner-wasm'), and its license
//   dist/grammars/ the grammars offered for training, fetched one at a time,
//                with the index the plugin reads to list them. Which grammars
//                these are is decided by tests/tools/grammar-library.py and
//                recorded in grammars/library.json.
import crypto from 'node:crypto'
import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'

const plugin = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..')
const repo = path.resolve(plugin, '../../..')
const copies = [
  ['web/xrate-runner.js', 'src/xrate/xrate-runner.js'],
  ['web/xrate-client.js', 'src/xrate/xrate-client.js'],
  ['web/xrate-runner.js', 'dist/xrate/xrate-runner.js'],
  ['web/xrate-worker.js', 'dist/xrate/xrate-worker.js'],
  ['bin/xrate-web.mjs', 'dist/xrate/xrate-web.mjs'],
  ['bin/xrate-web.wasm', 'dist/xrate/xrate-web.wasm'],
  // xrate's licenses, and chibi-scheme's, which is built into the wasm
  ['LICENSE', 'dist/xrate/LICENSE'],
  ['LICENSE-GPL-2.0', 'dist/xrate/LICENSE-GPL-2.0'],
  ['LICENSE-APACHE-2.0', 'dist/xrate/LICENSE-APACHE-2.0'],
  ['third_party/chibi-scheme/COPYING', 'dist/xrate/LICENSE-chibi-scheme'],
  // Nextclade's aligner, built by 'make aligner-wasm' in the repository root
  ['third_party/nextclade-align/pkg/nextclade-align.js', 'dist/aligner/nextclade-align.js'],
  ['third_party/nextclade-align/pkg/nextclade-align_bg.wasm', 'dist/aligner/nextclade-align_bg.wasm'],
  ['third_party/nextclade-align/pkg/nextclade-align.d.ts', 'dist/aligner/nextclade-align.d.ts'],
  ['third_party/nextclade-align/LICENSE', 'dist/aligner/LICENSE-nextclade'],
]
for (const [from, to] of copies) {
  const source = path.join(repo, from)
  if (!fs.existsSync(source)) {
    const how = from.startsWith('third_party/nextclade-align/') ? 'make aligner-wasm' : 'make wasm'
    console.error(`${from} not found: run '${how}' in ${repo} first`)
    process.exit(1)
  }
  fs.mkdirSync(path.dirname(path.join(plugin, to)), { recursive: true })
  fs.copyFileSync(source, path.join(plugin, to))
}
// The grammar library: the index, and each grammar it names. The plugin
// fetches these at run time, so they are copied rather than bundled.
const libraryFile = path.join(repo, 'grammars/library.json')
if (!fs.existsSync(libraryFile)) {
  console.error(`grammars/library.json not found: run 'python3 tests/tools/grammar-library.py' in ${repo} first`)
  process.exit(1)
}
const library = JSON.parse(fs.readFileSync(libraryFile, 'utf8'))
let libraryBytes = 0
for (const grammar of library.grammars) {
  const source = path.join(repo, 'grammars', grammar.path)
  if (!fs.existsSync(source)) {
    console.error(`grammars/${grammar.path} is in library.json but not in the repository`)
    process.exit(1)
  }
  const target = path.join(plugin, 'dist/grammars', grammar.path)
  fs.mkdirSync(path.dirname(target), { recursive: true })
  fs.copyFileSync(source, target)
  libraryBytes += grammar.bytes
}
// the index the plugin fetches: what it needs to list them, and no more
fs.writeFileSync(
  path.join(plugin, 'dist/grammars/index.json'),
  `${JSON.stringify(
    {
      comment: library.comment,
      grammars: library.grammars.map(({ path: file, bytes, grammars, alphabets }) => ({ path: file, bytes, grammars, alphabets })),
    },
    undefined,
    1,
  )}\n`,
)

// A hash of the build, part of the key of every saved result (see
// src/core/cache.ts), so that a new build of xrate reruns everything.
const hash = crypto.createHash('sha256')
for (const file of ['bin/xrate-web.wasm', 'bin/xrate-web.mjs', 'web/xrate-runner.js']) hash.update(fs.readFileSync(path.join(repo, file)))
fs.writeFileSync(
  path.join(plugin, 'src/xrate/build.js'),
  `// Written by scripts/copy-xrate.mjs: a hash of xrate's WebAssembly build\nexport const xrateBuild = '${hash.digest('hex').slice(0, 16)}'\n`,
)
console.log(
  `Copied xrate into src/xrate and dist/xrate, the aligner into dist/aligner, ` +
    `and ${library.grammars.length} grammars (${Math.round(libraryBytes / 1024)} kB) into dist/grammars`,
)
