// Copies xrate's WebAssembly build and JavaScript interface into the plugin.
//   src/xrate/   xrate-runner.js and xrate-client.js, bundled into the plugin
//   dist/xrate/  the files loaded at run time: the worker script, the
//                runner it imports, and xrate-web.mjs/.wasm (built by
//                'make wasm' in the repository root), and the licenses
//   dist/aligner/ Nextclade's aligner as WebAssembly and its JavaScript
//                bindings (built by 'make aligner-wasm'), and its license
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
  ['nextclade-align/pkg/nextclade-align.js', 'dist/aligner/nextclade-align.js'],
  ['nextclade-align/pkg/nextclade-align_bg.wasm', 'dist/aligner/nextclade-align_bg.wasm'],
  ['nextclade-align/pkg/nextclade-align.d.ts', 'dist/aligner/nextclade-align.d.ts'],
  ['nextclade-align/LICENSE', 'dist/aligner/LICENSE-nextclade'],
]
for (const [from, to] of copies) {
  const source = path.join(repo, from)
  if (!fs.existsSync(source)) {
    const how = from.startsWith('nextclade-align/') ? 'make aligner-wasm' : 'make wasm'
    console.error(`${from} not found: run '${how}' in ${repo} first`)
    process.exit(1)
  }
  fs.mkdirSync(path.dirname(path.join(plugin, to)), { recursive: true })
  fs.copyFileSync(source, path.join(plugin, to))
}
// A hash of the build, part of the key of every saved result (see
// src/core/cache.ts), so that a new build of xrate reruns everything.
const hash = crypto.createHash('sha256')
for (const file of ['bin/xrate-web.wasm', 'bin/xrate-web.mjs', 'web/xrate-runner.js']) hash.update(fs.readFileSync(path.join(repo, file)))
fs.writeFileSync(
  path.join(plugin, 'src/xrate/build.js'),
  `// Written by scripts/copy-xrate.mjs: a hash of xrate's WebAssembly build\nexport const xrateBuild = '${hash.digest('hex').slice(0, 16)}'\n`,
)
console.log('Copied xrate into src/xrate and dist/xrate, and the aligner into dist/aligner')
