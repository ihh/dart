// Copies xrate's WebAssembly build and JavaScript interface into the plugin.
//   src/xrate/   xrate-runner.js and xrate-client.js, bundled into the plugin
//   dist/xrate/  the files loaded at run time: the worker script, the
//                runner it imports, and xrate-web.mjs/.wasm (built by
//                'make wasm' in the repository root)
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
]
for (const [from, to] of copies) {
  const source = path.join(repo, from)
  if (!fs.existsSync(source)) {
    console.error(`${from} not found: run 'make wasm' in ${repo} first`)
    process.exit(1)
  }
  fs.mkdirSync(path.dirname(path.join(plugin, to)), { recursive: true })
  fs.copyFileSync(source, path.join(plugin, to))
}
console.log('Copied xrate into src/xrate and dist/xrate')
