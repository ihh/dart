// The suite runs xrate's real WebAssembly build rather than a stub, so it
// needs two build products that are not in the repository: the wasm itself,
// and the runner and client copied in beside it. Without them the test files
// that import the runner fail with 'Cannot find module', while the rest pass,
// which reads as a broken checkout rather than a missing build step. Check
// here instead, once, before any test file is loaded.
import fs from 'node:fs'
import path from 'node:path'

const plugin = path.resolve(__dirname, '..')
const repo = path.resolve(plugin, '../../..')

// Each product, with the command that makes it, in the order they have to run:
// copy-xrate reads the wasm out of bin/, so building it comes first.
const needed: { file: string; from: string; how: string }[] = [
  { file: 'bin/xrate-web.mjs', from: repo, how: 'make wasm' },
  { file: 'bin/xrate-web.wasm', from: repo, how: 'make wasm' },
  { file: 'src/xrate/xrate-runner.js', from: plugin, how: 'pnpm copy-xrate' },
  { file: 'src/xrate/xrate-client.js', from: plugin, how: 'pnpm copy-xrate' },
]

export function setup() {
  const missing = needed.filter(n => !fs.existsSync(path.join(n.from, n.file)))
  if (missing.length === 0) return

  // One line per missing file, then each command once, in order.
  const lines = missing.map(n => `  ${n.file} (${n.how})`)
  const commands: string[] = []
  for (const n of needed)
    if (missing.includes(n) && !commands.includes(n.how)) commands.push(n.how)

  throw new Error(
    `The xrate plugin's tests need build products that are not in the repository:\n` +
      `${lines.join('\n')}\n` +
      `Run, from ${repo}:\n` +
      `${commands.map(c => `  ${c === 'make wasm' ? c : `(cd jbrowse/packages/plugin-xrate && ${c})`}`).join('\n')}` +
      (commands.includes('make wasm')
        ? `\n'make wasm' needs the Emscripten toolchain on PATH; see web/README.md.`
        : ''),
  )
}
