import commonjs from '@rollup/plugin-commonjs'
import nodeResolve from '@rollup/plugin-node-resolve'
import replace from '@rollup/plugin-replace'
import terser from '@rollup/plugin-terser'
import typescript from '@rollup/plugin-typescript'
import JBrowseReExports from '@jbrowse/core/ReExports/list'
import externalGlobals from 'rollup-plugin-external-globals'
import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'

const isProd = process.env.NODE_ENV === 'production'
const grammarsDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../../../grammars')

// "import text from '@grammars/NAME.eg?raw'" imports a grammar from the
// repository's grammars/ directory as a string (as Vite, and so vitest,
// does for '?raw' imports), into the chunk of the analysis that uses it.
function grammarText() {
  return {
    name: 'grammar-text',
    resolveId(id) {
      const match = /^@grammars\/(.+)\?raw$/.exec(id)
      return match ? `\0grammar:${path.join(grammarsDir, match[1])}` : null
    },
    load(id) {
      if (!id.startsWith('\0grammar:')) return null
      const file = id.slice('\0grammar:'.length)
      this.addWatchFile(file)
      return `export default ${JSON.stringify(fs.readFileSync(file, 'utf8'))}`
    },
  }
}

// Plugins must use the React, MUI, mobx and JBrowse instances that JBrowse
// already loaded (window.JBrowseExports), never bundle their own copies.
const globals = {}
for (const name of JBrowseReExports) {
  globals[name] = `JBrowseExports["${name}"]`
}
globals['@jbrowse/mobx-state-tree'] = 'JBrowseExports["mobx-state-tree"]'

// An ES module plugin (loaded by JBrowse with "esmUrl"), split into chunks so
// that the view's user interface and the adapter load only when used. xrate
// itself (dist/xrate/) is loaded at run time, relative to the plugin's URL.
export default {
  input: 'src/index.ts',
  // keep the plugin's own code in the entry file (rather than a facade that
  // re-exports a chunk): src/xrateBase.ts relies on the entry file's URL
  preserveEntrySignatures: 'allow-extension',
  output: {
    dir: 'dist',
    format: 'es',
    entryFileNames: 'jbrowse-plugin-xrate.js',
    chunkFileNames: 'chunks/[name]-[hash].js',
    sourcemap: true,
  },
  plugins: [
    grammarText(),
    externalGlobals(globals),
    nodeResolve({ extensions: ['.js', '.jsx', '.ts', '.tsx'] }),
    commonjs(),
    typescript({ noEmitOnError: true }),
    replace({
      'process.env.NODE_ENV': JSON.stringify(process.env.NODE_ENV || 'development'),
      preventAssignment: true,
    }),
    ...(isProd ? [terser()] : []),
  ],
}
