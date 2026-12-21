import commonjs from '@rollup/plugin-commonjs'
import nodeResolve from '@rollup/plugin-node-resolve'
import replace from '@rollup/plugin-replace'
import terser from '@rollup/plugin-terser'
import typescript from '@rollup/plugin-typescript'
import JBrowseReExports from '@jbrowse/core/ReExports/list'
import externalGlobals from 'rollup-plugin-external-globals'

const isProd = process.env.NODE_ENV === 'production'

// Plugins must use the React, MUI, mobx and JBrowse instances that JBrowse
// already loaded (window.JBrowseExports), never bundle their own copies.
const globals = {}
for (const name of JBrowseReExports) {
  globals[name] = `JBrowseExports["${name}"]`
}
globals['@jbrowse/mobx-state-tree'] = 'JBrowseExports["mobx-state-tree"]'

// An ES module plugin (loaded by JBrowse with "esmUrl"), with the adapter in
// its own chunk, loaded only when a track uses it.
export default {
  input: 'src/index.ts',
  output: {
    dir: 'dist',
    format: 'es',
    entryFileNames: 'jbrowse-plugin-rna-dotplot.js',
    chunkFileNames: 'chunks/[name]-[hash].js',
    sourcemap: true,
  },
  plugins: [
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
