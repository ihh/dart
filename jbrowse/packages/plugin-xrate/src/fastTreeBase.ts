// Where the plugin's copy of FastTree (dist/fasttree/) is served from: next to
// the plugin, as dist/xrate/ and dist/aligner/ are. This module is imported by
// the plugin's entry point, so it is bundled into jbrowse-plugin-xrate.js
// itself and import.meta.url is that file's URL, on the main thread and in
// JBrowse's RPC workers alike.
//
// The files are there only if the build included them: FastTree is
// GPL-2.0-or-later and xrate is dual-licensed, so `make fasttree-wasm` is an
// explicit step (third_party/fasttree/README.md).
const base = new URL('./fasttree/', import.meta.url).href

export function fastTreeBaseUrl() {
  return base
}
