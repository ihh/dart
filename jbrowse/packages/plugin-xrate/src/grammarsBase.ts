// Where the plugin's copy of the grammar library (dist/grammars/) is served
// from: next to the plugin, as dist/xrate/ and dist/aligner/ are. This module
// is imported by the plugin's entry point, so it is bundled into
// jbrowse-plugin-xrate.js itself and import.meta.url is that file's URL, on
// the main thread and in JBrowse's RPC workers alike.
const base = new URL('./grammars/', import.meta.url).href

export function grammarsBaseUrl() {
  return base
}
