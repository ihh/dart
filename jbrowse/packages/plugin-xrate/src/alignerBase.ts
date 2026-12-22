// Where the plugin's copy of the aligner (dist/aligner/) is served from: next
// to the plugin, as dist/xrate/ is. This module is imported by the plugin's
// entry point, so it is bundled into jbrowse-plugin-xrate.js itself and
// import.meta.url is that file's URL, on the main thread and in JBrowse's RPC
// workers alike.
const base = new URL('./aligner/', import.meta.url).href

export function alignerBaseUrl() {
  return base
}
