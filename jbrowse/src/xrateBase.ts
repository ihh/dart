// Where the plugin's copy of xrate (dist/xrate/) is served from: next to the
// plugin. This module is imported by the plugin's entry point, so it is
// bundled into jbrowse-plugin-xrate.js itself and import.meta.url is that
// file's URL, on the main thread and in JBrowse's RPC workers alike.
const base = new URL('./xrate/', import.meta.url).href

export function xrateBaseUrl() {
  return base
}
