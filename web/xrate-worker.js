// Web Worker that runs xrate (see xrate-client.js for the other side).
// Load it as a module worker:
//   new Worker(new URL('./xrate-worker.js', import.meta.url), { type: 'module' })
//
// Messages in:  { id, args, files, stdin }   (see XrateRunner.run)
//               { id, type: 'init' }         (load xrate without running it)
// Messages out: { id, type: 'stdout' | 'stderr', line }   while running
//               { id, type: 'done', result }              when finished
//               { id, type: 'error', message }            if xrate could not be
//                                                          loaded or started

import { XrateRunner } from './xrate-runner.js';

const params = new URL(import.meta.url).searchParams;
const moduleUrl = new URL(params.get('module') || './xrate-web.mjs', import.meta.url).href;
const wasmUrl = new URL(params.get('wasm') || './xrate-web.wasm', import.meta.url).href;
const runner = new XrateRunner({ moduleUrl, wasmUrl });

self.onmessage = async (event) => {
  const { id, type, args, files, stdin } = event.data;
  try {
    if (type === 'init') {
      await runner.init();
      self.postMessage({ id, type: 'done', result: null });
      return;
    }
    const result = await runner.run({
      args,
      files,
      stdin,
      onStdout: (line) => self.postMessage({ id, type: 'stdout', line }),
      onStderr: (line) => self.postMessage({ id, type: 'stderr', line }),
    });
    self.postMessage({ id, type: 'done', result });
  } catch (err) {
    self.postMessage({ id, type: 'error', message: err && err.message ? err.message : String(err) });
  }
};
