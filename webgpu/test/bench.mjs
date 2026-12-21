// Times the emission engines on a job (no reference needed).
//
//   node test/bench.mjs JOB.json [--backend=oracle|webgpu] [--kind=pair|left|right|all]
//                      [--limit=N] [--repeat=R]
//
// --limit computes only the first N items of each signature (useful for the
// slow CPU oracle; times are then extrapolated to all items). The WebGPU time
// of the first run includes compiling the kernels; later runs (--repeat)
// reuse them.

import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { prepareJob, itemsForSignature } from '../src/job.js';
import { computeSignature } from '../src/oracle.js';

const here = dirname (fileURLToPath (import.meta.url));
const opts = { backend: 'webgpu', kind: 'all', limit: 0, repeat: 1 };
const files = [];
for (const a of process.argv.slice (2)) {
  const m = a.match (/^--(\w+)=(.*)$/);
  if (m) opts[m[1]] = /^\d+$/.test (m[2]) ? Number (m[2]) : m[2]; else files.push (a);
}
if (files.length !== 1) {
  console.error ('usage: node test/bench.mjs JOB.json [--backend=oracle|webgpu] [--kind=pair|left|right|all] [--limit=N] [--repeat=R]');
  process.exit (2);
}

let t = performance.now ();
const job = prepareJob (readFileSync (files[0], 'utf8'));
console.log (`loaded job in ${((performance.now () - t) / 1000).toFixed (2)} s: ${job.rows} rows, ${job.columns} columns, `
  + `${job.nodes} nodes, ${job.signatures.length} signatures, ${job.envelope.start.length} subsequences`);
const sigs = job.signatures.filter ((s) => opts.kind === 'all' || s.kind === opts.kind);
const allItems = sigs.reduce ((n, s) => n + itemsForSignature (job, s).start.length, 0);
console.log (`${sigs.length} signatures (${opts.kind}), ${allItems} emissions`);

if (opts.backend === 'oracle') {
  let n = 0;
  t = performance.now ();
  for (const sig of sigs) {
    const items = itemsForSignature (job, sig);
    if (opts.limit) for (const k of ['start', 'end', 'outIndex']) items[k] = items[k].subarray (0, opts.limit);
    computeSignature (job, sig, items);
    n += items.start.length;
  }
  const secs = (performance.now () - t) / 1000;
  console.log (`oracle: ${n} emissions in ${secs.toFixed (2)} s: ${(1e6 * secs / n).toFixed (2)} us each; `
    + `all ${allItems}: ~${(secs * allItems / n).toFixed (1)} s`);
} else {
  const webgpu = await import ('webgpu').catch (() => import (join (here, '..', 'node_modules', 'webgpu', 'index.js')));
  Object.assign (globalThis, webgpu.globals);
  const { EmissionGPU } = await import ('../src/gpu.js');
  const engine = await EmissionGPU.create (webgpu.create ([]));
  console.log ('adapter:', JSON.stringify (engine.adapterInfo));
  for (let r = 0; r < opts.repeat; ++r) {
    t = performance.now ();
    await engine.compute (job, sigs.map ((s) => s.index));
    const secs = (performance.now () - t) / 1000;
    console.log (`webgpu run ${r + 1}: ${allItems} emissions in ${secs.toFixed (2)} s: ${(1e6 * secs / allItems).toFixed (3)} us each `
      + JSON.stringify (engine.lastTimings));
  }
  engine.destroy ();
}
