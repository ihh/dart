// Computes the emission tables of a job, for xrate to read back
// (the two-phase transport of doc/WebGPU.md):
//
//   xrate ... -emission-job job.json aln.stk                 # phase 1 (patched xrate)
//   node test/compute-tables.mjs [--backend=oracle|webgpu] job.json tables.txt
//   xrate ... -emission-tables tables.txt aln.stk            # phase 2
//
// The harness writes jobs too (xrate-emitjob -job).

import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { prepareJob, itemsForSignature } from '../src/job.js';
import { computeSignature } from '../src/oracle.js';
import { emissionTables, formatTables } from '../src/tables.js';

const here = dirname (fileURLToPath (import.meta.url));
let backend = 'oracle';
const files = [];
for (const a of process.argv.slice (2)) {
  const m = a.match (/^--backend=(\w+)$/);
  if (m) backend = m[1]; else files.push (a);
}
if (files.length !== 2) {
  console.error ('usage: node test/compute-tables.mjs [--backend=oracle|webgpu] JOB.json TABLES.txt');
  process.exit (2);
}
const job = prepareJob (readFileSync (files[0], 'utf8'));
const t0 = performance.now ();
let results;
if (backend === 'oracle') {
  results = {};
  for (const sig of job.signatures) {
    const items = itemsForSignature (job, sig);
    results[sig.index] = { items, values: computeSignature (job, sig, items) };
  }
} else {
  const webgpu = await import ('webgpu').catch (() => import (join (here, '..', 'node_modules', 'webgpu', 'index.js')));
  Object.assign (globalThis, webgpu.globals);
  const { EmissionGPU } = await import ('../src/gpu.js');
  const engine = await EmissionGPU.create (webgpu.create ([]));
  results = await engine.compute (job);
  engine.destroy ();
}
const secs = (performance.now () - t0) / 1000;
writeFileSync (files[1], formatTables (job, emissionTables (job, results), backend === 'oracle' ? 17 : 9));
console.log (`${backend}: ${job.signatures.length} tables computed in ${secs.toFixed (2)} s, written to ${files[1]}`);
