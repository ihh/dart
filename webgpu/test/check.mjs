// Checks an emission engine against xrate's own emission log-likelihoods,
// for the test cases written by make-jobs.sh.
//
//   node test/check.mjs [--backend=oracle|webgpu|both] CASEDIR [NAME...]
//
// oracle: the double-precision CPU reference (src/oracle.js), which must
//         agree with xrate's probability-space values (Fast_prune) to 1e-9.
// webgpu: the WebGPU engine (src/gpu.js) under Node.js, using the 'webgpu'
//         npm package (Dawn); it must agree to within single-precision
//         tolerance. Without a GPU, Dawn can use SwiftShader, a CPU
//         implementation of Vulkan: set VK_ICD_FILENAMES to its ICD file
//         (see ../README.md). The browser equivalent is test/browser.mjs.
//
// The comparison with xrate's default, log-space values is reported but not
// checked: xrate's log-space sums use a lookup table, whose error grows with
// the number of terms (up to a few tenths of a nat on larger trees).

import { readFileSync, existsSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { prepareJob, itemsForSignature } from '../src/job.js';
import { computeSignature } from '../src/oracle.js';
import { compareValues } from '../src/compare.js';

const here = dirname (fileURLToPath (import.meta.url));

export function readCases () {
  const cases = [];
  for (const line of readFileSync (join (here, 'cases.txt'), 'utf8').split ('\n')) {
    if (/^\s*(#|$)/.test (line)) continue;
    const [name, args, known] = line.split ('|').map ((s) => s && s.trim ());
    cases.push ({ name, args, known });
  }
  return cases;
}

export function tolerance (backend, ref) {
  return backend === 'oracle' ? 1e-9 : 2e-3 + 2e-5 * Math.abs (ref);
}

// Compares results ({ [sigIndex]: { items, values } }) with a reference file.
// Returns a list of per-signature summaries and the number of failures.
export function checkResults (job, ref, results, backend) {
  const lines = [];
  let failures = 0, n = 0;
  for (const sig of job.signatures) {
    const r = ref.signatures[sig.index];
    const { items, values } = results[sig.index];
    const exact = r.values_fast_prune || r.values;
    let bad = 0, maxAbs = 0, inf = 0;
    for (let i = 0; i < items.outIndex.length; ++i) {
      const k = items.outIndex[i];
      const v = exact[k];
      if (v === null || v === undefined) continue;
      ++n;
      const rv = v === '-inf' ? -Infinity : v;
      const c = values[i];
      if (rv === -Infinity || c === -Infinity || !Number.isFinite (c)) {
        if (!(rv === -Infinity && c === -Infinity)) { ++inf; ++bad; }
        continue;
      }
      const d = Math.abs (c - rv);
      maxAbs = Math.max (maxAbs, d);
      if (d > tolerance (backend, rv)) ++bad;
    }
    const log = compareValues (values, items, r.values);
    lines.push (`  sig ${sig.index} ${sig.kind} S=${job.chains[sig.chain].states} K=${sig.K} ${r.name}: `
      + `max |diff| ${maxAbs.toExponential (2)} (vs log space ${log.maxAbs.toExponential (2)})`
      + (inf ? `, ${inf} infinity mismatches` : '') + (bad ? `, ${bad} FAILED` : ''));
    if (bad) ++failures;
  }
  return { lines, failures, n };
}

async function webgpuEngine () {
  let webgpu;
  for (const spec of ['webgpu', join (here, '..', 'node_modules', 'webgpu', 'index.js')]) {
    try { webgpu = await import (spec); break; } catch { /* try the next */ }
  }
  if (!webgpu) throw new Error ("the 'webgpu' npm package is not installed (cd webgpu && npm install)");
  Object.assign (globalThis, webgpu.globals);
  const { EmissionGPU } = await import ('../src/gpu.js');
  return EmissionGPU.create (webgpu.create ([]));
}

async function main () {
  const args = process.argv.slice (2);
  let backend = 'oracle';
  const rest = [];
  for (const a of args) {
    const m = a.match (/^--backend=(\w+)$/);
    if (m) backend = m[1]; else rest.push (a);
  }
  const [caseDir, ...names] = rest;
  if (!caseDir) {
    console.error ('usage: node test/check.mjs [--backend=oracle|webgpu|both] CASEDIR [NAME...]');
    process.exit (2);
  }
  const backends = backend === 'both' ? ['oracle', 'webgpu'] : [backend];
  let engine = null;
  if (backends.includes ('webgpu')) {
    engine = await webgpuEngine ();
    console.log ('WebGPU adapter:', JSON.stringify (engine.adapterInfo));
  }
  let failedCases = 0;
  for (const c of readCases ()) {
    if (names.length && !names.includes (c.name)) continue;
    const jobFile = join (caseDir, `${c.name}.job.json`), refFile = join (caseDir, `${c.name}.ref.json`);
    if (!existsSync (jobFile)) { console.log (`${c.name}: no job file (run make-jobs.sh)`); ++failedCases; continue; }
    const job = prepareJob (readFileSync (jobFile, 'utf8'));
    const ref = JSON.parse (readFileSync (refFile, 'utf8'));
    for (const b of backends) {
      const t0 = performance.now ();
      let results;
      if (b === 'oracle') {
        results = {};
        for (const sig of job.signatures) {
          const items = itemsForSignature (job, sig);
          results[sig.index] = { items, values: computeSignature (job, sig, items) };
        }
      } else {
        results = await engine.compute (job);
      }
      const secs = (performance.now () - t0) / 1000;
      const { lines, failures, n } = checkResults (job, ref, results, b);
      const status = failures ? (c.known ? `known difference (${c.known})` : 'FAILED') : 'ok';
      console.log (`${c.name} [${b}]: ${n} emissions checked in ${secs.toFixed (3)} s: ${status}`);
      if (failures || process.env.VERBOSE) console.log (lines.join ('\n'));
      if (failures && !c.known) ++failedCases;
    }
  }
  if (engine) engine.destroy ();
  console.log (failedCases ? `${failedCases} case(s) FAILED` : 'all cases OK');
  process.exit (failedCases ? 1 : 0);
}

if (process.argv[1] === fileURLToPath (import.meta.url)) main ();
