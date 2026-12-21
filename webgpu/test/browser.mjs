// Runs the WebGPU engine inside headless Chromium (on the page's main thread
// and in a dedicated Web Worker, src/worker.js) and checks the results
// against xrate's reference values, as check.mjs does under Node.js.
//
//   node test/browser.mjs CASEDIR [NAME...]
//
// Needs Playwright with its Chromium (npx playwright install chromium).
// Chromium only exposes WebGPU to secure contexts, so the files are served
// from a fake http://localhost origin (page.route); --enable-unsafe-webgpu
// makes headless Chromium offer an adapter, which without a GPU is
// SwiftShader (a CPU implementation): this tests correctness, not speed.

import { readFileSync, existsSync } from 'node:fs';
import { dirname, join, normalize } from 'node:path';
import { fileURLToPath } from 'node:url';
import { createRequire } from 'node:module';
import { prepareJob, itemsForSignature } from '../src/job.js';
import { readCases, checkResults } from './check.mjs';

const here = dirname (fileURLToPath (import.meta.url));
const srcDir = join (here, '..', 'src');

async function loadPlaywright () {
  try { return await import ('playwright'); } catch { /* fall through */ }
  // a global install (npm install -g playwright) is not found by import ()
  const require = createRequire (import.meta.url);
  for (const dir of (process.env.NODE_PATH || '').split (':').filter (Boolean))
    try { return require (join (dir, 'playwright')); } catch { /* next */ }
  throw new Error ('Playwright is not installed (npm install -g playwright && npx playwright install chromium)');
}

const PAGE = `<!doctype html><html><head><meta charset="utf-8"><title>xrate WebGPU test</title></head>
<body><script type="module">
import { prepareJob } from '/src/job.js';
import { EmissionGPU } from '/src/gpu.js';
let engine = null, worker = null, nextId = 0;
const pending = new Map ();
function toPlain (results) {
  const out = {};
  for (const [k, v] of Object.entries (results)) out[k] = Array.from (ArrayBuffer.isView (v) ? v : v.values);
  return out;
}
window.runMain = async (name) => {
  if (!engine) engine = await EmissionGPU.create (navigator.gpu);
  const job = prepareJob (await (await fetch ('/case/' + name + '.job.json')).text ());
  const t0 = performance.now ();
  const results = await engine.compute (job);
  return { adapterInfo: engine.adapterInfo, seconds: (performance.now () - t0) / 1000, results: toPlain (results) };
};
window.runWorker = async (name) => {
  if (!worker) {
    worker = new Worker ('/src/worker.js', { type: 'module' });
    worker.onmessage = (e) => { const p = pending.get (e.data.id); pending.delete (e.data.id); p (e.data); };
  }
  const text = await (await fetch ('/case/' + name + '.job.json')).text ();
  const id = ++nextId, t0 = performance.now ();
  const reply = await new Promise ((resolve) => { pending.set (id, resolve); worker.postMessage ({ id, job: text }); });
  if (reply.error) throw new Error (reply.error);
  return { adapterInfo: reply.adapterInfo, seconds: (performance.now () - t0) / 1000, results: toPlain (reply.results) };
};
window.ready = true;
</script></body></html>`;

async function main () {
  const [caseDir, ...names] = process.argv.slice (2);
  if (!caseDir) {
    console.error ('usage: node test/browser.mjs CASEDIR [NAME...]');
    process.exit (2);
  }
  const { chromium } = await loadPlaywright ();
  const browser = await chromium.launch ({ headless: true, args: ['--enable-unsafe-webgpu'] });
  const page = await browser.newPage ();
  page.on ('console', (m) => { if (m.type () === 'error' || process.env.VERBOSE) console.log ('[page]', m.text ()); });
  page.on ('pageerror', (e) => console.log ('[page error]', e.message));
  await page.route ('http://localhost/**', (route) => {
    const path = new URL (route.request ().url ()).pathname;
    let file = null, type = 'application/json';
    if (path === '/' || path === '/index.html') return route.fulfill ({ status: 200, contentType: 'text/html', body: PAGE });
    if (path.startsWith ('/src/')) { file = join (srcDir, normalize (path.slice (5))); type = 'text/javascript'; }
    else if (path.startsWith ('/case/')) file = join (caseDir, normalize (path.slice (6)));
    if (!file || !existsSync (file)) return route.fulfill ({ status: 404, body: 'not found' });
    return route.fulfill ({ status: 200, contentType: type, body: readFileSync (file) });
  });
  await page.goto ('http://localhost/index.html');
  await page.waitForFunction (() => window.ready === true);
  const gpu = await page.evaluate (() => !!navigator.gpu && window.isSecureContext);
  if (!gpu) { console.log ('navigator.gpu is not available in this Chromium'); await browser.close (); process.exit (1); }

  let failedCases = 0, adapterShown = false;
  for (const c of readCases ()) {
    if (names.length && !names.includes (c.name)) continue;
    const jobFile = join (caseDir, `${c.name}.job.json`), refFile = join (caseDir, `${c.name}.ref.json`);
    if (!existsSync (jobFile)) { console.log (`${c.name}: no job file (run make-jobs.sh)`); ++failedCases; continue; }
    const job = prepareJob (readFileSync (jobFile, 'utf8'));
    const ref = JSON.parse (readFileSync (refFile, 'utf8'));
    for (const where of ['main', 'worker']) {
      let reply;
      try {
        reply = await page.evaluate (([fn, name]) => window[fn] (name), [where === 'main' ? 'runMain' : 'runWorker', c.name]);
      } catch (e) {
        console.log (`${c.name} [browser ${where}]: ERROR ${e.message.split ('\n')[0]}`);
        ++failedCases;
        continue;
      }
      if (!adapterShown) { console.log ('Chromium WebGPU adapter:', JSON.stringify (reply.adapterInfo)); adapterShown = true; }
      const results = {};
      for (const sig of job.signatures)
        results[sig.index] = { items: itemsForSignature (job, sig), values: reply.results[sig.index] };
      const { lines, failures, n } = checkResults (job, ref, results, 'webgpu');
      const status = failures ? (c.known ? `known difference (${c.known})` : 'FAILED') : 'ok';
      console.log (`${c.name} [browser ${where}]: ${n} emissions checked in ${reply.seconds.toFixed (3)} s: ${status}`);
      if (failures || process.env.VERBOSE) console.log (lines.join ('\n'));
      if (failures && !c.known) ++failedCases;
    }
  }
  await browser.close ();
  console.log (failedCases ? `${failedCases} case(s) FAILED` : 'all cases OK');
  process.exit (failedCases ? 1 : 0);
}

main ();
