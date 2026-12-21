// Runs the JSPI transport demo (hook-demo.cc).
//
//   node --experimental-wasm-jspi webgpu/jspi/run.mjs      (Node.js: JS stand-in for the GPU)
//   node webgpu/jspi/run.mjs --browser CASEDIR [NAME]      (Chromium: the real WebGPU engine)
//
// In the browser the C++ code waits, via JSPI, for the WebGPU engine to
// compute all the emissions of a test case (default: xdecoder), and checks
// that it got the number of values it expected; a second call asks for one
// value too many, so that the C++ side throws (and catches) an exception
// after resuming.

import { readFileSync, existsSync } from 'node:fs';
import { dirname, join, normalize } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { createRequire } from 'node:module';

const here = dirname (fileURLToPath (import.meta.url));
const buildDir = join (here, '..', '..', 'build', 'jspi');
const args = process.argv.slice (2);

if (args[0] !== '--browser') {
  const { default: createDemo } = await import (pathToFileURL (join (buildDir, 'hook-demo.mjs')).href);
  let calls = 0;
  const Module = await createDemo ({
    print: (s) => console.log ('[wasm]', s),
    xrateEmissions: async (jobText, count) => {
      ++calls;
      await new Promise ((r) => setTimeout (r, 20));   // stands in for the GPU
      const n = calls === 1 ? count : count - 1;
      return Float32Array.from ({ length: n }, () => -1.5);
    },
  });
  const status = await Module.callMain (['1000']);
  console.log ('main returned', status, 'after', calls, 'asynchronous calls');
} else {
  const [, caseDir, name = 'xdecoder'] = args;
  const require = createRequire (import.meta.url);
  let pw;
  try { pw = await import ('playwright'); } catch {
    for (const dir of (process.env.NODE_PATH || '').split (':').filter (Boolean))
      try { pw = require (join (dir, 'playwright')); break; } catch { /* next */ }
  }
  const browser = await pw.chromium.launch ({ headless: true, args: ['--enable-unsafe-webgpu'] });
  const page = await browser.newPage ();
  page.on ('console', (m) => console.log ('[page]', m.text ()));
  page.on ('pageerror', (e) => console.log ('[page error]', e.message));
  const srcDir = join (here, '..', 'src');
  await page.route ('http://localhost/**', (route) => {
    const path = new URL (route.request ().url ()).pathname;
    let file = null, type = 'text/javascript';
    if (path === '/index.html') return route.fulfill ({ status: 200, contentType: 'text/html', body: '<!doctype html><html><body></body></html>' });
    if (path.startsWith ('/src/')) file = join (srcDir, normalize (path.slice (5)));
    else if (path.startsWith ('/build/')) { file = join (buildDir, normalize (path.slice (7))); if (file.endsWith ('.wasm')) type = 'application/wasm'; }
    else if (path.startsWith ('/case/')) { file = join (caseDir, normalize (path.slice (6))); type = 'application/json'; }
    if (!file || !existsSync (file)) return route.fulfill ({ status: 404, body: 'not found' });
    return route.fulfill ({ status: 200, contentType: type, body: readFileSync (file) });
  });
  await page.goto ('http://localhost/index.html');
  const out = await page.evaluate (async (name) => {
    const { prepareJob } = await import ('/src/job.js');
    const { EmissionGPU } = await import ('/src/gpu.js');
    const { default: createDemo } = await import ('/build/hook-demo.mjs');
    const engine = await EmissionGPU.create (navigator.gpu);
    const jobText = await (await fetch (`/case/${name}.job.json`)).text ();
    const job = prepareJob (jobText);
    let total = 0, sum = 0;
    const log = [];
    const Module = await createDemo ({
      print: (s) => log.push ('[wasm] ' + s),
      xrateEmissions: async (text, count) => {
        const results = await engine.compute (job);
        const all = Object.values (results).map ((r) => r.values);
        const flat = new Float32Array (all.reduce ((n, v) => n + v.length, 0));
        let k = 0;
        for (const v of all) { flat.set (v, k); k += v.length; }
        log.push (`[js] computed ${flat.length} emissions on the GPU for a request of ${count}`);
        return flat;
      },
    });
    for (const r of Object.values (await engine.compute (job))) {
      total += r.values.length;
      for (const v of r.values) if (Number.isFinite (v)) sum += Math.fround (v);
    }
    const status = await Module.callMain ([String (total)]);
    log.push (`main returned ${status}; expected sum of finite values ${sum.toPrecision (6)} (the C++ sum includes any -inf)`);
    return { adapter: engine.adapterInfo, log };
  }, name);
  console.log ('adapter:', JSON.stringify (out.adapter));
  console.log (out.log.join ('\n'));
  await browser.close ();
}
