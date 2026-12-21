// Dedicated Web Worker that owns a WebGPU device and computes emission
// tables on request. This is the "GPU worker" of doc/WebGPU.md: one per page,
// shared by the xrate workers (which talk to it through the page, or through
// a MessageChannel the page hands them).
//
//   const w = new Worker (new URL ('./worker.js', import.meta.url), { type: 'module' });
//   w.postMessage ({ id: 1, job: jobJsonTextOrObject, signatures: [...] /* optional */ });
//   w.onmessage = (e) => { const { id, results, timings, adapterInfo, error } = e.data; ... };
//
// results[sigIndex] is a Float64Array of log-likelihoods, in the item order
// of itemsForSignature (job, signature) (see job.js); the buffers are
// transferred, not copied.

import { prepareJob } from './job.js';
import { EmissionGPU } from './gpu.js';

let enginePromise = null;

self.onmessage = async (e) => {
  const { id, job: jobData, signatures } = e.data;
  try {
    if (!enginePromise) enginePromise = EmissionGPU.create (self.navigator.gpu);
    const engine = await enginePromise;
    const job = prepareJob (jobData);
    const results = await engine.compute (job, signatures);
    const out = {}, transfer = [];
    for (const [k, r] of Object.entries (results)) { out[k] = r.values; transfer.push (r.values.buffer); }
    self.postMessage ({ id, adapterInfo: engine.adapterInfo, timings: engine.lastTimings, results: out }, transfer);
  } catch (err) {
    enginePromise = null;
    self.postMessage ({ id, error: String ((err && err.stack) || err) });
  }
};
