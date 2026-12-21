// WebGPU engine for xrate's phylogenetic emission log-likelihoods.
//
//   const engine = await EmissionGPU.create (navigator.gpu);
//   const results = await engine.compute (job);   // job from prepareJob()
//   // results[sigIndex] = { items, values }      (values: Float64Array)
//   engine.destroy ();
//
// Signatures with the same shape (see shader.js) are computed by one kernel
// in one dispatch, with one "member" per chain. Signatures with context
// columns take two dispatches (with and without the emitted columns) and are
// subtracted here. Rows not attached to the tree are scored on the CPU.

import { itemsForSignature } from './job.js';
import { unattachedRowsLogLike } from './oracle.js';
import { kernelSource, treeLayout, shapeKey, WORKGROUP_SIZE } from './shader.js';

const MAX_WORKGROUPS_X = 65535;

export class EmissionGPU {
  constructor (device, adapterInfo, gpu) {
    this.device = device;
    this.gpu = gpu;   // keep the GPU object alive (under Node.js, Dawn's instance dies with it)
    this.adapterInfo = adapterInfo;
    this.pipelines = new Map ();
    this.lastTimings = null;
  }

  static async create (gpu, { powerPreference = 'high-performance' } = {}) {
    if (!gpu) throw new Error ('WebGPU is not available');
    const adapter = await gpu.requestAdapter ({ powerPreference });
    if (!adapter) throw new Error ('No WebGPU adapter');
    const limits = {};
    for (const name of ['maxStorageBufferBindingSize', 'maxBufferSize', 'maxComputeWorkgroupStorageSize'])
      if (adapter.limits[name]) limits[name] = adapter.limits[name];
    const device = await adapter.requestDevice ({ requiredLimits: limits });
    const info = adapter.info || {};
    return new EmissionGPU (device, {
      vendor: info.vendor, architecture: info.architecture, device: info.device,
      description: info.description, isFallbackAdapter: adapter.isFallbackAdapter,
    }, gpu);
  }

  destroy () { this.device.destroy (); }

  buffer (data, usage = GPUBufferUsage.STORAGE) {
    const size = Math.max (16, Math.ceil (data.byteLength / 4) * 4);
    const buf = this.device.createBuffer ({ size, usage: usage | GPUBufferUsage.COPY_DST, mappedAtCreation: true });
    new data.constructor (buf.getMappedRange (0, data.byteLength)).set (data);
    buf.unmap ();
    return buf;
  }

  async pipeline (source) {
    let p = this.pipelines.get (source);
    if (!p) {
      this.device.pushErrorScope ('validation');
      const module = this.device.createShaderModule ({ code: source });
      p = await this.device.createComputePipelineAsync ({ layout: 'auto', compute: { module, entryPoint: 'main' } })
        .catch ((e) => e);
      const error = await this.device.popErrorScope ();
      if (error || p instanceof Error) {
        const info = await module.getCompilationInfo ();
        const messages = info.messages.map ((m) => `${m.lineNum}:${m.linePos} ${m.message}`).join ('\n');
        throw new Error (`WebGPU kernel failed to compile: ${(error || p).message}\n${messages}`);
      }
      this.pipelines.set (source, p);
    }
    return p;
  }

  // Computes every signature of the job (or those listed).
  async compute (job, sigIndices = job.signatures.map ((s) => s.index)) {
    const t0 = now ();
    const device = this.device;
    const layout = treeLayout (job);

    // job-wide data
    const leafProb = this.buffer (Float32Array.from (job.leafProb));
    const gap = this.buffer (Uint32Array.from (job.gap));
    const transOffset = [], priorOffset = [];
    let tLen = 0, pLen = 0;
    for (const c of job.chains) { transOffset.push (tLen); priorOffset.push (pLen); tLen += c.trans.length; pLen += c.prior.length; }
    const transAll = new Float32Array (tLen), priorAll = new Float32Array (pLen);
    job.chains.forEach ((c, i) => { transAll.set (c.trans, transOffset[i]); priorAll.set (c.prior, priorOffset[i]); });
    const trans = this.buffer (transAll), prior = this.buffer (priorAll);
    const owned = [leafProb, gap, trans, prior];

    // group the signatures by shape
    const groups = new Map ();
    for (const i of sigIndices) {
      const sig = job.signatures[i];
      const key = shapeKey (job, sig) + '|' + sig.kind;
      if (!groups.has (key)) groups.set (key, []);
      groups.get (key).push (sig);
    }

    const results = {};
    const pending = [];
    let dispatches = 0, gpuItems = 0;
    for (const sigs of groups.values ()) {
      const sig0 = sigs[0];
      const items = itemsForSignature (job, sig0);
      const nItems = items.start.length;
      if (nItems === 0) {
        for (const s of sigs) results[s.index] = { items, values: new Float64Array (0) };
        continue;
      }
      const S = job.chains[sig0.chain].states;
      const pipeline = await this.pipeline (kernelSource (job, layout, sig0));
      const itemData = new Int32Array (2 * nItems);
      for (let i = 0; i < nItems; ++i) { itemData[2 * i] = items.start[i]; itemData[2 * i + 1] = items.end[i]; }
      const itemBuf = this.buffer (itemData);
      const memberData = new Uint32Array (2 * sigs.length);
      sigs.forEach ((s, m) => { memberData[2 * m] = transOffset[s.chain]; memberData[2 * m + 1] = priorOffset[s.chain]; });
      const memberBuf = this.buffer (memberData);
      owned.push (itemBuf, memberBuf);

      const T = Math.min (WORKGROUP_SIZE, 2 ** Math.ceil (Math.log2 (S)));
      const IPW = WORKGROUP_SIZE / T;
      const total = nItems * sigs.length;
      const workgroups = Math.ceil (total / IPW);
      const wx = Math.min (workgroups, MAX_WORKGROUPS_X), wy = Math.ceil (workgroups / wx);

      const passes = sig0.hasContext ? [1, 0] : [0];   // marginal (wildcard emissions), then joint
      const outBufs = [];
      const encoder = device.createCommandEncoder ();
      for (const wildEmit of passes) {
        const params = new ArrayBuffer (16);
        new Uint32Array (params, 0, 3).set ([nItems, sigs.length, wildEmit]);
        new Float32Array (params, 12, 1)[0] = wildEmit ? NaN : -Infinity;   // NaN: the marginal failed
        const paramBuf = this.buffer (new Uint8Array (params), GPUBufferUsage.UNIFORM);
        const out = device.createBuffer ({ size: 4 * total, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC });
        const read = device.createBuffer ({ size: 4 * total, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST });
        owned.push (paramBuf, out, read);
        const bindGroup = device.createBindGroup ({
          layout: pipeline.getBindGroupLayout (0),
          entries: [paramBuf, leafProb, gap, trans, prior, itemBuf, memberBuf, out]
            .map ((buffer, binding) => ({ binding, resource: { buffer } })),
        });
        const pass = encoder.beginComputePass ();
        pass.setPipeline (pipeline);
        pass.setBindGroup (0, bindGroup);
        pass.dispatchWorkgroups (wx, wy);
        pass.end ();
        encoder.copyBufferToBuffer (out, 0, read, 0, 4 * total);
        outBufs.push (read);
        ++dispatches;
      }
      gpuItems += total * passes.length;
      device.queue.submit ([encoder.finish ()]);
      pending.push ({ sigs, items, nItems, outBufs });
    }

    // read back
    for (const { sigs, items, nItems, outBufs } of pending) {
      const arrays = [];
      for (const read of outBufs) {
        await read.mapAsync (GPUMapMode.READ);
        arrays.push (new Float32Array (read.getMappedRange ().slice (0)));
        read.unmap ();
      }
      const joint = arrays[arrays.length - 1], marginal = arrays.length > 1 ? arrays[0] : null;
      const unattached = job.unattachedRows.length > 0;
      sigs.forEach ((s, m) => {
        const values = new Float64Array (nItems);
        for (let i = 0; i < nItems; ++i) {
          let v = joint[m * nItems + i];
          if (v === -Infinity) { values[i] = v; continue; }
          if (unattached) v += unattachedRowsLogLike (job, s, items.start[i], items.end[i], false);
          const mv = marginal ? marginal[m * nItems + i] : NaN;
          if (!Number.isNaN (mv)) {   // as xrate: if the marginal failed, nothing is subtracted
            v -= mv;
            if (unattached) v -= unattachedRowsLogLike (job, s, items.start[i], items.end[i], true);
          }
          values[i] = v;
        }
        results[s.index] = { items, values };
      });
    }
    for (const b of owned) b.destroy ();
    this.lastTimings = { seconds: (now () - t0) / 1000, dispatches, gpuItems, groups: groups.size };
    return results;
  }
}

function now () { return (typeof performance !== 'undefined' ? performance : Date).now (); }
