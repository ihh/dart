// Runs xrate in a Web Worker, so that long jobs don't block the page.
//
//   import { XrateClient } from './xrate-client.js';
//   const xrate = new XrateClient();            // worker URL defaults to
//                                               // ./xrate-worker.js
//   const result = await xrate.run({
//     args: ['-p', 'rev', 'alignment.stk'],
//     files: { 'alignment.stk': text },
//     onStderr: (line) => console.log(line),    // progress, as it happens
//   });
//   xrate.cancel();   // stops a running job (its promise rejects with
//                     // an Error whose name is 'AbortError')
//
// Jobs run one at a time, in the order they were submitted.

export class XrateClient {
  // options:
  //   workerUrl   URL of xrate-worker.js
  //   moduleUrl, wasmUrl   URLs of xrate-web.mjs and xrate-web.wasm, if
  //               they are not next to xrate-worker.js
  constructor(options = {}) {
    this.workerUrl = new URL(options.workerUrl || './xrate-worker.js', import.meta.url);
    if (options.moduleUrl) this.workerUrl.searchParams.set('module', new URL(options.moduleUrl, location.href).href);
    if (options.wasmUrl) this.workerUrl.searchParams.set('wasm', new URL(options.wasmUrl, location.href).href);
    this.nextId = 1;
    this.cancelled = 0;  // number of cancel() calls, to drop queued jobs
    this.queue = Promise.resolve();
    this.current = null;
    this.worker = null;
  }

  _startWorker() {
    if (!this.worker) {
      this.worker = new Worker(this.workerUrl, { type: 'module' });
      this.worker.onmessage = (event) => this._receive(event.data);
      this.worker.onerror = (event) => {
        event.preventDefault();
        this._finish(new Error(`xrate worker failed: ${event.message || 'could not start'}`));
        this._stopWorker();
      };
    }
    return this.worker;
  }

  _stopWorker() {
    if (this.worker) {
      this.worker.terminate();
      this.worker = null;
    }
  }

  // Loads xrate in the background, so the first run starts sooner.
  init() {
    return this._submit({ type: 'init' }, {});
  }

  // Runs xrate; see XrateRunner.run in xrate-runner.js for the job fields
  // and the result. Rejects only if xrate could not be run at all (or the
  // job was cancelled); xrate's own errors give a non-zero exitCode.
  run({ args = [], files = {}, stdin = '', onStdout, onStderr } = {}) {
    return this._submit({ args, files, stdin }, { onStdout, onStderr });
  }

  // Cancels the running job and any queued ones.
  cancel() {
    this._stopWorker();
    this._finish(abortError());
    this.cancelled += 1;
  }

  _submit(message, callbacks) {
    const epoch = this.cancelled;
    const job = this.queue.then(() => {
      if (this.cancelled !== epoch) throw abortError();
      return new Promise((resolve, reject) => {
        const id = this.nextId++;
        this.current = { id, resolve, reject, ...callbacks };
        this._startWorker().postMessage({ id, ...message });
      });
    });
    this.queue = job.catch(() => {});
    return job;
  }

  _receive(data) {
    const job = this.current;
    if (!job || data.id !== job.id) return;
    if (data.type === 'stdout') {
      if (job.onStdout) job.onStdout(data.line);
    } else if (data.type === 'stderr') {
      if (job.onStderr) job.onStderr(data.line);
    } else if (data.type === 'done') {
      this.current = null;
      job.resolve(data.result);
    } else if (data.type === 'error') {
      this._finish(new Error(data.message));
    }
  }

  _finish(error) {
    const job = this.current;
    this.current = null;
    if (job) job.reject(error);
  }
}

function abortError() {
  const err = new Error('xrate job cancelled');
  err.name = 'AbortError';
  return err;
}
