// Runs xrate's WebAssembly build (bin/xrate-web.mjs + bin/xrate-web.wasm)
// from JavaScript, in a browser (main thread or Web Worker) or in Node.js.
//
//   import { XrateRunner } from './xrate-runner.js';
//   const xrate = new XrateRunner({ moduleUrl: './xrate-web.mjs',
//                                   wasmUrl: './xrate-web.wasm' });
//   const result = await xrate.run({
//     args: ['-p', 'rev', '-t', 'trained.eg', 'alignment.stk'],
//     files: { 'alignment.stk': stockholmText },
//   });
//   // result.exitCode, result.stdout, result.stderr,
//   // result.files['trained.eg'] (files the run created or changed)
//
// xrate keeps global state, so every run gets a fresh instance of the
// program, with its own in-memory filesystem. The WebAssembly code is
// compiled once and shared between runs, so a new instance is cheap.
//
// A run is synchronous once it starts: in a browser, call this from a Web
// Worker (see xrate-worker.js and xrate-client.js) so the page stays
// responsive.

const WORKDIR = '/work';

/**
 * @typedef {object} XrateJob
 * @property {string[]} [args]  command-line arguments, without the program name
 * @property {Record<string, string | Uint8Array>} [files]  input files
 * @property {string} [stdin]  standard input
 * @property {(line: string) => void} [onStdout]  called with each line of output
 * @property {(line: string) => void} [onStderr]  called with each line of the log
 */

/**
 * @typedef {object} XrateResult
 * @property {number} exitCode
 * @property {string} stdout
 * @property {string} stderr
 * @property {Record<string, string | Uint8Array>} files  files the run created or changed
 * @property {number} elapsedMs
 */

/**
 * @typedef {object} XrateRunnerOptions
 * @property {string} [moduleUrl]  URL of xrate-web.mjs
 * @property {string} [wasmUrl]  URL of xrate-web.wasm
 * @property {Function} [createModule]  the factory exported by xrate-web.mjs
 * @property {WebAssembly.Module} [wasmModule]  xrate-web.wasm, compiled
 * @property {BufferSource} [wasmBinary]  the bytes of xrate-web.wasm
 */

export class XrateRunner {
  // options:
  //   moduleUrl   URL of xrate-web.mjs (required unless createModule is given)
  //   wasmUrl     URL of xrate-web.wasm (default: next to moduleUrl)
  //   createModule  the factory exported by xrate-web.mjs, if already imported
  //   wasmModule  a compiled WebAssembly.Module, or
  //   wasmBinary  the bytes of xrate-web.wasm (e.g. read from disk in Node.js)
  /** @param {XrateRunnerOptions} [options] */
  constructor(options = {}) {
    this.options = options;
    this.ready = null;
  }

  // Loads and compiles xrate. Called by run(); call it early to start the
  // download before the first run.
  init() {
    if (!this.ready) {
      this.ready = this._load().catch((err) => {
        this.ready = null;
        throw err;
      });
    }
    return this.ready;
  }

  async _load() {
    const { moduleUrl, wasmUrl, wasmBinary } = this.options;
    let createModule = this.options.createModule;
    if (!createModule) {
      if (!moduleUrl) throw new Error('XrateRunner: moduleUrl is required');
      createModule = (await import(/* webpackIgnore: true */ moduleUrl)).default;
    }
    let wasmModule = this.options.wasmModule;
    if (!wasmModule) {
      if (wasmBinary) {
        wasmModule = await WebAssembly.compile(wasmBinary);
      } else {
        const url = wasmUrl || new URL('xrate-web.wasm', new URL(moduleUrl, baseUrl())).href;
        wasmModule = await compileFromUrl(url);
      }
    }
    this.createModule = createModule;
    this.wasmModule = wasmModule;
  }

  // Runs xrate once.
  //   args      command-line arguments (without the program name)
  //   files     input files: { name: string | Uint8Array }; names are
  //             relative to the working directory, and may contain '/'
  //   stdin     text for standard input (default: empty)
  //   onStdout, onStderr   called with each line of output as it is
  //             written (the same text is also returned in the result)
  // Returns { exitCode, stdout, stderr, files, elapsedMs }, where files holds
  // every file that the run created or changed, as text if it is valid
  // UTF-8 and as a Uint8Array otherwise. Errors reported by xrate give a
  // non-zero exitCode rather than an exception.
  /**
   * @param {XrateJob} [job]
   * @returns {Promise<XrateResult>}
   */
  async run({ args = [], files = {}, stdin = '', onStdout, onStderr } = {}) {
    await this.init();
    const stdout = [];
    const stderr = [];
    const input = new TextEncoder().encode(stdin);
    let inputPos = 0;
    const module = await this.createModule({
      noInitialRun: true,
      print: (line) => { stdout.push(line); if (onStdout) onStdout(line); },
      printErr: (line) => { stderr.push(line); if (onStderr) onStderr(line); },
      stdin: () => (inputPos < input.length ? input[inputPos++] : null),
      instantiateWasm: (imports, done) => {
        WebAssembly.instantiate(this.wasmModule, imports).then(
          (instance) => done(instance, this.wasmModule));
        return {};
      },
    });
    const { FS } = module;
    FS.mkdirTree(WORKDIR);
    FS.chdir(WORKDIR);
    for (const [name, content] of Object.entries(files)) {
      checkName(name);
      const dir = name.includes('/') ? name.slice(0, name.lastIndexOf('/')) : '';
      if (dir) FS.mkdirTree(`${WORKDIR}/${dir}`);
      FS.writeFile(`${WORKDIR}/${name}`, content);
    }
    const before = snapshot(FS, WORKDIR);
    const start = now();
    let exitCode;
    try {
      exitCode = module.callMain(args.map(String));
    } catch (err) {
      // callMain normally turns exit() and uncaught C++ exceptions into an
      // exit status; anything else is a crash of the WebAssembly program.
      if (err && typeof err.status === 'number') {
        exitCode = err.status;
      } else {
        const message = `xrate crashed: ${err && err.message ? err.message : err}`;
        stderr.push(message);
        if (onStderr) onStderr(message);
        exitCode = 134;
      }
    }
    const elapsedMs = now() - start;
    const outputs = {};
    for (const [path, mtime] of snapshot(FS, WORKDIR)) {
      if (before.get(path) !== mtime) {
        outputs[path.slice(WORKDIR.length + 1)] = decode(FS.readFile(path));
      }
    }
    return {
      exitCode,
      stdout: joinLines(stdout),
      stderr: joinLines(stderr),
      files: outputs,
      elapsedMs,
    };
  }
}

function checkName(name) {
  if (!name || name.startsWith('/') || name.split('/').some((part) => part === '..' || part === '')) {
    throw new Error(`XrateRunner: bad input file name '${name}'`);
  }
}

// Maps each regular file under dir to its modification time.
function snapshot(FS, dir, map = new Map()) {
  for (const entry of FS.readdir(dir)) {
    if (entry === '.' || entry === '..') continue;
    const path = `${dir}/${entry}`;
    const stat = FS.stat(path);
    if (FS.isDir(stat.mode)) snapshot(FS, path, map);
    else if (FS.isFile(stat.mode)) map.set(path, `${+stat.mtime}:${stat.size}`);
  }
  return map;
}

function decode(bytes) {
  try {
    return new TextDecoder('utf-8', { fatal: true }).decode(bytes);
  } catch {
    return bytes;
  }
}

function joinLines(lines) {
  return lines.length ? `${lines.join('\n')}\n` : '';
}

function now() {
  return typeof performance !== 'undefined' ? performance.now() : Date.now();
}

function baseUrl() {
  if (typeof location !== 'undefined') return location.href;
  return import.meta.url;
}

async function compileFromUrl(url) {
  if (WebAssembly.compileStreaming) {
    try {
      return await WebAssembly.compileStreaming(fetch(url));
    } catch (err) {
      // Servers that send the wrong MIME type for .wasm defeat streaming
      // compilation; fall back to downloading the bytes first.
      if (!(err instanceof TypeError)) throw err;
    }
  }
  const response = await fetch(url);
  if (!response.ok) throw new Error(`Could not load ${url}: ${response.status} ${response.statusText}`);
  return WebAssembly.compile(await response.arrayBuffer());
}
