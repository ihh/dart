# xrate as WebAssembly

xrate can be compiled to [WebAssembly](https://webassembly.org) with
[Emscripten](https://emscripten.org), so that it runs in web browsers and
under Node.js. The WebAssembly build is the same program as the native one,
built from the same sources, with the same options and output. It is used
by the [web page](../web/README.md) and the
[JBrowse plugin](../jbrowse/packages/plugin-xrate/README.md) in this repository.

## Building

Install the [Emscripten SDK](https://emscripten.org/docs/getting_started/downloads.html)
(xrate is tested with version 7.0.5), then:

```sh
source /path/to/emsdk/emsdk_env.sh
make wasm
```

This builds two programs in `bin/`, each a JavaScript file that loads the
`.wasm` file of the same name:

| Files | For |
| --- | --- |
| `xrate.js`, `xrate.wasm` | a command-line program for Node.js, with access to the computer's files |
| `xrate-web.mjs`, `xrate-web.wasm` | an ES module for web pages (and Node.js), with an in-memory filesystem |

The two `.wasm` files are identical; the JavaScript around them differs.
Object files go in `build/wasm/`, so the native and WebAssembly builds
don't interfere.

The build uses WebAssembly exception handling (`-fwasm-exceptions`), which
needs Node.js 17 or later, or a browser from 2022 or later (Chrome 95,
Firefox 100, Safari 15.2).

## Running xrate under Node.js

`bin/xrate.js` takes the same arguments as the native program and reads
and writes files in the same way:

```sh
node bin/xrate.js -g grammars/hky85.eg -t trained.eg tests/data/tree.stk
```

`make test-wasm` runs the [test suite](../tests/README.md) this way.

## Running xrate from JavaScript

`xrate-web.mjs` exports a factory, `createXrate`, that creates an instance
of the program. The program's files are in an in-memory filesystem, and
it is run by calling `callMain` with its arguments:

```js
import createXrate from './xrate-web.mjs';

const xrate = await createXrate({
  print: (line) => { /* standard output */ },
  printErr: (line) => { /* standard error: the log */ },
});
xrate.FS.writeFile('/a.stk', stockholmText);
const exitCode = xrate.callMain(['-p', 'rev', '/a.stk']);
```

An instance runs the program once: create a new one for each run. Rather
than use the module directly, use `web/xrate-runner.js`, which does this
for you, sets up the files, collects the output and the files xrate wrote,
and reuses the compiled WebAssembly between runs so that each new instance
takes a fraction of a second. In a web page, `web/xrate-client.js` runs the
same thing in a Web Worker, so that long runs don't freeze the page, and can
cancel a run. [web/README.md](../web/README.md#using-xrate-from-your-own-javascript)
describes both.

## The web page and the JBrowse plugin

- `make web` builds a static web site, in `build/web`, that runs xrate on
  alignments and grammars pasted or opened in the browser, and draws the
  rate matrices of a grammar it has trained as bubble plots. See
  [web/README.md](../web/README.md).
- `make jbrowse` builds a plugin for the [JBrowse 2](https://jbrowse.org)
  genome browser that runs xrate on alignments and shows its annotations as
  tracks. See [its README](../jbrowse/packages/plugin-xrate/README.md).

Neither needs a server beyond one that serves static files: xrate runs on
the user's own computer, and the data never leaves it.

## Differences from the native program

- **Speed.** Runs take about one and a half times as long as with the
  native program.
- **Memory.** A WebAssembly program can use at most 4 GB, and browsers may
  allow less.
- **Files.** Under `xrate-web.mjs`, xrate sees only the files it is given.
  A grammar that uses `&include` or Scheme's `load` needs the files those
  name to be given too. The Scheme files built into xrate, such as
  `xrate-stdlib.scm`, are always available (see
  [Loading code and libraries](XrateScheme.md#loading-code-and-libraries)).
- **File names.** `&include` expands `*`, `?` and `[...]` in file names,
  but not `~` or brace patterns such as `{a,b}.eg`.
- **Results.** Numbers can differ from the native program's in the last
  few digits, as they do between native compilers.

## Testing

| Command | Checks |
| --- | --- |
| `make test-wasm` | the test suite, run with `node bin/xrate.js`, and the JavaScript interface (`tests/web/test-runner.mjs`) |
| `make test-web` | the web site: that every library grammar loads and every example runs, and, if [Playwright](https://playwright.dev) is installed, that the page works in headless Chromium |
| `cd jbrowse && pnpm test` | the JBrowse plugin's annotation parsing, with real xrate runs |
| `cd jbrowse && pnpm test:e2e` | the plugin running in JBrowse Web, in headless Chromium |

## How it is put together

The Makefile builds the WebAssembly programs with the same rules as the
native one, using `em++` and `emcc` in place of the native compilers
(`WASM=1`; see the `WASM_*` variables for the link flags). Nothing in the
C++ code is specific to WebAssembly, except that `&include` uses `glob()`
without the GNU extensions when they are not available.

The Scheme interpreter, chibi-scheme, is compiled in, along with the Scheme
files it needs (see `SCHEME_EMBEDDED` in the Makefile), so the program
doesn't need any files besides its own `.js` and `.wasm`.
