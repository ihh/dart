# xrate in the browser

A web page that runs xrate on the user's own computer, using the
WebAssembly build. There is no server-side component: the page is a set of
static files, and alignments and grammars never leave the browser.

## Building and trying it

```sh
source /path/to/emsdk/emsdk_env.sh   # the Emscripten SDK; see doc/WebAssembly.md
make web                             # builds the site in build/web
python3 -m http.server -d build/web  # or any static web server
```

Then open <http://localhost:8000/>. The page has to be served over HTTP(S);
browsers won't run WebAssembly or module workers from `file://` URLs.

To publish the page, copy `build/web` to any static host. Serve `.wasm`
files as `application/wasm` if you can (most servers do); the page still
works otherwise, but loads more slowly.

`make test-web` checks the site: every grammar in the library loads, every
example runs, and (if [Playwright](https://playwright.dev) is installed) the
page works in headless Chromium.

## What the page does

1. **Alignment**: paste or open a [Stockholm](../doc/formats.md) file, or
   choose an example. A tree can be given as a `#=GF NH` line; otherwise
   ask xrate to estimate one.
2. **Model**: one of xrate's built-in models (`-p`), a grammar from the
   library (the `grammars/` directory of this repository), or your own
   grammar. "Edit a copy" starts your own grammar from a library one.
3. **Tasks**: the common options, plus a box for any other command-line
   options. The equivalent `xrate` command line is shown as you go, so
   what works here can be repeated with the native program.

Results appear in tabs: the annotated alignment (xrate's standard output),
any files xrate wrote (a trained grammar, a macro-expanded grammar), and the
log. A trained grammar can be used as the starting point for the next run
("Use as your grammar"). The alignment and your grammar are remembered by
the browser between visits.

## Files

| File | Purpose |
| --- | --- |
| `index.html`, `style.css`, `app.js` | The page |
| `library.json` | The grammars and example alignments the page offers |
| `xrate-runner.js` | Runs xrate (`xrate-web.mjs` and `xrate-web.wasm`, built by `make wasm`) from JavaScript |
| `xrate-worker.js` | A Web Worker that runs xrate with `xrate-runner.js` |
| `xrate-client.js` | Runs jobs in that worker from the page, with progress and cancellation |

`make web` copies these, the WebAssembly build, `grammars/` and the example
alignments into `build/web`.

## Using xrate from your own JavaScript

The last three files are independent of the page, and can be used to run
xrate from other web applications (the JBrowse plugin in `jbrowse/packages/plugin-xrate/` does).
In a page, run xrate in a worker so that long jobs don't freeze it:

```js
import { XrateClient } from './xrate-client.js';

const xrate = new XrateClient();      // expects xrate-worker.js, xrate-runner.js,
                                      // xrate-web.mjs and xrate-web.wasm alongside
const result = await xrate.run({
  args: ['-g', 'hky85.eg', '-t', 'trained.eg', 'alignment.stk'],
  files: { 'hky85.eg': grammarText, 'alignment.stk': stockholmText },
  onStderr: (line) => console.log(line),   // progress, while it runs
});
result.exitCode;              // 0 on success
result.stdout;                // the annotated alignment
result.files['trained.eg'];   // every file xrate created or changed
result.stderr;                // the log, including any error message
xrate.cancel();               // stops a running job
```

Each run is a fresh instance of the program with its own in-memory
filesystem, so runs don't affect each other. The arguments are exactly
those of the command-line program (see [doc/xrate.md](../doc/xrate.md)).

In a worker, or in Node.js, `XrateRunner` from `xrate-runner.js` does the
same job directly:

```js
import { XrateRunner } from './xrate-runner.js';
const xrate = new XrateRunner({ moduleUrl: './xrate-web.mjs' });
const result = await xrate.run({ args: ['-p', 'rev', 'a.stk'], files: { 'a.stk': text } });
```

`tests/web/test-runner.mjs` shows its use under Node.js.
