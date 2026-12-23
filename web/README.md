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
works otherwise, but loads more slowly. The page needs no cross-origin
isolation headers: the WebAssembly build is single-threaded, so it uses
neither SharedArrayBuffer nor JSPI. Every URL in the page is relative, so
it can be served from a subdirectory.

## The published site

`.github/workflows/pages.yml` builds the site and publishes it to GitHub
Pages at <https://evoldoers.github.io/xrate/> on each push to the default
branch that touches it, and can also be run by hand from the Actions tab. It runs
`make test-web` before uploading, and then drives the deployed site itself:

```sh
node tests/web/test-browser.mjs https://evoldoers.github.io/xrate/
```

That second run is what catches a file the build wrote but Pages does not
serve. Both runs set `REQUIRE_PLAYWRIGHT`, under which a missing Playwright
fails rather than skipping, so the deployment cannot pass untested.

`make test-web` checks the site: every grammar in the library loads, every
example runs, and (if [Playwright](https://playwright.dev) is installed) the
page works in headless Chromium. `node tests/web/test-bubbles.mjs` checks
the bubble plots on their own; it needs nothing but Node.js.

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

## Rate matrices

When a run writes a grammar — by training it (`-t`) or by expanding its
macros (`-x`) — the page draws a *bubble plot* of each Markov chain in
that grammar, below the results. There is nothing to set up: the panel
appears when there is a grammar to plot and stays hidden otherwise.

The plot is a grid with one row per *from* state and one column per *to*
state. The area of the bubble in a cell is the substitution rate from that
row's state to that column's state; the diagonal is empty. The panel below
the grid shows the chain's initial probability distribution in the same
way. The two panels have separate scales, so a bubble in one cannot be
compared with a bubble in the other; the reference bubble above the top
left corner says what area means what rate. Point at any bubble for the
exact value.

Colour says what kind of substitution a bubble is. Which schemes apply
depends on the chain's alphabet, which is read from its states:

| Alphabet | Colour schemes |
| --- | --- |
| nucleotide (4 states) | transition or transversion |
| dinucleotide (16) | number of nucleotide differences; canonical pairing kept or broken; transition and transversion counts |
| codon (61, or 64 with stop codons) | number of differences; synonymous or not; both together; transition and transversion counts, in two colourings; which positions differ |
| amino acid (20) | biochemical group (aromatic, hydrophobic, hydrophilic) |

Codon plots can also be reordered: alphabetically, by the genetic code, by
amino acid, by biochemical similarity, or in the order of Urbina and Tang
(2006). The last two draw the grid in blocks of synonymous codons. Stop
codons are not plotted. A chain over anything else — states with hidden
rate classes, say — is drawn in one colour, with its own state names as
labels.

"Download SVG" saves the figure as a standalone SVG file.

This is the plot that [`perl/visualizeRates.pl`](../doc/scripts.md) draws
with MetaPost and LaTeX, with the same geometry, areas, colours and
orderings; it is drawn here in the browser instead, with no PostScript and
no LaTeX. The Perl program stays as it is, and is still the way to make a
figure for printing.

## Files

| File | Purpose |
| --- | --- |
| `index.html`, `style.css`, `app.js` | The page |
| `library.json` | The grammars and example alignments the page offers |
| `xrate-grammar.js` | Reads the grammars xrate writes: S-expressions, parameters, and chains as rate matrices |
| `bubble-plot.js` | Draws a chain as a bubble plot, as an SVG document |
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

## Drawing a rate matrix in your own page

`xrate-grammar.js` and `bubble-plot.js` are independent of the page and of
the WebAssembly build: given the text of a grammar, they draw its chains.
Neither needs a build step or any other library.

```js
import { grammarChains } from './xrate-grammar.js';
import { alphabetOf, bubblePlotElement, bubblePlotSvg, colorSchemes } from './bubble-plot.js';

const chains = grammarChains(trainedGrammarText);   // one per (chain ...) block
element.append(bubblePlotElement(chains[0]));       // an <svg> element
const text = bubblePlotSvg(chains[0], { scheme: 'tstv' });   // the same, as a file
colorSchemes(alphabetOf(chains[0].states));         // [{ value, label }, ...] for a menu
```

A chain is a plain object — `name`, `states` (uppercase, with U read as
T), `initial`, `rates` (`rates[from * n + to]`), `rna`, and `unresolved`
for any parameter the grammar leaves undefined — so a rate matrix from
somewhere else can be plotted without going through xrate:

```js
bubblePlotSvg({ states: ['A', 'C', 'G', 'T'], initial: [0.3, 0.2, 0.2, 0.3],
                rates: [[0, 1, 4, 1], [1, 0, 1, 4], [4, 1, 0, 1], [1, 4, 1, 0]] });
```

The options are `scheme` and `order` (as in the menus above),
`probabilities: false` to draw the rate matrix alone, `legend: false` to
leave out the colour key, `gu: true` to count GU as a canonical pair,
`rna` to label nucleotides with U, `rateScale` and `probScale` to resize
the bubbles of either panel, `unit` for the size of one cell in SVG units,
and `title`. `bubblePlotData(model, options)` returns the plot as data —
where each bubble is, how big it is and what colour — for drawing it some
other way, or for testing.

The two modules are also what the page uses, so anything the page does can
be done from another application: `grammarChains` is the small function
that turns the S-expressions xrate writes into rate matrices, and takes
care of rates written as expressions over the grammar's parameters.
