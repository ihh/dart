// Tests the web page's grammar library and examples (web/library.json) in
// the built site (make web), by running them with the site's own copy of
// xrate under Node.js. Run by 'make test-web', or directly:
//   node tests/web/test-site.mjs build/web

import fs from 'node:fs';
import path from 'node:path';
import { pathToFileURL } from 'node:url';

const site = path.resolve(process.argv[2] || 'build/web');
const { XrateRunner } = await import(pathToFileURL(path.join(site, 'xrate-runner.js')).href);
const runner = new XrateRunner({
  moduleUrl: pathToFileURL(path.join(site, 'xrate-web.mjs')).href,
  wasmBinary: fs.readFileSync(path.join(site, 'xrate-web.wasm')),
});
const library = JSON.parse(fs.readFileSync(path.join(site, 'library.json'), 'utf8'));

let failures = 0;
let count = 0;
function check(name, ok, detail = '') {
  count += 1;
  if (ok) {
    console.log(`ok - ${name}`);
  } else {
    failures += 1;
    console.log(`not ok - ${name}${detail ? `: ${detail}` : ''}`);
  }
}

const read = (file) => fs.readFileSync(path.join(site, file), 'utf8');
const exists = (file) => fs.existsSync(path.join(site, file));
const tail = (text) => text.split('\n').slice(-4).join(' | ');

// The page's files
for (const file of ['index.html', 'style.css', 'app.js', 'xrate-client.js', 'xrate-worker.js', 'xrate-runner.js',
                    'xrate-grammar.js', 'bubble-plot.js']) {
  check(`${file} is in the site`, exists(file));
}

// Every library grammar loads and macro-expands
for (const grammar of library.grammars) {
  const file = `grammars/${grammar.file}`;
  if (!exists(file)) {
    check(`library grammar ${grammar.file}`, false, 'file missing');
    continue;
  }
  const name = path.basename(grammar.file);
  const result = await runner.run({ args: ['-g', name, '-noa', '-x', 'expanded.eg'], files: { [name]: read(file) } });
  check(`library grammar ${grammar.file} loads`, result.exitCode === 0 && result.files['expanded.eg'],
        tail(result.stderr));
}

// Every example runs with the model and options it selects
const OPTION_ARGS = { score: ['-s'], nj: ['-nj'], obl: ['-obl'], train: ['-t', 'trained.eg'],
                      ancrec: ['-ar'], expand: ['-x', 'expanded.eg'], annotate: [] };
for (const example of library.examples) {
  const file = `examples/${example.file}`;
  if (!exists(file)) {
    check(`example ${example.title}`, false, `${file} missing`);
    continue;
  }
  const files = { 'alignment.stk': read(file) };
  const args = [];
  if (example.preset) {
    args.push('-p', example.preset);
  } else {
    const name = path.basename(example.grammar);
    if (!library.grammars.some((grammar) => grammar.file === example.grammar)) {
      check(`example ${example.title}`, false, `grammar ${example.grammar} is not in the library`);
      continue;
    }
    files[name] = read(`grammars/${example.grammar}`);
    args.push('-g', name);
  }
  for (const [option, on] of Object.entries(example.options || {})) {
    if (on) args.push(...OPTION_ARGS[option]);
  }
  args.push('alignment.stk');
  const result = await runner.run({ args, files });
  check(`example ${example.title} runs`, result.exitCode === 0 && /^# STOCKHOLM/.test(result.stdout),
        tail(result.stderr));
}

console.log(`# ${count} checks, ${failures} failed`);
process.exit(failures ? 1 : 0);
