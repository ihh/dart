// Tests web/xrate-runner.js (the JavaScript interface to the WebAssembly
// build) under Node.js. Run by 'make test-wasm', or directly:
//   node tests/web/test-runner.mjs [bin/xrate-web.mjs]

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { XrateRunner } from '../../web/xrate-runner.js';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');
const modulePath = path.resolve(process.argv[2] || path.join(root, 'bin/xrate-web.mjs'));
const runner = new XrateRunner({
  moduleUrl: pathToFileURL(modulePath).href,
  wasmBinary: fs.readFileSync(modulePath.replace(/\.mjs$/, '.wasm')),
});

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

const read = (file) => fs.readFileSync(path.join(root, file), 'utf8');
const alignment = read('tests/data/tree.stk');

// Annotation and training with a preset; output files come back
const streamed = [];
const train = await runner.run({
  args: ['-p', 'rev', '-t', 'trained.eg', 'alignment.stk'],
  files: { 'alignment.stk': alignment },
  onStderr: (line) => streamed.push(line),
});
check('training exits with status 0', train.exitCode === 0, `exit ${train.exitCode}: ${train.stderr}`);
check('annotated alignment on stdout', /^# STOCKHOLM 1.0/m.test(train.stdout) && /^\/\/$/m.test(train.stdout));
check('trained grammar returned', typeof train.files['trained.eg'] === 'string'
      && train.files['trained.eg'].includes('(grammar'));
check('input files are not returned', !('alignment.stk' in train.files));
check('stderr is streamed', streamed.length > 0 && `${streamed.join('\n')}\n` === train.stderr);

// Same result as the native-style command-line build, run after run
const again = await runner.run({
  args: ['-p', 'rev', '-t', 'trained.eg', 'alignment.stk'],
  files: { 'alignment.stk': alignment },
});
// Two runs a second apart write different (unix-time N) stamps into
// training-info, which made this check fail about once in 25 runs. Mask it,
// the same way tests/tools/OutputCompare.pm does for the other suites.
const unstamp = (text) => text.replace(/\(unix-time [0-9]+\)/g, '(unix-time *)');
const firstDiff = (a, b) => {
  if (a === b) return '';
  const n = Math.min(a.length, b.length);
  let i = 0;
  while (i < n && a[i] === b[i]) ++i;
  return `at offset ${i} of ${a.length}/${b.length}:\n`
    + `  first run: ${JSON.stringify(a.slice(i, i + 120))}\n`
    + `  again:     ${JSON.stringify(b.slice(i, i + 120))}\n`;
};
const trained = unstamp(train.files['trained.eg']);
const trainedAgain = unstamp(again.files['trained.eg']);
check('runs are independent and repeatable',
      again.stdout === train.stdout && trainedAgain === trained,
      firstDiff(train.stdout, again.stdout) + firstDiff(trained, trainedAgain));

// A grammar from a file, in a subdirectory, that loads the Scheme standard library
const ny = await runner.run({
  args: ['-g', 'grammars/nielsen-yang.eg', '-s', 'codon.stk'],
  files: { 'grammars/nielsen-yang.eg': read('grammars/nielsen-yang.eg'), 'codon.stk': read('tests/data/codon.stk') },
});
check('grammar using xrate-stdlib.scm', ny.exitCode === 0 && /^#=GF SC_sum_Nielsen-Yang -227\.0\d* bits$/m.test(ny.stdout),
      ny.stdout + ny.stderr.slice(-300));

// Alignment on standard input
const fromFile = await runner.run({ args: ['-p', 'rev', 'alignment.stk'], files: { 'alignment.stk': alignment } });
const piped = await runner.run({ args: ['-p', 'rev'], stdin: alignment });
check('alignment on stdin', piped.exitCode === 0 && piped.stdout === fromFile.stdout, piped.stderr.slice(-300));

// Errors give a status, not an exception
const missing = await runner.run({ args: ['-g', 'missing.eg', 'alignment.stk'], files: { 'alignment.stk': alignment } });
check('missing grammar gives exit status 1', missing.exitCode === 1 && /not found/.test(missing.stderr));
const scheme = await runner.run({ args: ['-g', 'bad.eg', '-noa', '-x', 'expanded.eg'], files: { 'bad.eg': '(&scheme (car 5))' } });
check('Scheme error gives exit status 1', scheme.exitCode === 1 && /car: not a pair/.test(scheme.stderr), scheme.stderr.slice(-300));

// Bad file names are refused
let refused = false;
try { await runner.run({ files: { '../x': '' } }); } catch { refused = true; }
check('input file names may not leave the working directory', refused);

console.log(`# ${count} checks, ${failures} failed`);
process.exit(failures ? 1 : 0);
