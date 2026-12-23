// Drives the web page (make web) in headless Chromium: loads an example,
// runs xrate, and checks the results. Skipped if Playwright is not
// installed. Run by 'make test-web', or directly:
//   node tests/web/test-browser.mjs build/web [screenshot.png]
// The first argument may instead be the URL of a deployed site, which is then
// driven as it stands rather than served from here:
//   node tests/web/test-browser.mjs https://evoldoers.github.io/xrate/

import http from 'node:http';
import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';

const target = process.argv[2] || 'build/web';
// A URL names a site that is already being served; anything else is a directory
// to serve from here.
const live = /^https?:\/\//.test(target);
const site = live ? '' : path.resolve(target);
const screenshot = process.argv[3];

let chromium;
try {
  ({ chromium } = createRequire(import.meta.url)('playwright'));
} catch (err) {
  // Skipping is right for a developer who has not installed Playwright, and
  // wrong for a gate that is meant to hold a deployment back, since a skip
  // exits 0. Set REQUIRE_PLAYWRIGHT to turn the skip into a failure.
  const message = `Playwright is not installed (npm install playwright): ${err.message}`;
  if (process.env.REQUIRE_PLAYWRIGHT) {
    console.log(`not ok - ${message}`);
    process.exit(1);
  }
  console.log(`# skipped: ${message}`);
  process.exit(0);
}

const TYPES = { '.html': 'text/html', '.js': 'text/javascript', '.mjs': 'text/javascript', '.css': 'text/css',
                '.json': 'application/json', '.wasm': 'application/wasm' };
const server = http.createServer((request, response) => {
  const file = path.join(site, decodeURIComponent(new URL(request.url, 'http://x').pathname));
  if (!file.startsWith(site) || !fs.existsSync(file) || fs.statSync(file).isDirectory()) {
    const index = path.join(file, 'index.html');
    if (file.startsWith(site) && fs.existsSync(index)) {
      response.writeHead(200, { 'Content-Type': 'text/html' });
      response.end(fs.readFileSync(index));
      return;
    }
    response.writeHead(404);
    response.end();
    return;
  }
  response.writeHead(200, { 'Content-Type': TYPES[path.extname(file)] || 'text/plain' });
  response.end(fs.readFileSync(file));
});
let url = target.endsWith('/') ? target : `${target}/`;
if (!live) {
  await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));
  url = `http://127.0.0.1:${server.address().port}/`;
}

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

const browser = await chromium.launch();
try {
  const page = await browser.newPage({ viewport: { width: 1400, height: 900 }, deviceScaleFactor: screenshot ? 2 : 1 });
  const errors = [];
  page.on('pageerror', (err) => errors.push(err.message));
  page.on('console', (message) => { if (message.type() === 'error') errors.push(message.text()); });
  await page.goto(url);
  await page.waitForFunction(() => document.getElementById('status').textContent === 'Ready.', null, { timeout: 30000 });
  check('xrate loads in a worker', true);

  // Example: RNA structure with Pfold
  await page.selectOption('#example', { label: 'Purine riboswitch (Pfold)' });
  await page.waitForFunction(() => document.getElementById('alignment').value.startsWith('# STOCKHOLM'));
  check('example fills in the alignment and model',
        (await page.inputValue('#preset')) === 'pfold'
        && (await page.textContent('#command')) === 'xrate -p pfold alignment.stk');
  await page.click('#run');
  await page.waitForFunction(() => /Finished|error/.test(document.getElementById('status').textContent), null, { timeout: 120000 });
  check('run finishes', /Finished/.test(await page.textContent('#status')), await page.textContent('#status'));
  const output = await page.textContent('#result-view');
  check('output shows a predicted structure', /#=GC SS_cons/.test(output));
  const tabs = await page.$$eval('#result-tabs button', (buttons) => buttons.map((b) => b.textContent));
  check('result tabs', JSON.stringify(tabs) === JSON.stringify(['Output', 'Log']), JSON.stringify(tabs));
  check('no rate matrix without a grammar to plot', await page.isHidden('#plots'));

  // Training with a library grammar gives a trained grammar to download
  await page.selectOption('#example', { label: 'DNA, four mammals (conservation phylo-HMM)' });
  await page.waitForFunction(() => document.querySelector('input[name="model"][value="library"]').checked);
  await page.check('#opt-train');
  await page.click('#run');
  await page.waitForFunction(() => /Finished|error/.test(document.getElementById('status').textContent), null, { timeout: 120000 });
  const tabs2 = await page.$$eval('#result-tabs button', (buttons) => buttons.map((b) => b.textContent));
  check('training returns the trained grammar', tabs2.includes('trained.eg'), JSON.stringify(tabs2));
  await page.click('#result-tabs button:has-text("trained.eg")');
  await page.click('#use-grammar');
  check('"Use as your grammar" switches to the custom grammar',
        (await page.inputValue('#grammar')).includes('ConservationPhyloHMM')
        && (await page.textContent('#command')).startsWith('xrate -g grammar.eg -t trained.eg'));

  // The trained grammar is plotted: one bubble per rate, in a 4x4 grid,
  // and one per initial probability
  check('the trained grammar is plotted', await page.isVisible('#plots') && await page.isVisible('#plot svg'));
  const chains = await page.$$eval('#plot-chain option', (options) => options.map((o) => o.textContent));
  check('a chain can be chosen', chains.length === 10 && chains[0] === 'X1 (4 nucleotide states)',
        JSON.stringify(chains));
  const bubbles = () => page.$$eval('#plot circle title', (titles) => titles.map((t) => t.textContent));
  const first = await bubbles();
  check('the plot has a bubble for every rate and every initial probability',
        first.filter((title) => title.includes('→')).length === 12
        && first.filter((title) => title.includes('initial probability')).length === 4,
        JSON.stringify(first.slice(0, 3)));
  check('the rows and columns are labelled with the chain\'s states',
        (await page.$$eval('#plot text', (texts) => texts.map((t) => t.textContent)))
          .filter((text) => text.length === 1 && 'ACGTU'.includes(text)).length === 8 + 4);
  await page.selectOption('#plot-chain', { index: 1 });
  check('choosing another chain redraws the plot', JSON.stringify(await bubbles()) !== JSON.stringify(first));
  const download = await Promise.all([page.waitForEvent('download'), page.click('#plot-download')]);
  const saved = fs.readFileSync(await download[0].path(), 'utf8');
  check('the plot can be downloaded as an SVG file',
        download[0].suggestedFilename().endsWith('.svg') && saved.includes('<svg xmlns="http://www.w3.org/2000/svg"')
        && (saved.match(/<circle/g) || []).length >= 16, download[0].suggestedFilename());
  await page.uncheck('#opt-train');

  // Errors show the log
  await page.fill('#grammar', '(&scheme (car 5))');
  await page.click('#run');
  await page.waitForFunction(() => /Finished|error/.test(document.getElementById('status').textContent), null, { timeout: 60000 });
  check('a grammar error is reported', /error/.test(await page.textContent('#status'))
        && /car: not a pair/.test(await page.textContent('#result-view')));
  check('the rate matrix goes away with the grammar', await page.isHidden('#plots'));

  if (screenshot) {
    await page.selectOption('#example', { label: 'Purine riboswitch (Pfold)' });
    await page.waitForFunction(() => document.querySelector('input[name="model"][value="preset"]').checked);
    await page.click('#run');
    await page.waitForFunction(() => /Finished/.test(document.getElementById('status').textContent), null, { timeout: 120000 });
    await page.screenshot({ path: screenshot });
  }
  check('no errors in the page', errors.length === 0, errors.join(' | '));
} finally {
  await browser.close();
  if (!live) server.close();
}

console.log(`# ${count} checks, ${failures} failed`);
process.exit(failures ? 1 : 0);
