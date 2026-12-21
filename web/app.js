// The xrate web page (index.html). xrate itself runs in a Web Worker
// (xrate-client.js → xrate-worker.js → xrate-runner.js).

import { XrateClient } from './xrate-client.js';
import { grammarChains } from './xrate-grammar.js';
import { alphabetOf, alphabetTitle, bubblePlotElement, bubblePlotSvg, colorSchemes, plottedStates, stateOrders } from './bubble-plot.js';

const $ = (id) => document.getElementById(id);
const ALIGNMENT_FILE = 'alignment.stk';
const CUSTOM_GRAMMAR_FILE = 'grammar.eg';
const HIGHLIGHT_LIMIT = 2_000_000;  // characters; larger results are shown plain

const xrate = new XrateClient();
let library = { grammars: [], examples: [] };
const grammarCache = new Map();
let results = [];      // [{ label, name, text, kind }]
let selected = 0;
let chains = [];       // the Markov chains of the grammar the run trained
let chainSource = '';  // the file they came from

// ---------------------------------------------------------------------------
// Setup

init();

async function init() {
  restoreDrafts();
  wireInputs();
  updateCommand();
  setStatus('Loading xrate…');
  const loadLibrary = fetch('library.json')
    .then((response) => (response.ok ? response.json() : Promise.reject(new Error(response.statusText))))
    .then((json) => { library = json; fillLibrary(); })
    .catch((err) => console.warn('No grammar library:', err));
  try {
    await xrate.init();
    setStatus('Ready.');
  } catch (err) {
    setStatus(`Could not load xrate: ${err.message}`, 'error');
  }
  await loadLibrary;
}

function wireInputs() {
  $('job').addEventListener('input', updateCommand);
  $('job').addEventListener('change', updateCommand);
  $('job').addEventListener('submit', (event) => { event.preventDefault(); run(); });
  $('stop').addEventListener('click', () => xrate.cancel());

  for (const radio of document.querySelectorAll('input[name="model"]')) {
    radio.addEventListener('change', showModel);
  }
  showModel();

  $('example').addEventListener('change', loadExample);
  $('alignment-file').addEventListener('change', (event) => readFileInto(event, $('alignment')));
  $('grammar-file').addEventListener('change', (event) => readFileInto(event, $('grammar')));
  $('library').addEventListener('change', describeLibraryGrammar);
  $('edit-library').addEventListener('click', editLibraryGrammar);

  $('plot-chain').addEventListener('change', () => { fillSchemes(); drawPlot(); });
  $('plot-scheme').addEventListener('change', drawPlot);
  $('plot-order').addEventListener('change', drawPlot);
  $('plot-download').addEventListener('click', downloadPlot);

  $('download').addEventListener('click', downloadResult);
  $('copy').addEventListener('click', () => navigator.clipboard.writeText(results[selected].text));
  $('use-grammar').addEventListener('click', () => {
    $('grammar').value = results[selected].text;
    setModel('custom');
  });
  $('use-alignment').addEventListener('click', () => {
    $('alignment').value = results[selected].text;
    updateCommand();
  });
}

function fillLibrary() {
  const select = $('library');
  select.replaceChildren();
  const groups = new Map();
  for (const grammar of library.grammars) {
    const group = grammar.group || 'Grammars';
    if (!groups.has(group)) {
      const optgroup = document.createElement('optgroup');
      optgroup.label = group;
      groups.set(group, optgroup);
      select.append(optgroup);
    }
    groups.get(group).append(new Option(`${grammar.title} (${grammar.file})`, grammar.file));
  }
  describeLibraryGrammar();
  library.examples.forEach((example, index) => {
    const option = new Option(example.title, String(index));
    option.title = example.description || '';
    $('example').append(option);
  });
  updateCommand();
}

function showModel() {
  const model = currentModel();
  for (const panel of document.querySelectorAll('[data-model]')) {
    panel.hidden = panel.dataset.model !== model;
  }
  updateCommand();
}

function setModel(model) {
  document.querySelector(`input[name="model"][value="${model}"]`).checked = true;
  showModel();
}

function currentModel() {
  return document.querySelector('input[name="model"]:checked').value;
}

function libraryEntry(file) {
  return library.grammars.find((grammar) => grammar.file === file);
}

function describeLibraryGrammar() {
  const entry = libraryEntry($('library').value);
  $('library-description').textContent = entry ? entry.description || '' : '';
  updateCommand();
}

async function editLibraryGrammar() {
  const file = $('library').value;
  if (!file) return;
  try {
    $('grammar').value = await fetchGrammar(file);
    setModel('custom');
  } catch (err) {
    setStatus(err.message, 'error');
  }
}

async function loadExample() {
  const example = library.examples[$('example').value];
  if (!example) return;
  try {
    $('alignment').value = await fetchText(`examples/${example.file}`);
    if (example.preset) {
      $('preset').value = example.preset;
      setModel('preset');
    } else if (example.grammar) {
      $('library').value = example.grammar;
      describeLibraryGrammar();
      setModel('library');
    }
    if (example.options) {
      for (const [id, value] of Object.entries(example.options)) {
        const input = $(`opt-${id}`);
        if (input) input.checked = value;
      }
    }
    updateCommand();
  } catch (err) {
    setStatus(err.message, 'error');
  }
}

function readFileInto(event, textarea) {
  const [file] = event.target.files;
  if (!file) return;
  file.text().then((text) => {
    textarea.value = text;
    updateCommand();
  });
  event.target.value = '';
}

async function fetchText(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`Could not load ${url}: ${response.status} ${response.statusText}`);
  return response.text();
}

async function fetchGrammar(file) {
  if (!grammarCache.has(file)) grammarCache.set(file, await fetchText(`grammars/${file}`));
  return grammarCache.get(file);
}

// ---------------------------------------------------------------------------
// The command line

// Returns { args, grammarFile }: the arguments for xrate, and the name the
// grammar file (if any) is given in xrate's working directory.
function buildArgs() {
  const args = [];
  let grammarFile = null;
  const model = currentModel();
  if (model === 'preset') {
    args.push('-p', $('preset').value);
  } else {
    grammarFile = model === 'library' ? baseName($('library').value || 'grammar.eg') : CUSTOM_GRAMMAR_FILE;
    args.push('-g', grammarFile);
  }
  if ($('opt-nj').checked) args.push('-nj');
  if ($('opt-obl').checked) args.push('-obl');
  if ($('opt-train').checked) args.push('-t', 'trained.eg');
  if ($('opt-expand').checked) args.push('-x', 'expanded.eg');
  if ($('opt-score').checked) args.push('-s');
  if ($('opt-ancrec').checked) args.push('-ar');
  if (!$('opt-annotate').checked) args.push('-noa');
  args.push(...splitArgs($('extra').value));
  if ($('alignment').value.trim()) args.push(ALIGNMENT_FILE);
  return { args, grammarFile };
}

function updateCommand() {
  $('command').textContent = ['xrate', ...buildArgs().args].map(shellQuote).join(' ');
}

// Splits a string into words as a shell would, for simple quoting.
function splitArgs(text) {
  const words = [];
  const pattern = /"((?:[^"\\]|\\.)*)"|'([^']*)'|(\S+)/g;
  for (const match of text.matchAll(pattern)) {
    if (match[1] !== undefined) words.push(match[1].replace(/\\(.)/g, '$1'));
    else if (match[2] !== undefined) words.push(match[2]);
    else words.push(match[3]);
  }
  return words;
}

function shellQuote(word) {
  return /^[\w@%+=:,./-]+$/.test(word) ? word : `'${word.replace(/'/g, "'\\''")}'`;
}

function baseName(path) {
  return path.slice(path.lastIndexOf('/') + 1);
}

// ---------------------------------------------------------------------------
// Running

async function run() {
  setStatus('Starting…');
  $('run').disabled = true;
  const { args, grammarFile } = buildArgs();
  const files = {};
  const alignment = $('alignment').value;
  if (alignment.trim()) files[ALIGNMENT_FILE] = alignment;
  try {
    if (currentModel() === 'library') files[grammarFile] = await fetchGrammar($('library').value);
    if (currentModel() === 'custom') files[grammarFile] = $('grammar').value;
  } catch (err) {
    setStatus(err.message, 'error');
    $('run').disabled = false;
    return;
  }
  saveDrafts();

  const log = [];
  $('stop').hidden = false;
  const started = performance.now();
  const timer = setInterval(() => setStatus(`Running… ${seconds(performance.now() - started)}`), 250);
  setStatus('Running…');
  showResults([{ label: 'Log', name: 'xrate.log', text: '', kind: 'log' }]);
  try {
    const result = await xrate.run({
      args,
      files,
      onStderr: (line) => {
        log.push(line);
        if (results.length === 1) appendLog(line);
      },
    });
    const tabs = [];
    if (result.stdout) tabs.push({ label: 'Output', name: 'xrate-output.stk', text: result.stdout, kind: 'stockholm' });
    for (const [name, content] of Object.entries(result.files)) {
      const text = typeof content === 'string' ? content : `(${content.length} bytes of binary data)`;
      tabs.push({ label: name, name, text, kind: kindOf(name, text) });
    }
    tabs.push({ label: 'Log', name: 'xrate.log', text: result.stderr, kind: 'log', failed: result.exitCode !== 0 });
    showResults(tabs, result.exitCode === 0 ? 0 : tabs.length - 1);
    if (result.exitCode === 0) {
      setStatus(`Finished in ${seconds(result.elapsedMs)}.`, 'ok');
    } else {
      setStatus(`xrate stopped with an error (exit status ${result.exitCode}); see the log.`, 'error');
    }
  } catch (err) {
    if (err.name === 'AbortError') {
      setStatus('Stopped.');
      showResults([{ label: 'Log', name: 'xrate.log', text: `${log.join('\n')}\n[stopped]\n`, kind: 'log' }]);
    } else {
      setStatus(err.message, 'error');
    }
  } finally {
    clearInterval(timer);
    $('run').disabled = false;
    $('stop').hidden = true;
  }
}

function kindOf(name, text) {
  if (/\.(eg|scm)$/.test(name) || /^\s*[;(]/.test(text)) return 'sexpr';
  if (/^# STOCKHOLM/.test(text)) return 'stockholm';
  return 'text';
}

function seconds(ms) {
  return ms < 10_000 ? `${(ms / 1000).toFixed(1)} s` : `${Math.round(ms / 1000)} s`;
}

function setStatus(text, kind = '') {
  $('status').textContent = text;
  $('status').className = kind;
}

// ---------------------------------------------------------------------------
// Results

function showResults(tabs, index = 0) {
  results = tabs;
  const bar = $('result-tabs');
  bar.replaceChildren();
  tabs.forEach((tab, i) => {
    const button = document.createElement('button');
    button.type = 'button';
    button.role = 'tab';
    button.textContent = tab.label;
    if (tab.failed) button.classList.add('failed');
    button.addEventListener('click', () => selectResult(i));
    bar.append(button);
  });
  selectResult(index);
  showPlots(tabs);
}

function selectResult(index) {
  selected = index;
  const tab = results[index];
  [...$('result-tabs').children].forEach((button, i) => button.setAttribute('aria-selected', String(i === index)));
  $('result-actions').hidden = false;
  $('use-grammar').hidden = tab.kind !== 'sexpr';
  $('use-alignment').hidden = tab.kind !== 'stockholm';
  const view = $('result-view');
  view.classList.toggle('empty', false);
  view.innerHTML = highlight(tab);
  view.scrollTop = 0;
}

function appendLog(line) {
  results[0].text += `${line}\n`;
  const view = $('result-view');
  view.insertAdjacentHTML('beforeend', `${highlightLogLine(line)}\n`);
  view.scrollTop = view.scrollHeight;
}

function downloadResult() {
  const tab = results[selected];
  download(new Blob([tab.text], { type: 'text/plain' }), tab.name);
}

function download(blob, name) {
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a');
  link.href = url;
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

// ---------------------------------------------------------------------------
// Bubble plots of the rate matrices a run trained
//
// A trained (or macro-expanded) grammar holds one Markov chain per
// substitution model; each is drawn as a grid of bubbles whose areas are
// the substitution rates. The panel stays hidden when a run produces no
// grammar to plot.

function showPlots(tabs) {
  chains = [];
  chainSource = '';
  const grammars = tabs.filter((tab) => tab.kind === 'sexpr' && tab.text);
  // the file 'xrate -t' wrote, if the run asked for one, else any grammar
  const trained = buildArgs().args;
  const wanted = trained[trained.indexOf('-t') + 1];
  for (const tab of [...grammars].sort((a, b) => (b.name === wanted) - (a.name === wanted))) {
    let found = [];
    try {
      found = grammarChains(tab.text).filter((chain) => chain.states.length > 1);
    } catch {
      continue;  // not a grammar we can read
    }
    if (found.length) {
      chains = found;
      chainSource = tab.name;
      break;
    }
  }
  $('plots').hidden = chains.length === 0;
  if (!chains.length) {
    $('plot').replaceChildren();
    return;
  }
  const select = $('plot-chain');
  select.replaceChildren();
  chains.forEach((chain, index) => {
    select.append(new Option(chainTitle(chain, index), String(index)));
  });
  $('plot-chain-label').hidden = chains.length < 2;
  fillSchemes();
  drawPlot();
}

function chainTitle(chain, index) {
  const alphabet = alphabetOf(chain.states);
  const name = chain.name || `chain ${index + 1}`;
  return `${name} (${chain.states.length} ${alphabetTitle(alphabet)} states)`;
}

function currentChain() {
  return chains[Number($('plot-chain').value) || 0];
}

function fillSchemes() {
  const alphabet = alphabetOf(currentChain().states);
  fillSelect($('plot-scheme'), colorSchemes(alphabet));
  $('plot-scheme-label').hidden = $('plot-scheme').options.length < 2;
  fillSelect($('plot-order'), stateOrders(alphabet));
  $('plot-order-label').hidden = $('plot-order').options.length < 2;
}

function fillSelect(select, options) {
  select.replaceChildren();
  for (const option of options) select.append(new Option(option.label, option.value));
}

function plotOptions() {
  return { scheme: $('plot-scheme').value, order: $('plot-order').value };
}

function drawPlot() {
  const chain = currentChain();
  $('plot').replaceChildren(bubblePlotElement(chain, plotOptions()));
  const notes = ['Bubble area is proportional to the rate, or to the probability in the lower panel;'
                 + ' point at a bubble for its value.'];
  if (plottedStates(chain.states).length < chain.states.length) notes.push('Stop codons are not shown.');
  if (chain.unresolved.length) {
    notes.push(`Rates using ${chain.unresolved.slice(0, 3).join(', ')} are plotted as zero:`
               + ' the grammar does not give those parameters a value.');
  }
  notes.push(chains.length < 2 && chain.name ? `Chain ${chain.name}, from ${chainSource}.` : `From ${chainSource}.`);
  $('plot-note').textContent = notes.join(' ');
}

function downloadPlot() {
  const chain = currentChain();
  const svg = bubblePlotSvg(chain, plotOptions());
  const name = `${baseName(chainSource).replace(/\.\w+$/, '')}-${chain.name || 'chain'}`.replace(/\s+/g, '-');
  download(new Blob([svg], { type: 'image/svg+xml' }), `${name}.svg`);
}

// ---------------------------------------------------------------------------
// Highlighting

function escapeHtml(text) {
  return text.replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
}

function span(cls, text) {
  return `<span class="${cls}">${escapeHtml(text)}</span>`;
}

function highlight(tab) {
  if (tab.text.length > HIGHLIGHT_LIMIT) return escapeHtml(tab.text);
  switch (tab.kind) {
    case 'stockholm': return tab.text.split('\n').map(highlightStockholmLine).join('\n');
    case 'sexpr': return highlightSexpr(tab.text);
    case 'log': return tab.text.split('\n').map(highlightLogLine).join('\n');
    default: return escapeHtml(tab.text);
  }
}

function highlightStockholmLine(line) {
  if (/^# STOCKHOLM/.test(line)) return span('sto-header', line);
  if (line === '//') return span('sto-end', line);
  let match = /^(#=GF\s+NH\s+)(.*)$/.exec(line);
  if (match) return span('sto-gf', match[1]) + span('sto-tree', match[2]);
  match = /^(#=G[CR]\s+(?:\S+\s+)?\S+\s+)(.*)$/.exec(line);
  if (match && line.startsWith('#=GC')) return span('sto-gc', match[1]) + escapeHtml(match[2]);
  if (match) return span('sto-gr', match[1]) + escapeHtml(match[2]);
  if (/^#=G[FS]/.test(line)) return span('sto-gf', line);
  if (line.startsWith('#') || !line.trim()) return escapeHtml(line);
  match = /^(\S+)(\s+)(\S+)(.*)$/.exec(line);
  if (!match) return escapeHtml(line);
  return span('sto-name', match[1]) + match[2] + colorResidues(match[3]) + escapeHtml(match[4]);
}

const RESIDUE_CLASS = { a: 'nt-a', c: 'nt-c', g: 'nt-g', t: 'nt-t', u: 'nt-t', '-': 'nt-gap', '.': 'nt-gap', _: 'nt-gap' };

function colorResidues(seq) {
  let html = '';
  let start = 0;
  for (let i = 1; i <= seq.length; i++) {
    const cls = RESIDUE_CLASS[seq[start].toLowerCase()];
    if (i === seq.length || RESIDUE_CLASS[seq[i].toLowerCase()] !== cls) {
      const run = seq.slice(start, i);
      html += cls ? span(cls, run) : escapeHtml(run);
      start = i;
    }
  }
  return html;
}

function highlightSexpr(text) {
  const pattern = /(;[^\n]*)|("(?:[^"\\]|\\.)*")|(\(\s*)([^\s()";]+)|(-?\b\d+(?:\.\d*)?(?:e[-+]?\d+)?\b)/gi;
  let html = '';
  let last = 0;
  for (const match of text.matchAll(pattern)) {
    html += escapeHtml(text.slice(last, match.index));
    if (match[1]) html += span('sx-comment', match[1]);
    else if (match[2]) html += span('sx-string', match[2]);
    else if (match[3]) html += escapeHtml(match[3]) + span('sx-keyword', match[4]);
    else html += span('sx-number', match[5]);
    last = match.index + match[0].length;
  }
  return html + escapeHtml(text.slice(last));
}

function highlightLogLine(line) {
  if (/error|exception|crashed/i.test(line)) return span('log-error', line);
  if (/warning/i.test(line)) return span('log-warning', line);
  return escapeHtml(line);
}

// ---------------------------------------------------------------------------
// Drafts are kept in the browser between visits

function saveDrafts() {
  try {
    localStorage.setItem('xrate.alignment', $('alignment').value);
    localStorage.setItem('xrate.grammar', $('grammar').value);
  } catch {
    // storage full or disabled
  }
}

function restoreDrafts() {
  try {
    $('alignment').value = localStorage.getItem('xrate.alignment') || '';
    $('grammar').value = localStorage.getItem('xrate.grammar') || '';
  } catch {
    // storage disabled
  }
}
