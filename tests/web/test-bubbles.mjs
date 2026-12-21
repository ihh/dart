// Tests the bubble plot of a rate matrix (web/bubble-plot.js) and the
// reader for the grammars xrate writes (web/xrate-grammar.js): the states
// and rates read from a grammar, where the bubbles go, how big they are,
// and what colour. Run directly, or against a built site:
//   node tests/web/test-bubbles.mjs [web]
//
// The colours and positions here are those of perl/Bubbles.pm; the
// bubble plots of real trained grammars are compared with that program's
// own output in the way web/README.md describes.

import path from 'node:path';
import { pathToFileURL } from 'node:url';

const dir = path.resolve(process.argv[2] || 'web');
const module = (file) => import(pathToFileURL(path.join(dir, file)).href);
const { parseSexpr, grammarParameters, grammarChains } = await module('xrate-grammar.js');
const { alphabetOf, bubblePlotData, bubblePlotSvg, colorSchemes, plottedStates, stateOrders } =
  await module('bubble-plot.js');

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

const same = (name, found, wanted) =>
  check(name, JSON.stringify(found) === JSON.stringify(wanted), `${JSON.stringify(found)} is not ${JSON.stringify(wanted)}`);

const close = (name, found, wanted, tolerance = 1e-9) =>
  check(name, Math.abs(found - wanted) <= tolerance * Math.max(1, Math.abs(wanted)), `${found} is not ${wanted}`);

// ---------------------------------------------------------------------------
// Reading grammars

same('S-expressions: lists, atoms and comments',
     parseSexpr('(a (b c) ; comment\n "d e")'), [['a', ['b', 'c'], '"d e"']]);
check('S-expressions: unbalanced parentheses are an error',
      (() => { try { parseSexpr('(a'); return false; } catch { return true; } })());

const PARAMETRIC = `
 (grammar
  (name test)
  (pgroup ((p 0.5) (q 0.25)))
  (rate (k 4))
  (pseudocounts (p 1e-9))
  (chain
   (update-policy parametric)
   (term (X))
   (initial (state (a)) (prob p))
   (initial (state (c)) (prob q))
   (initial (state (g)) (prob (p + q)))
   (initial (state (t)) (prob 0.1))
   (mutate (from (a)) (to (c)) (rate p * k))
   (mutate (from (c)) (to (a)) (rate (const k) / p))
   (mutate (from (a)) (to (g)) (rate (p ^ 2)))
   (mutate (from (g)) (to (t)) (rate p q k))
   (mutate (from (t)) (to (g)) (rate missing))
   (mutate (from (a)) (to (a)) (rate 99))
  ))`;

same('parameters come from pgroup and rate blocks, not from pseudocounts',
     grammarParameters(PARAMETRIC), { p: 0.5, q: 0.25, k: 4 });

const [parametric] = grammarChains(PARAMETRIC);
same('a chain lists its states and terminals', [parametric.name, parametric.states], ['X', ['A', 'C', 'G', 'T']]);
same('initial probabilities are evaluated', parametric.initial, [0.5, 0.25, 0.75, 0.1]);
const rate = (from, to) => parametric.rates[parametric.states.indexOf(from) * 4 + parametric.states.indexOf(to)];
close('a rate is a product of parameters', rate('A', 'C'), 2);
close('(const x) is the value of x, and / divides by what follows it', rate('C', 'A'), 8);
close('(x ^ n) raises x to the power n', rate('A', 'G'), 0.25);
close('terms written side by side are multiplied', rate('G', 'T'), 0.5);
check('a rate on the diagonal is ignored', rate('A', 'A') === 0);
same('parameters the grammar does not define are reported', parametric.unresolved, ['missing']);

const RNA_CHAIN = `(grammar (chain (terminal (L R))
  (initial (state (a u)) (prob 0.5)) (initial (state (g c)) (prob 0.5))
  (mutate (from (a u)) (to (g c)) (rate 0.25))))`;
const [rna] = grammarChains(RNA_CHAIN);
same('states of several tokens are joined, and U is read as T', [rna.states, rna.rna], [['AT', 'GC'], true]);
check('a chain with (terminal ...) is read like one with (term ...)', rna.name === 'L R');

// ---------------------------------------------------------------------------
// Alphabets

const nucleotides = [...'ACGT'];
const dinucleotides = nucleotides.flatMap((a) => nucleotides.map((b) => a + b));
const codons = nucleotides.flatMap((a) => nucleotides.flatMap((b) => nucleotides.map((c) => a + b + c)));
const stops = ['TAA', 'TAG', 'TGA'];
const sense = codons.filter((codon) => !stops.includes(codon));
const aminoAcids = [...'ACDEFGHIKLMNPQRSTVWY'];

check('4 nucleotides are a nucleotide alphabet', alphabetOf(nucleotides) === 'nucleotide');
check('16 dinucleotides are a dinucleotide alphabet', alphabetOf(dinucleotides) === 'dinucleotide');
check('61 sense codons are a codon alphabet', alphabetOf(sense) === 'codon');
check('64 codons are a codon alphabet too', alphabetOf(codons) === 'codon');
check('20 amino acids are an amino acid alphabet, not nucleotides', alphabetOf(aminoAcids) === 'amino');
check('anything else is plotted without a scheme', alphabetOf(['A0', 'A1', 'C0', 'C1']) === 'other');
same('stop codons are not plotted', plottedStates(codons).length, 61);
same('the colour schemes of each alphabet',
     [nucleotides, dinucleotides, sense, aminoAcids].map((states) => colorSchemes(alphabetOf(states)).length),
     [1, 3, 6, 1]);
same('only codons have more than one ordering',
     [nucleotides, dinucleotides, sense, aminoAcids].map((states) => stateOrders(alphabetOf(states)).length),
     [1, 1, 5, 1]);

// ---------------------------------------------------------------------------
// Where the bubbles go, and how big they are

// A chain over A, C, G, T whose rates are all different
const rates = [0, 4, 2, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0];
const chain = { name: 'X', states: nucleotides, initial: [0.4, 0.3, 0.2, 0.1], rates };
const plot = bubblePlotData(chain, { unit: 10 });
const bubble = (from, to) => plot.rateBubbles.find((b) => b.from === from && b.to === to);

check('one bubble per rate, the diagonal left out', plot.rateBubbles.length === 12);
same('a bubble is in the row of its "from" state and the column of its "to" state',
     [bubble('A', 'C').row, bubble('A', 'C').col, bubble('G', 'A').row, bubble('G', 'A').col], [1, 2, 3, 1]);
same('the row and column of a bubble give its position', [bubble('A', 'C').cx, bubble('A', 'C').cy], [20, 10]);
close('bubble area is proportional to the rate',
      (bubble('A', 'C').r / bubble('A', 'T').r) ** 2, 4);
close('so is the area of an initial probability bubble',
      (plot.probBubbles.find((b) => b.state === 'A').r / plot.probBubbles.find((b) => b.state === 'C').r) ** 2, 4 / 3);
close('the largest bubble fills its cell', bubble('A', 'C').r, 0.45 * 10);
check('the probability panel is below the matrix, in the same columns',
      plot.probBubbles.every((b) => b.cy > (plot.n + 1) * 10)
      && plot.probBubbles.find((b) => b.state === 'C').cx === bubble('A', 'C').cx);
check('bubbles are drawn largest first, so small ones stay visible',
      plot.rateBubbles.every((b, i) => i === 0 || plot.rateBubbles[i - 1].value >= b.value));
check('the reference bubble is a round number no bigger than the largest rate',
      plot.reference.value === 2 && plot.reference.r < bubble('A', 'C').r);
close('a scale factor resizes the bubbles',
      bubblePlotData(chain, { unit: 10, rateScale: 2 }).rateBubbles[0].r, 2 * bubble('A', 'C').r);
check('rates of zero are not drawn',
      bubblePlotData({ states: nucleotides, rates: rates.map((r, i) => (i === 1 ? 0 : r)), initial: [1, 0, 0, 0] })
        .rateBubbles.length === 11);
check('without the initial distribution, only the matrix is drawn',
      bubblePlotData(chain, { probabilities: false }).probBubbles.length === 0);

// Labels: every state is named beside its row, and the axes are named
const rowLabels = plot.labels.filter((l) => l.anchor === 'end' && l.text !== 'prob.' && l.text !== 'from');
same('each row is labelled with its state', rowLabels.map((l) => l.text), nucleotides);
check('the axes are named', plot.labels.some((l) => l.text === 'from') && plot.labels.some((l) => l.text === 'to'));
check('an RNA chain is labelled with U',
      bubblePlotData({ states: nucleotides, rates, initial: [1, 0, 0, 0], rna: true })
        .labels.some((l) => l.text === 'U'));

// ---------------------------------------------------------------------------
// Colours
//
// The expected colours are those of Bubbles.pm, scheme by scheme.

function colorOf(states, options, from, to) {
  const n = states.length;
  const all = new Array(n * n).fill(1);
  const data = bubblePlotData({ states, rates: all, initial: all.slice(0, n) }, options);
  return data.rateBubbles.find((b) => b.from === from && b.to === to).color;
}

const nuc = (from, to) => colorOf(nucleotides, {}, from, to);
check('nucleotides: a transition is green and a transversion black',
      nuc('A', 'G') === '#00ff00' && nuc('C', 'T') === '#00ff00' && nuc('A', 'C') === '#000000');

const din = (scheme, from, to, options = {}) => colorOf(dinucleotides, { scheme, ...options }, from, to);
check('dinucleotides by number of differences: one red, two green',
      din('ndiff', 'AA', 'AC') === '#ff0000' && din('ndiff', 'AA', 'CC') === '#00ff00');
check('dinucleotides by pairing: kept red, broken yellow, made blue, neither black',
      din('pairing', 'AT', 'CG') === '#ff0000' && din('pairing', 'AT', 'AA') === '#ffff00'
      && din('pairing', 'AA', 'AT') === '#0000ff' && din('pairing', 'AA', 'AC') === '#000000');
check('dinucleotides: GU counts as a pair only when asked',
      din('pairing', 'GT', 'AT') === '#0000ff' && din('pairing', 'GT', 'AT', { gu: true }) === '#ff0000');
same('dinucleotides by transition and transversion count',
     ['AG', 'AC', 'GG', 'GC', 'CC'].map((to) => din('tstv', 'AA', to)),
     ['#f00000', '#ffb9b9', '#00990c', '#36ca3e', '#68fb70']);

const cod = (scheme, from, to) => colorOf(sense, { scheme }, from, to);
check('codons by number of differences: one red, two green, three blue',
      cod('ndiff', 'AAA', 'AAC') === '#ff0000' && cod('ndiff', 'AAA', 'ACC') === '#00ff00'
      && cod('ndiff', 'AAA', 'CCC') === '#0000ff');
check('codons by synonymy: synonymous yellow, nonsynonymous purple',
      cod('synonymous', 'AAA', 'AAG') === '#ffff00' && cod('synonymous', 'AAA', 'AAC') === '#ff00ff');
same('codons by synonymy and number of differences',
     [cod('synonymous-ndiff', 'AAA', 'AAG'), cod('synonymous-ndiff', 'TTA', 'CTG'),
      cod('synonymous-ndiff', 'AAA', 'AAC'), cod('synonymous-ndiff', 'AAA', 'CCA')],
     ['#ff0000', '#0000ff', '#00ff00', '#ffff00']);
same('codons by transition and transversion count',
     ['AAG', 'AAC', 'AGG', 'AGC', 'ACC', 'GGG', 'GGC', 'GCC', 'CCC'].map((to) => cod('tstv', 'AAA', to)),
     ['#f00000', '#ffb9b9', '#00990c', '#36ca3e', '#68fb70', '#000080', '#4848aa', '#8f8fd4', '#d7d7ff']);
same('codons by transition and transversion count, the alternative colours',
     ['AAG', 'AAC', 'GGG', 'CCC'].map((to) => cod('tstv-alt', 'AAA', to)),
     ['#d9d9ff', '#ffd9d9', '#0000ab', '#ab0000']);
same('codons by which positions differ',
     ['CAA', 'ACA', 'AAC', 'CCA', 'CAC', 'ACC', 'CCC'].map((to) => cod('ndiff-position', 'AAA', to)),
     ['#ff6666', '#ffcccc', '#cc0000', '#ccffcc', '#009900', '#00e600', '#ccccff']);

const amino = (from, to) => colorOf(aminoAcids, {}, from, to);
check('amino acids by group: aromatic red, hydrophobic green, hydrophilic blue, between groups grey',
      amino('F', 'W') === '#ff0000' && amino('A', 'C') === '#00ff00'
      && amino('D', 'E') === '#0000ff' && amino('A', 'D') === '#808080');

// Initial probabilities have colours of their own
const initialColor = (states, state, options = {}) => {
  const n = states.length;
  const data = bubblePlotData({ states, rates: new Array(n * n).fill(1), initial: new Array(n).fill(1) }, options);
  return data.probBubbles.find((b) => b.state === state).color;
};
check('initial probabilities: nucleotides black, paired dinucleotides green, codons blue, amino acids by group',
      initialColor(nucleotides, 'A') === '#000000' && initialColor(dinucleotides, 'AT') === '#00ff00'
      && initialColor(dinucleotides, 'AA') === '#000000' && initialColor(sense, 'AAA') === '#0000ff'
      && initialColor(aminoAcids, 'F') === '#ff0000' && initialColor(aminoAcids, 'D') === '#0000ff');

// ---------------------------------------------------------------------------
// Orderings of the codon alphabet

const codonPlot = (order) => bubblePlotData({ states: sense, rates: new Array(61 * 61).fill(1),
                                              initial: new Array(61).fill(1) }, { order });
const positionOf = (plotted, state) => plotted.rateBubbles.find((b) => b.from === state).row;
same('codons are in alphabetical order by default',
     [positionOf(codonPlot(), 'AAA'), positionOf(codonPlot(), 'TTT')], [1, 61]);
same('the genetic ordering puts AAA at position 40, as Bubbles.pm does',
     [positionOf(codonPlot('genetic'), 'AAA'), positionOf(codonPlot('genetic'), 'TTT')], [40, 1]);
same('the amino acid ordering puts AAA at position 36', [positionOf(codonPlot('amino-acid'), 'AAA')], [36]);
check('the amino acid and biochemical orderings draw a grid of blocks',
      codonPlot('amino-acid').lines.filter((l) => l.color === '#666666').length === 38
      && codonPlot().lines.filter((l) => l.color === '#666666').length === 0);
check('a plot of 61 codons has 61 rows', codonPlot().n === 61);

// ---------------------------------------------------------------------------
// The SVG

const svg = bubblePlotSvg(chain);
check('the SVG is a document of its own', svg.startsWith('<?xml') && svg.includes('<svg xmlns="http://www.w3.org/2000/svg"')
      && svg.trimEnd().endsWith('</svg>'));
check('every bubble is a circle, with the reference bubble and the colour key',
      (svg.match(/<circle/g) || []).length === 12 + 4 + 1 + 2);
check('bubbles say what they are', svg.includes('<title>A → C: rate 4</title>')
      && svg.includes('<title>A: initial probability 0.4</title>'));
check('the figure has a title', svg.includes('<title>Substitution rates for chain X</title>'));
check('a codon plot is one SVG document with 3660 bubbles',
      (bubblePlotSvg({ states: sense, rates: new Array(61 * 61).fill(1), initial: new Array(61).fill(1) })
        .match(/<circle/g) || []).length === 61 * 60 + 61 + 1 + 3);

console.log(`# ${count} checks, ${failures} failed`);
process.exit(failures ? 1 : 0);
