// Bubble plots of a Markov chain's rate matrix, as SVG: a browser version
// of perl/Bubbles.pm and perl/visualizeRates.pl, which draw the same figure
// with MetaPost and LaTeX.
//
//   import { bubblePlotSvg } from './bubble-plot.js';
//   import { grammarChains } from './xrate-grammar.js';
//
//   const [chain] = grammarChains(trainedGrammarText);
//   element.innerHTML = bubblePlotSvg(chain, { scheme: 'tstv' });
//
// The plot is a grid with one row per 'from' state and one column per 'to'
// state. The area of the bubble in a cell is proportional to the
// substitution rate from that row's state to that column's state; the
// diagonal is left empty. Below the grid, a single row of bubbles shows the
// chain's initial probability distribution, with areas proportional to the
// probabilities. Rates and probabilities have separate scales (a bubble in
// one panel cannot be compared with a bubble in the other); the reference
// bubble above the top left corner says what area means what rate.
//
// Colour says what kind of substitution each bubble is: which scheme is
// available depends on the alphabet (see colorSchemes). Bubbles are drawn
// largest first, so that small bubbles stay visible on top of large ones.
//
// The module has no dependencies and does not need a DOM: bubblePlotSvg
// returns a self-contained SVG document, so it can be written to a file or
// served as an image. bubblePlotElement parses it into an element.

// ---------------------------------------------------------------------------
// Alphabets
//
// States are matched after uppercasing and reading U as T, as
// perl/ChainDat.pm does, and are plotted in alphabetical order. Stop codons
// are left out of codon plots (and the Perl original); the alphabets are
// otherwise those of Bubbles.pm.

const NUCLEOTIDES = ['A', 'C', 'G', 'T'];
const PURINES = new Set(['A', 'G']);
// A=0, C=1, G=2, T=3: a difference of 2 is a transition (A-G, C-T), of 1 or
// 3 a transversion (A-C, C-G, G-T and A-T)
const NT_CODE = { A: 0, C: 1, G: 2, T: 3 };

const DINUCLEOTIDES = NUCLEOTIDES.flatMap((first) => NUCLEOTIDES.map((second) => first + second));
const WATSON_CRICK = new Set(['AT', 'CG', 'GC', 'TA']);
// Watson-Crick pairs plus the GU wobble pair, for --gupairs
const CANONICAL = new Set([...WATSON_CRICK, 'GT', 'TG']);

// The standard genetic code, in alphabetical codon order (AAA, AAC, ...)
const GENETIC_CODE = 'KNKNTTTTRSRSIIMI' + 'QHQHPPPPRRRRLLLL' + 'EDEDAAAAGGGGVVVV' + '*Y*YSSSS*CWCLFLF';
const ALL_CODONS = NUCLEOTIDES.flatMap((a) => NUCLEOTIDES.flatMap((b) => NUCLEOTIDES.map((c) => a + b + c)));
const CODONS = ALL_CODONS.filter((codon, i) => GENETIC_CODE[i] !== '*');
const STOP_CODONS = new Set(ALL_CODONS.filter((codon, i) => GENETIC_CODE[i] === '*'));
const AMINO_ACID = Object.fromEntries(ALL_CODONS.map((codon, i) => [codon, GENETIC_CODE[i]]));

const AMINO_ACIDS = [...'ACDEFGHIKLMNPQRSTVWY'];
const AROMATIC = new Set([...'FWY']);          // hydrophobic as well
const HYDROPHOBIC = new Set([...'ACGILMPV']);  // non-aromatic
const HYDROPHILIC = new Set([...'DEHKNQRST']); // includes the charged residues

const ALPHABETS = {
  nucleotide: { title: 'nucleotide', states: NUCLEOTIDES },
  dinucleotide: { title: 'dinucleotide', states: DINUCLEOTIDES },
  codon: { title: 'codon', states: CODONS },
  amino: { title: 'amino acid', states: AMINO_ACIDS },
  other: { title: 'states', states: null },
};

// Which alphabet a chain's states are over: 'nucleotide', 'dinucleotide',
// 'codon', 'amino', or 'other' for anything else (a chain with hidden
// classes, say), which is plotted without a colour scheme.
export function alphabetOf(states) {
  const set = new Set(states);
  for (const [name, alphabet] of Object.entries(ALPHABETS)) {
    if (!alphabet.states) continue;
    if (!alphabet.states.every((state) => set.has(state))) continue;
    // the chain may have states of its own, but only stop codons, which
    // are not plotted
    const extra = [...set].filter((state) => !alphabet.states.includes(state));
    if (!extra.length) return name;
    if (name === 'codon' && extra.every((state) => STOP_CODONS.has(state))) return name;
  }
  return 'other';
}

// What to call an alphabet in the page.
export function alphabetTitle(alphabet) {
  return (ALPHABETS[alphabet] || ALPHABETS.other).title;
}

// The states of a chain in the order they are plotted: alphabetical, less
// any stop codons, which Bubbles.pm does not plot.
export function plottedStates(states, alphabet = alphabetOf(states)) {
  const shown = [...new Set(states)].sort();
  return alphabet === 'codon' ? shown.filter((state) => !STOP_CODONS.has(state)) : shown;
}

// ---------------------------------------------------------------------------
// Colour schemes
//
// Colours are those of Bubbles.pm, as fractions of full intensity.

const BLACK = [0, 0, 0];
const RED = [1, 0, 0];
const GREEN = [0, 1, 0];
const BLUE = [0, 0, 1];
const YELLOW = [1, 1, 0];
const PURPLE = [1, 0, 1];
const GREY = [0.5, 0.5, 0.5];

// Transitions and transversions between two states, position by position.
function tstv(from, to) {
  let transitions = 0;
  let transversions = 0;
  for (let i = 0; i < from.length; i++) {
    const difference = Math.abs(NT_CODE[from[i]] - NT_CODE[to[i]]);
    if (difference === 2) transitions += 1;
    else if (difference === 1 || difference === 3) transversions += 1;
  }
  return [transitions, transversions];
}

// Positions at which two states differ, as 1-based position numbers.
function differences(from, to) {
  const positions = [];
  for (let i = 0; i < from.length; i++) if (from[i] !== to[i]) positions.push(i + 1);
  return positions;
}

function pairs(context) {
  return context.gu ? CANONICAL : WATSON_CRICK;
}

// Rate colours by number of nucleotide differences, for dinucleotides
// (1 or 2) and codons (1, 2 or 3).
function byDifferences(from, to) {
  return [undefined, RED, GREEN, BLUE][differences(from, to).length] || BLACK;
}

// Rate colours by transition/transversion count, as Bubbles.pm scheme 2
// (dinucleotide) and scheme 3 (codon).
const TSTV_COLORS = {
  '1,0': [0.941, 0, 0],          // dark red
  '0,1': [1, 0.725, 0.725],      // pale red
  '2,0': [0, 0.6, 0.047],        // dark green
  '1,1': [0.212, 0.792, 0.243],  // mid green
  '0,2': [0.408, 0.984, 0.439],  // pale green
  '3,0': [0, 0, 0.5],            // dark blue
  '2,1': [0.281, 0.281, 0.667],  // mid-dark blue
  '1,2': [0.562, 0.562, 0.833],  // mid-pale blue
  '0,3': [0.843, 0.843, 1],      // pale blue
};

// The alternative codon transition/transversion colours of Bubbles.pm
// scheme 4: blue for transitions, red for transversions, mixed for both.
const TSTV_ALT_COLORS = {
  '1,0': [0.85, 0.85, 1],   // light blue
  '0,1': [1, 0.85, 0.85],   // light red
  '2,0': [0.5, 0.5, 1],     // medium blue
  '1,1': [1, 0, 1],         // medium violet
  '0,2': [1, 0.5, 0.5],     // medium red
  '3,0': [0, 0, 0.67],      // dark blue
  '2,1': [0.44, 0, 0.67],   // dark blue-violet
  '1,2': [0.67, 0, 0.44],   // dark red-violet
  '0,3': [0.67, 0, 0],      // dark red
};

function tstvScheme(colors) {
  return (from, to) => colors[String(tstv(from, to))] || BLACK;
}

const TSTV_KEY = (counts) => counts.map(([key, label]) => ({ color: TSTV_COLORS[key], label }));

// The colour schemes of each alphabet, in the order visualizeRates.pl
// numbers them. 'color' gives a bubble's colour; 'key' explains the colours
// in the figure's legend.
const SCHEMES = {
  nucleotide: [
    {
      value: 'tstv',
      label: 'Transition or transversion',
      color: (from, to) => (PURINES.has(from) === PURINES.has(to) ? GREEN : BLACK),
      key: [{ color: GREEN, label: 'transition' }, { color: BLACK, label: 'transversion' }],
    },
  ],
  dinucleotide: [
    {
      value: 'ndiff',
      label: 'Number of nucleotide differences',
      color: byDifferences,
      key: [{ color: RED, label: '1 nucleotide differs' }, { color: GREEN, label: '2 nucleotides differ' }],
    },
    {
      value: 'pairing',
      label: 'Canonical pairing kept or broken',
      color: (from, to, context) => {
        const canonical = pairs(context);
        if (canonical.has(from)) return canonical.has(to) ? RED : YELLOW;
        return canonical.has(to) ? BLUE : BLACK;
      },
      key: [
        { color: RED, label: 'paired → paired' },
        { color: YELLOW, label: 'paired → unpaired' },
        { color: BLUE, label: 'unpaired → paired' },
        { color: BLACK, label: 'unpaired → unpaired' },
      ],
    },
    {
      value: 'tstv',
      label: 'Transitions and transversions',
      color: tstvScheme(TSTV_COLORS),
      key: TSTV_KEY([['1,0', '1 transition'], ['0,1', '1 transversion'], ['2,0', '2 transitions'],
                     ['1,1', '1 of each'], ['0,2', '2 transversions']]),
    },
  ],
  codon: [
    {
      value: 'ndiff',
      label: 'Number of nucleotide differences',
      color: byDifferences,
      key: [{ color: RED, label: '1 nucleotide differs' }, { color: GREEN, label: '2 nucleotides differ' },
            { color: BLUE, label: '3 nucleotides differ' }],
    },
    {
      value: 'synonymous',
      label: 'Synonymous or nonsynonymous',
      color: (from, to) => (AMINO_ACID[from] === AMINO_ACID[to] ? YELLOW : PURPLE),
      key: [{ color: YELLOW, label: 'synonymous' }, { color: PURPLE, label: 'nonsynonymous' }],
    },
    {
      value: 'synonymous-ndiff',
      label: 'Synonymous, by number of differences',
      color: (from, to) => {
        const one = differences(from, to).length === 1;
        return AMINO_ACID[from] === AMINO_ACID[to] ? (one ? RED : BLUE) : (one ? GREEN : YELLOW);
      },
      key: [
        { color: RED, label: 'synonymous, 1 difference' },
        { color: BLUE, label: 'synonymous, more than 1' },
        { color: GREEN, label: 'nonsynonymous, 1 difference' },
        { color: YELLOW, label: 'nonsynonymous, more than 1' },
      ],
    },
    {
      value: 'tstv',
      label: 'Transitions and transversions',
      color: tstvScheme(TSTV_COLORS),
      key: TSTV_KEY([['1,0', '1 transition'], ['0,1', '1 transversion'], ['2,0', '2 transitions'],
                     ['1,1', '1 of each'], ['0,2', '2 transversions'], ['3,0', '3 transitions'],
                     ['2,1', '2 transitions, 1 transversion'], ['1,2', '1 transition, 2 transversions'],
                     ['0,3', '3 transversions']]),
    },
    {
      value: 'tstv-alt',
      label: 'Transitions and transversions (alternative)',
      color: tstvScheme(TSTV_ALT_COLORS),
      key: [['1,0', '1 transition'], ['0,1', '1 transversion'], ['2,0', '2 transitions'],
            ['1,1', '1 of each'], ['0,2', '2 transversions'], ['3,0', '3 transitions'],
            ['2,1', '2 transitions, 1 transversion'], ['1,2', '1 transition, 2 transversions'],
            ['0,3', '3 transversions']].map(([key, label]) => ({ color: TSTV_ALT_COLORS[key], label })),
    },
    {
      value: 'ndiff-position',
      label: 'Which codon positions differ',
      color: (from, to) => {
        const positions = differences(from, to);
        const key = positions.join('');
        return { 2: [1, 0.8, 0.8], 1: [1, 0.4, 0.4], 3: [0.8, 0, 0],
                 12: [0.8, 1, 0.8], 23: [0, 0.9, 0], 13: [0, 0.6, 0],
                 123: [0.8, 0.8, 1] }[key] || BLACK;
      },
      key: [
        { color: [1, 0.4, 0.4], label: 'position 1' },
        { color: [1, 0.8, 0.8], label: 'position 2' },
        { color: [0.8, 0, 0], label: 'position 3' },
        { color: [0.8, 1, 0.8], label: 'positions 1 and 2' },
        { color: [0, 0.6, 0], label: 'positions 1 and 3' },
        { color: [0, 0.9, 0], label: 'positions 2 and 3' },
        { color: [0.8, 0.8, 1], label: 'all three positions' },
      ],
    },
  ],
  amino: [
    {
      value: 'groups',
      label: 'Biochemical group',
      color: (from, to) => {
        if (AROMATIC.has(from) && AROMATIC.has(to)) return RED;
        if (HYDROPHOBIC.has(from) && HYDROPHOBIC.has(to)) return GREEN;
        if (HYDROPHILIC.has(from) && HYDROPHILIC.has(to)) return BLUE;
        return GREY;
      },
      key: [
        { color: RED, label: 'aromatic → aromatic' },
        { color: GREEN, label: 'hydrophobic → hydrophobic' },
        { color: BLUE, label: 'hydrophilic → hydrophilic' },
        { color: GREY, label: 'between groups' },
      ],
    },
  ],
  other: [
    { value: 'plain', label: 'One colour', color: () => BLACK, key: [] },
  ],
};

// The colour schemes that apply to an alphabet, as { value, label } for a
// menu. The first is the default, as in visualizeRates.pl.
export function colorSchemes(alphabet) {
  return (SCHEMES[alphabet] || SCHEMES.other).map(({ value, label }) => ({ value, label }));
}

function schemeFor(alphabet, value) {
  const schemes = SCHEMES[alphabet] || SCHEMES.other;
  return schemes.find((scheme) => scheme.value === value) || schemes[0];
}

// The colour of a state in the initial probability panel. This does not
// depend on the rate colour scheme: Bubbles.pm colours nucleotides black,
// dinucleotides by whether they pair, codons blue, and amino acids by
// biochemical group.
function initialColor(alphabet, state, context) {
  if (alphabet === 'dinucleotide') return pairs(context).has(state) ? GREEN : BLACK;
  if (alphabet === 'codon') return BLUE;
  if (alphabet === 'amino') {
    if (AROMATIC.has(state)) return RED;
    if (HYDROPHOBIC.has(state)) return GREEN;
    if (HYDROPHILIC.has(state)) return BLUE;
  }
  return BLACK;
}

// ---------------------------------------------------------------------------
// Codon orderings
//
// Rows and columns are in alphabetical order unless another ordering is
// asked for. These are the orderings of Bubbles.pm (its -r/--resort
// option), as the 1-based position of each codon in alphabetical order.

const CODON_ORDERS = [
  { value: 'alphabetical', label: 'Alphabetical', positions: null, blocks: null },
  {
    value: 'genetic',
    label: 'Genetic code',
    positions: [40, 39, 41, 38, 36, 35, 37, 34, 44, 43, 45, 42, 32, 31, 33, 30, 24, 23, 25, 22, 20,
                19, 21, 18, 28, 27, 29, 26, 16, 15, 17, 14, 56, 55, 57, 54, 52, 51, 53, 50, 60, 59,
                61, 58, 48, 47, 49, 46, 10, 9, 7, 6, 8, 5, 12, 13, 11, 3, 2, 4, 1],
    blocks: null,
  },
  {
    value: 'amino-acid',
    label: 'Amino acid',
    positions: [36, 11, 37, 12, 51, 52, 53, 54, 5, 45, 6, 46, 27, 28, 38, 29, 17, 25, 18, 26, 41, 42,
                43, 44, 7, 8, 9, 10, 30, 31, 32, 33, 19, 13, 20, 14, 1, 2, 3, 4, 21, 22, 23, 24, 58,
                59, 60, 61, 56, 57, 47, 48, 49, 50, 15, 55, 16, 34, 39, 35, 40],
    blocks: [4.5, 10.5, 12.5, 14.5, 16.5, 18.5, 20.5, 24.5, 26.5, 29.5, 35.5, 37.5, 38.5, 40.5, 44.5,
             50.5, 54.5, 55.5, 57.5],
  },
  {
    value: 'biochemical',
    label: 'Biochemical similarity',
    positions: [21, 17, 22, 18, 52, 53, 54, 55, 23, 56, 24, 57, 43, 44, 36, 45, 19, 29, 20, 30, 9, 10,
                11, 12, 25, 26, 27, 28, 37, 38, 39, 40, 13, 15, 14, 16, 1, 2, 3, 4, 5, 6, 7, 8, 46,
                47, 48, 49, 32, 33, 58, 59, 60, 61, 50, 31, 51, 41, 34, 42, 35],
    blocks: [4.5, 8.5, 12.5, 14.5, 16.5, 18.5, 20.5, 22.5, 28.5, 30.5, 31.5, 33.5, 35.5, 36.5, 42.5,
             45.5, 49.5, 51.5, 55.5],
  },
  {
    value: 'urbina-tang',
    label: 'Urbina and Tang (2006)',
    positions: [41, 40, 42, 39, 27, 26, 28, 25, 56, 55, 57, 54, 11, 10, 12, 9, 37, 36, 38, 35, 23, 22,
                24, 21, 52, 51, 53, 50, 7, 6, 8, 5, 45, 44, 46, 43, 31, 30, 32, 29, 60, 59, 61, 58,
                15, 14, 16, 13, 34, 33, 19, 18, 20, 17, 48, 49, 47, 3, 2, 4, 1],
    blocks: null,
  },
];

// Lines between blocks of four codons sharing their first two positions,
// for the orderings that have no blocks of their own (Bubbles.pm --newgrid).
const CODON_BLOCKS = [4.5, 8.5, 12.5, 16.5, 20.5, 24.5, 28.5, 32.5, 36.5, 40.5, 44.5, 48.5, 50.5, 54.5, 57.5];

// The orderings that apply to an alphabet, as { value, label } for a menu.
// Only codons have more than one.
export function stateOrders(alphabet) {
  const orders = alphabet === 'codon' ? CODON_ORDERS : CODON_ORDERS.slice(0, 1);
  return orders.map(({ value, label }) => ({ value, label }));
}

function orderFor(alphabet, value) {
  if (alphabet !== 'codon') return CODON_ORDERS[0];
  return CODON_ORDERS.find((order) => order.value === value) || CODON_ORDERS[0];
}

// ---------------------------------------------------------------------------
// Layout
//
// Everything is measured in units of one cell ('u' in Bubbles.pm, 6pt
// there), with the origin at the top left corner of the rate matrix: row
// and column i are at x = i and y = i, for i from 1 to n.

// Where the labels go, for states of a given number of characters: the
// characters of a column's state are stacked above the matrix, 0.8 cells
// apart, with the last of them on the top edge. This gives the positions
// Bubbles.pm uses for each alphabet: nucleotides at 0, dinucleotides at 0.8
// and 0, codons at 1.7, 0.9 and 0.1. 'probGap' is the space between the
// matrix and the panel of initial probabilities.
function labelLayout(length) {
  const shift = length >= 3 ? 0.1 : 0;
  const columns = [];
  for (let i = 0; i < length; i++) columns.push((length - 1 - i) * 0.8 + shift);
  return { columns, probGap: length >= 3 ? 5 : 3 };
}

const GRID_COLOR = [0.6, 0.6, 0.6];       // 0.6white in Bubbles.pm
const ROW_GRID_COLOR = [0.7, 0.7, 0.7];   // 0.7white
const BLOCK_GRID_COLOR = [0.4, 0.4, 0.4]; // 0.4white

// Bubbles at most this big fill their cell; the largest value in each panel
// is drawn this size unless a scale factor says otherwise.
const FULL_RADIUS = 0.45;

// How big one cell is, in SVG units, for an alphabet of a given size: the
// figures of the small alphabets are drawn with larger cells, in the
// proportions visualizeRates.pl uses to scale its figures (3, 2, 1.8 and 1).
function defaultUnit(size) {
  if (size <= 4) return 54;
  if (size <= 16) return 36;
  if (size <= 20) return 32;
  return 18;
}

/**
 * @typedef {object} BubblePlotOptions
 * @property {string} [scheme]  a colour scheme of the chain's alphabet
 * @property {string} [order]  a state ordering (codons only)
 * @property {boolean} [probabilities]  show the initial distribution (default true)
 * @property {boolean} [legend]  show the colour key (default true)
 * @property {boolean} [blockGrid]  grid by blocks of codons rather than by state
 * @property {boolean} [gu]  count GU as a canonical pair
 * @property {boolean} [rna]  label nucleotides with U rather than T
 * @property {number} [rateScale]  scale the rate bubbles (1 fills the cells)
 * @property {number} [probScale]  scale the probability bubbles
 * @property {number} [unit]  the size of one cell, in SVG units
 * @property {string} [title]  a title for the figure
 * @property {string} [alphabet]  the alphabet, if not the one the states imply
 */

// The plot as data: the position, radius and colour of every bubble, the
// lines of the grid and the labels. bubblePlotSvg draws this; tests and
// other renderers can read it.
export function bubblePlotData(model, options = {}) {
  const states = model.states || [];
  const alphabet = options.alphabet || alphabetOf(states);
  const scheme = schemeFor(alphabet, options.scheme);
  const order = orderFor(alphabet, options.order);
  const context = { gu: Boolean(options.gu) };
  const shown = plottedStates(states, alphabet);
  const n = shown.length;
  const unit = options.unit || defaultUnit(n);
  const layout = labelLayout(Math.max(1, ...shown.map((state) => state.length)));
  const showProbabilities = options.probabilities !== false;
  // amino acid chains keep their T, which is threonine
  const rna = (options.rna === undefined ? Boolean(model.rna) : options.rna) && alphabet !== 'amino';

  // Where each state sits: alphabetical position, permuted by the ordering
  const index = new Map(states.map((state, i) => [state, i]));
  const position = new Map(shown.map((state, i) => [state, order.positions ? order.positions[i] - 1 : i]));

  // Rates, as the matrix the chain declares them in
  const size = states.length;
  const rates = model.rates || [];
  const rateAt = (from, to) => {
    const i = index.get(from);
    const j = index.get(to);
    if (i === undefined || j === undefined) return 0;
    const value = Array.isArray(rates[i]) ? rates[i][j] : rates[i * size + j];
    return Number.isFinite(value) && value > 0 ? value : 0;
  };
  const probAt = (state) => {
    const i = index.get(state);
    const value = i === undefined ? 0 : (model.initial || [])[i];
    return Number.isFinite(value) && value > 0 ? value : 0;
  };

  // Bubble areas are proportional to the value, so radii go as its square
  // root (radius = 3 * scale * sqrt(value) in Bubbles.pm). By default the
  // largest bubble in each panel fills its cell.
  let maxRate = 0;
  let maxProb = 0;
  for (const from of shown) {
    for (const to of shown) if (from !== to) maxRate = Math.max(maxRate, rateAt(from, to));
    maxProb = Math.max(maxProb, probAt(from));
  }
  const rateRadius = radiusScale(maxRate, options.rateScale);
  const probRadius = radiusScale(maxProb, options.probScale);

  // The bubbles, largest first so that small ones stay visible
  const rateBubbles = [];
  for (const from of shown) {
    for (const to of shown) {
      if (from === to) continue;
      const value = rateAt(from, to);
      if (value <= 0) continue;
      const row = position.get(from) + 1;
      const col = position.get(to) + 1;
      rateBubbles.push({
        from, to, row, col, value,
        cx: col * unit,
        cy: row * unit,
        r: rateRadius(value) * unit,
        color: rgb(scheme.color(from, to, context)),
        title: `${label(from, rna)} → ${label(to, rna)}: rate ${format(value)}`,
      });
    }
  }
  rateBubbles.sort((a, b) => b.value - a.value);

  const probTop = n + 1 + layout.probGap;  // the top edge of the probability panel
  const probRow = probTop + 1;             // the row of probability bubbles
  const probBubbles = [];
  if (showProbabilities) {
    for (const state of shown) {
      const value = probAt(state);
      if (value <= 0) continue;
      const col = position.get(state) + 1;
      probBubbles.push({
        state, col, value,
        cx: col * unit,
        cy: probRow * unit,
        r: probRadius(value) * unit,
        color: rgb(initialColor(alphabet, state, context)),
        title: `${label(state, rna)}: initial probability ${format(value)}`,
      });
    }
    probBubbles.sort((a, b) => b.value - a.value);
  }

  // The reference bubble above the top left corner, with the round value
  // nearest the largest rate
  const reference = maxRate > 0 ? {
    value: roundValue(maxRate),
    cx: -2.4 * unit,
    cy: -2.4 * unit,
    r: rateRadius(roundValue(maxRate)) * unit,
  } : null;

  // Grid, frames and tick marks
  const lines = [];
  const blocks = alphabet !== 'codon' ? null
    : options.blockGrid === undefined ? order.blocks
    : options.blockGrid ? (order.blocks || CODON_BLOCKS) : null;
  if (blocks) {
    for (const at of blocks) {
      lines.push(line(at * unit, 0, at * unit, (n + 1) * unit, BLOCK_GRID_COLOR, 'grid'));
      lines.push(line(0, at * unit, (n + 1) * unit, at * unit, BLOCK_GRID_COLOR, 'grid'));
    }
  } else {
    for (let i = 1; i <= n; i++) {
      lines.push(line(i * unit, 0, i * unit, (n + 1) * unit, GRID_COLOR, 'grid'));
      lines.push(line(0, i * unit, (n + 1) * unit, i * unit, ROW_GRID_COLOR, 'grid'));
    }
  }
  lines.push(...frame(0, 0, n + 1, n + 1, n, unit));
  if (showProbabilities) {
    lines.push(line(0, probRow * unit, (n + 1) * unit, probRow * unit, ROW_GRID_COLOR, 'grid'));
    for (let i = 1; i <= n; i++) {
      lines.push(line(i * unit, probTop * unit, i * unit, (probTop + 2) * unit, GRID_COLOR, 'grid'));
    }
    lines.push(...frame(0, probTop, n + 1, probTop + 2, n, unit));
  }

  // Labels: the states, on all four sides where Bubbles.pm puts them, and
  // the words naming the axes
  const labels = [];
  const fontSize = 0.72 * unit;
  const axisSize = 0.8 * unit;
  const text = (value, x, y, extra) => labels.push({ text: value, x, y, size: fontSize, anchor: 'middle', place: 'top', ...extra });
  const shift = layout.columns[layout.columns.length - 1];
  for (const state of shown) {
    const at = (position.get(state) + 1) * unit;
    const name = label(state, rna);
    const characters = [...name];
    text(name, -0.3 * unit, at, { anchor: 'end', place: 'middle' });
    characters.forEach((character, i) => {
      const stack = (characters.length - 1 - i) * 0.8;  // the last character sits on the edge
      text(character, at, -(stack + shift) * unit);
      if (showProbabilities) text(character, at, (probTop + 0.1 - stack) * unit);
    });
    if (alphabet === 'codon') {
      text(AMINO_ACID[state], (n + 1.3) * unit, at, { anchor: 'start', place: 'middle' });
      text(AMINO_ACID[state], at, (n + 1) * unit, { place: 'bottom' });
      if (showProbabilities) text(AMINO_ACID[state], at, (probTop + 2) * unit, { place: 'bottom' });
    }
  }
  const rowLabelWidth = 0.52 * Math.max(1, ...shown.map((state) => state.length));
  labels.push({ text: 'from', x: -(rowLabelWidth + 0.5) * unit, y: ((n + 1) / 2) * unit, size: axisSize, anchor: 'end', place: 'middle' });
  labels.push({ text: 'to', x: ((n + 1) / 2) * unit, y: -(layout.columns[0] + 1.2) * unit, size: axisSize, anchor: 'middle', place: 'top' });
  if (showProbabilities) {
    labels.push({ text: 'prob.', x: -0.3 * unit, y: probRow * unit, size: axisSize, anchor: 'end', place: 'middle' });
  }

  const dropped = [...new Set(states)].sort().filter((state) => !position.has(state));
  return {
    alphabet,
    scheme: scheme.value,
    schemeLabel: scheme.label,
    order: order.value,
    key: options.legend === false ? [] : scheme.key.map(({ color, label: name }) => ({ color: rgb(color), label: name })),
    n,
    unit,
    states: shown,
    dropped,
    rna,
    maxRate,
    maxProb,
    rateBubbles,
    probBubbles,
    reference,
    lines,
    labels,
    title: options.title || (model.name ? `Substitution rates for chain ${model.name}` : 'Substitution rates'),
  };
}

// Radii in cells: area proportional to the value, the largest value filling
// a cell. 'scale' (1 by default) resizes the whole panel, as the -rscale
// and -pscale options of visualizeRates.pl do.
function radiusScale(max, scale = 1) {
  const factor = max > 0 ? (FULL_RADIUS * scale) / Math.sqrt(max) : 0;
  return (value) => factor * Math.sqrt(value);
}

// The lines of a box around a panel, with tick marks at every state. The
// lines cross at the corners, as in the PostScript original.
function frame(left, top, right, bottom, n, unit) {
  const lines = [
    line((left - 1) * unit, top * unit, (right + 1) * unit, top * unit, BLACK, 'frame'),
    line((left - 1) * unit, bottom * unit, (right + 1) * unit, bottom * unit, BLACK, 'frame'),
    line(left * unit, (top - 1) * unit, left * unit, (bottom + 1) * unit, BLACK, 'frame'),
    line(right * unit, (top - 1) * unit, right * unit, (bottom + 1) * unit, BLACK, 'frame'),
  ];
  const tick = 0.25 * unit;
  for (let i = 1; i <= n; i++) {
    lines.push(line(i * unit, top * unit - tick, i * unit, top * unit + tick, BLACK, 'frame'));
    lines.push(line(i * unit, bottom * unit - tick, i * unit, bottom * unit + tick, BLACK, 'frame'));
  }
  if (bottom - top > 2) {
    for (let i = 1; i <= n; i++) {
      lines.push(line(left * unit - tick, i * unit, left * unit + tick, i * unit, BLACK, 'frame'));
      lines.push(line(right * unit - tick, i * unit, right * unit + tick, i * unit, BLACK, 'frame'));
    }
  } else {
    const middle = (top + bottom) / 2;
    lines.push(line(left * unit - tick, middle * unit, left * unit + tick, middle * unit, BLACK, 'frame'));
    lines.push(line(right * unit - tick, middle * unit, right * unit + tick, middle * unit, BLACK, 'frame'));
  }
  return lines;
}

function line(x1, y1, x2, y2, color, kind) {
  return { x1, y1, x2, y2, color: rgb(color), kind };
}

// How a state is written in labels and tooltips: RNA chains show U.
function label(state, rna) {
  return rna ? state.replace(/T/g, 'U') : state;
}

function rgb(color) {
  if (typeof color === 'string') return color;
  const hex = color.map((part) => Math.round(Math.min(1, Math.max(0, part)) * 255).toString(16).padStart(2, '0'));
  return `#${hex.join('')}`;
}

function format(value) {
  if (value === 0) return '0';
  const digits = Math.abs(value) < 0.001 || Math.abs(value) >= 1000 ? 3 : 4;
  return Number(value.toPrecision(digits)).toString();
}

// The largest round number (1, 2 or 5 times a power of ten) no greater than
// the value, for the reference bubble.
function roundValue(value) {
  if (!(value > 0)) return 0;
  const magnitude = 10 ** Math.floor(Math.log10(value));
  for (const step of [5, 2, 1]) if (step * magnitude <= value) return step * magnitude;
  return magnitude;
}

// ---------------------------------------------------------------------------
// Drawing

const FONT = 'Helvetica, Arial, system-ui, sans-serif';

// The colour key is drawn at this cell size whatever the figure's own, so
// that it reads as a caption beside a large figure.
const KEY_UNIT = 18;

// The plot as a self-contained SVG document.
export function bubblePlotSvg(model, options = {}) {
  return drawSvg(bubblePlotData(model, options));
}

// The plot as an element, for a page to insert.
/** @returns {SVGSVGElement} */
export function bubblePlotElement(model, options = {}) {
  const svg = bubblePlotSvg(model, options);
  const document = new DOMParser().parseFromString(svg, 'image/svg+xml');
  return /** @type {SVGSVGElement} */ (document.documentElement);
}

export function drawSvg(plot) {
  const { unit } = plot;
  const bounds = new Bounds();
  for (const item of plot.lines) {
    bounds.add(item.x1, item.y1);
    bounds.add(item.x2, item.y2);
  }
  for (const bubble of [...plot.rateBubbles, ...plot.probBubbles]) {
    bounds.add(bubble.cx - bubble.r, bubble.cy - bubble.r);
    bounds.add(bubble.cx + bubble.r, bubble.cy + bubble.r);
  }
  if (plot.reference) {
    bounds.add(plot.reference.cx - plot.reference.r, plot.reference.cy - plot.reference.r);
    bounds.add(plot.reference.cx + plot.reference.r, plot.reference.cy + plot.reference.r);
  }
  for (const item of plot.labels) bounds.addText(item);

  // The colour key, under the figure, at the size of a caption rather than
  // of the figure's own labels
  const key = [];
  const keySize = 0.7 * KEY_UNIT;
  if (plot.key.length) {
    let y = bounds.maxY + 1.5 * KEY_UNIT;
    for (const entry of plot.key) {
      key.push({ ...entry, cx: bounds.minX + 0.5 * KEY_UNIT, cy: y, r: 0.35 * KEY_UNIT,
                 textX: bounds.minX + 1.2 * KEY_UNIT, textY: y });
      y += 1.3 * KEY_UNIT;
    }
    for (const entry of key) {
      bounds.add(entry.cx - entry.r, entry.cy - entry.r);
      bounds.addText({ text: entry.label, x: entry.textX, y: entry.textY, size: keySize, anchor: 'start', place: 'middle' });
    }
  }

  const margin = 0.5 * unit;
  const x = bounds.minX - margin;
  const y = bounds.minY - margin;
  const width = bounds.maxX - bounds.minX + 2 * margin;
  const height = bounds.maxY - bounds.minY + 2 * margin;

  const parts = [];
  parts.push('<?xml version="1.0" encoding="UTF-8"?>');
  parts.push(`<svg xmlns="http://www.w3.org/2000/svg" role="img" viewBox="${num(x)} ${num(y)} ${num(width)} ${num(height)}"`
             + ` width="${num(width)}" height="${num(height)}" font-family="${FONT}">`);
  parts.push(`<title>${escapeXml(plot.title)}</title>`);
  parts.push(`<rect x="${num(x)}" y="${num(y)}" width="${num(width)}" height="${num(height)}" fill="#ffffff"/>`);

  // Lines of the same colour and weight go in one path
  const strokes = new Map();
  for (const item of plot.lines) {
    const weight = item.kind === 'frame' ? unit / 18 : unit / 24;
    const style = `${item.color} ${weight}`;
    if (!strokes.has(style)) strokes.set(style, { color: item.color, weight, path: [] });
    strokes.get(style).path.push(`M${num(item.x1)} ${num(item.y1)}L${num(item.x2)} ${num(item.y2)}`);
  }
  for (const { color, weight, path } of strokes.values()) {
    parts.push(`<path d="${path.join('')}" stroke="${color}" stroke-width="${num(weight)}" fill="none"/>`);
  }

  // Bubbles
  const outline = num(unit / 24);
  parts.push(`<g stroke="#000000" stroke-width="${outline}">`);
  for (const bubble of [...plot.rateBubbles, ...plot.probBubbles]) {
    parts.push(`<circle cx="${num(bubble.cx)}" cy="${num(bubble.cy)}" r="${num(bubble.r)}" fill="${bubble.color}">`
               + `<title>${escapeXml(bubble.title)}</title></circle>`);
  }
  if (plot.reference) {
    parts.push(`<circle cx="${num(plot.reference.cx)}" cy="${num(plot.reference.cy)}" r="${num(plot.reference.r)}"`
               + ` fill="#cccccc"><title>a rate of ${escapeXml(format(plot.reference.value))}</title></circle>`);
  }
  parts.push('</g>');

  // Labels
  parts.push('<g fill="#000000">');
  for (const item of plot.labels) parts.push(drawText(item));
  if (plot.reference) {
    parts.push(drawText({ text: format(plot.reference.value), x: plot.reference.cx + plot.reference.r + 0.3 * unit,
                          y: plot.reference.cy, size: 0.7 * unit, anchor: 'start', place: 'middle' }));
  }
  for (const entry of key) {
    parts.push(`<circle cx="${num(entry.cx)}" cy="${num(entry.cy)}" r="${num(entry.r)}" fill="${entry.color}"`
               + ` stroke="#000000" stroke-width="${outline}"/>`);
    parts.push(drawText({ text: entry.label, x: entry.textX, y: entry.textY, size: keySize, anchor: 'start', place: 'middle' }));
  }
  parts.push('</g>');

  parts.push('</svg>');
  return parts.join('\n');
}

function drawText({ text, x, y, size, anchor, place }) {
  const baseline = place === 'top' ? y - 0.3 * size : place === 'bottom' ? y + 1 * size : y + 0.35 * size;
  return `<text x="${num(x)}" y="${num(baseline)}" font-size="${num(size)}" text-anchor="${anchor}">${escapeXml(text)}</text>`;
}

// The extent of the figure, with text measured roughly: enough to leave a
// margin around it.
class Bounds {
  constructor() {
    this.minX = Infinity;
    this.minY = Infinity;
    this.maxX = -Infinity;
    this.maxY = -Infinity;
  }

  add(x, y) {
    this.minX = Math.min(this.minX, x);
    this.minY = Math.min(this.minY, y);
    this.maxX = Math.max(this.maxX, x);
    this.maxY = Math.max(this.maxY, y);
  }

  addText({ text, x, y, size, anchor, place }) {
    const width = 0.68 * size * text.length;
    const left = anchor === 'end' ? x - width : anchor === 'middle' ? x - width / 2 : x;
    const top = place === 'top' ? y - 1.1 * size : place === 'bottom' ? y : y - 0.6 * size;
    this.add(left, top);
    this.add(left + width, top + 1.1 * size);
  }
}

function num(value) {
  return String(Math.round(value * 1000) / 1000);
}

function escapeXml(text) {
  return String(text).replace(/[&<>"]/g, (character) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[character]));
}
