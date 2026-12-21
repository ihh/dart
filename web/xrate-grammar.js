// Reading the grammars xrate writes (the file named by 'xrate -t'), in a
// browser or in Node.js: a small S-expression reader, the numeric
// parameters a grammar defines, and the Markov chains in it as rate
// matrices.
//
//   import { grammarChains } from './xrate-grammar.js';
//
//   const chains = grammarChains(trainedGrammarText);
//   chains[0].name;      // 'X', the chain's pseudo-terminals
//   chains[0].states;    // ['A', 'C', 'G', 'T'], as the chain declares them
//   chains[0].initial;   // [0.283, 0.208, 0.264, 0.245]
//   chains[0].rates;     // n*n rates, from-major: rates[i * n + j]
//
// Rates and probabilities are often written as expressions over the
// grammar's parameters, e.g. (rate piC * beta); they are evaluated here as
// xrate evaluates them (see PFunc_builder::init_pfunc in
// src/seq/psexpr.cc): terms are multiplied unless separated by '+', '*' is
// a no-op, '/' divides by the term that follows it, (const X) is the value
// of X, and (F ^ C) raises F to the constant power C.

// Blocks of parameter declarations: direct children of (grammar ...).
// 'params' and 'const' are obsolete spellings that xrate still reads.
const PARAMETER_TAGS = ['pgroup', 'rate', 'const-pgroup', 'const-rate', 'params', 'const'];

// ---------------------------------------------------------------------------
// S-expressions

/** @typedef {string | SExpr[]} SExpr */

// Reads the forms in an xrate file: lists, atoms, "strings" and ; comments.
/** @returns {SExpr[]} */
export function parseSexpr(text) {
  const tokens = text.match(/"(?:[^"\\]|\\.)*"|;[^\n]*|[()]|[^\s()";]+/g) || [];
  const stack = [[]];
  for (const token of tokens) {
    if (token.startsWith(';')) continue;
    if (token === '(') {
      stack.push([]);
    } else if (token === ')') {
      if (stack.length === 1) throw new Error('Unbalanced parentheses in the grammar');
      const list = stack.pop();
      stack[stack.length - 1].push(list);
    } else {
      stack[stack.length - 1].push(token);
    }
  }
  if (stack.length !== 1) throw new Error('Unbalanced parentheses in the grammar');
  return stack[0];
}

const isList = Array.isArray;

// The tag of a list, i.e. '(tag ...)'; undefined for atoms and for lists
// that start with a list.
function tagOf(form) {
  return isList(form) && typeof form[0] === 'string' ? form[0] : undefined;
}

function taggedChildren(form, tag) {
  return isList(form) ? form.filter((child) => tagOf(child) === tag) : [];
}

function taggedChild(form, tag) {
  return taggedChildren(form, tag)[0];
}

// Every list tagged with 'tag', anywhere in the forms.
function findAll(forms, tag, found = []) {
  for (const form of forms) {
    if (!isList(form)) continue;
    if (tagOf(form) === tag) found.push(form);
    else findAll(form, tag, found);
  }
  return found;
}

// The atoms of a state in a chain: '(state (a a))' and '(from (a))' give
// 'aa' and 'a'. Multi-token states are joined, as xrate's own tools do.
function stateOf(form) {
  if (!isList(form)) return '';
  const value = form[1];
  const parts = isList(value) ? value : [value];
  return parts.filter((part) => typeof part === 'string').join('');
}

// ---------------------------------------------------------------------------
// Parameters

// The numeric parameters a grammar declares, by name. Parameter blocks hold
// either groups of name/value pairs, as pgroup does, or bare pairs, as rate
// does.
/** @returns {Record<string, number>} */
export function grammarParameters(source) {
  const forms = typeof source === 'string' ? parseSexpr(source) : source;
  const parameters = {};
  const addPair = (pair) => {
    if (isList(pair) && typeof pair[0] === 'string' && typeof pair[1] === 'string') {
      const value = Number(pair[1]);
      if (Number.isFinite(value)) parameters[pair[0]] = value;
    }
  };
  const addBlock = (block) => {
    for (const child of block.slice(1)) {
      if (!isList(child)) continue;
      // (name value), or a group of them
      if (typeof child[0] === 'string' && typeof child[1] === 'string') addPair(child);
      else child.forEach(addPair);
    }
  };
  for (const grammar of [...findAll(forms, 'grammar'), forms]) {
    for (const tag of PARAMETER_TAGS) taggedChildren(grammar, tag).forEach(addBlock);
  }
  return parameters;
}

// Evaluates one rate or probability. 'offset' skips the leading tag of a
// (rate ...) or (prob ...) list. Unknown parameter names are collected in
// 'unresolved' and make the result NaN.
function evaluate(form, parameters, unresolved, offset = 0) {
  if (!isList(form)) {
    if (Object.prototype.hasOwnProperty.call(parameters, form)) return parameters[form];
    const value = Number(form);
    if (!Number.isFinite(value)) unresolved.add(String(form));
    return value;
  }
  // (F ^ C): F raised to the constant power C
  if (form.length === 3 && form[1] === '^' && !isList(form[2])) {
    return evaluate(form[0], parameters, unresolved) ** Number(form[2]);
  }
  let sum;        // the terms added so far
  let product;    // the term being multiplied up
  let divide = false;
  const multiply = (value) => {
    product = product === undefined ? value : (divide ? product / value : product * value);
    divide = false;
  };
  for (let i = offset; i < form.length; i++) {
    const term = form[i];
    if (term === '+') {
      if (sum === undefined) sum = product;
      else if (product !== undefined) sum += product;
      product = undefined;
      divide = false;
    } else if (term === '*') {
      // multiplication is the default; the sign is decoration
    } else if (term === '/') {
      divide = true;
    } else if (term === 'const') {
      // (const X) marks X as untrainable; its value is unchanged
      if (++i < form.length) multiply(evaluate(form[i], parameters, unresolved));
    } else {
      multiply(evaluate(term, parameters, unresolved));
    }
  }
  if (sum === undefined) sum = product;
  else if (product !== undefined) sum += product;
  return sum === undefined ? 0 : sum;
}

// ---------------------------------------------------------------------------
// Chains

/**
 * @typedef {object} Chain
 * @property {string} name  the chain's pseudo-terminals, e.g. 'POS1 POS2 POS3'
 * @property {string[]} terminals
 * @property {string[]} states  state names, uppercase and with U read as T
 * @property {string[]} tokens  the same states as the grammar writes them
 * @property {boolean} rna  the states were written with U rather than T
 * @property {number[]} initial  initial probability of each state
 * @property {number[]} rates  n*n substitution rates, rates[from * n + to]
 * @property {string} policy  the chain's update-policy, if it has one
 * @property {string[]} unresolved  parameter names the grammar does not define
 */

// The Markov chains in a grammar, in the order they are written.
/** @returns {Chain[]} */
export function grammarChains(source) {
  const forms = typeof source === 'string' ? parseSexpr(source) : source;
  const parameters = grammarParameters(forms);
  return findAll(forms, 'chain').map((chain) => readChain(chain, parameters));
}

function readChain(chain, parameters) {
  const terminal = taggedChild(chain, 'term') || taggedChild(chain, 'terminal');
  const terminals = (isList(terminal) ? terminal.slice(1).flat(Infinity) : []).filter((name) => typeof name === 'string');
  const unresolved = new Set();
  const tokens = [];
  const states = [];
  const index = new Map();
  const initial = [];
  let rna = false;
  for (const node of taggedChildren(chain, 'initial')) {
    const token = stateOf(taggedChild(node, 'state'));
    if (!token) continue;
    if (/u/i.test(token)) rna = true;
    const state = token.toUpperCase().replace(/U/g, 'T');
    if (index.has(state)) continue;
    index.set(state, states.length);
    tokens.push(token);
    states.push(state);
    const prob = taggedChild(node, 'prob');
    initial.push(prob ? evaluate(prob, parameters, unresolved, 1) : 0);
  }
  const n = states.length;
  const rates = new Array(n * n).fill(0);
  for (const node of taggedChildren(chain, 'mutate')) {
    const from = index.get(stateOf(taggedChild(node, 'from')).toUpperCase().replace(/U/g, 'T'));
    const to = index.get(stateOf(taggedChild(node, 'to')).toUpperCase().replace(/U/g, 'T'));
    if (from === undefined || to === undefined || from === to) continue;
    const rate = taggedChild(node, 'rate');
    rates[from * n + to] = rate ? evaluate(rate, parameters, unresolved, 1) : 0;
  }
  const policy = taggedChild(chain, 'update-policy');
  return {
    name: terminals.join(' '),
    terminals,
    states,
    tokens,
    rna,
    initial,
    rates,
    policy: policy ? String(policy[1]) : '',
    unresolved: [...unresolved],
  };
}
