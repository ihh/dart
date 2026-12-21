// CPU reference implementation (double precision, plain loops) of xrate's
// phylogenetic emission log-likelihoods, following ECFG_EM_matrix::fill_up,
// ECFG_state_info::initialise and EM_matrix_base::Column_matrix::fill_up step
// by step. It is deliberately simple: it is the oracle against which the
// WebGPU kernels are tested, and is itself tested against xrate (see
// ../test/check.mjs).

import { rowVector, nodeIsWild } from './job.js';

// Felsenstein pruning for one emission at subsequence (start, end).
// wildEmit = true replaces the emitted columns with wildcards (the marginal
// likelihood of the context columns). Returns the log-likelihood, or null if
// the tree has no single subtree of ungapped nodes or gaps are not allowed
// (ECFG_state_info::initialise returns false).
export function pruneLogLike (job, sig, start, end, wildEmit) {
  const chain = job.chains[sig.chain];
  const S = chain.states;
  const nodes = job.nodes, nb = job.nBranches;
  const gapped = new Uint8Array (nodes);
  const U = new Array (nodes);

  // initialise (postorder): row vectors, gaps, wildcard internal nodes
  for (let b = 0; b < nb; ++b) {
    const n = job.branchChild[b];
    const row = job.node2row[n];
    if (row < 0) {
      gapped[n] = 1;
      for (const c of job.children[n])
        if (!gapped[c]) { gapped[n] = 0; break; }
      U[n] = gapped[n] ? null : new Float64Array (S).fill (1);
    } else {
      const r = rowVector (job, sig, row, start, end, wildEmit, S);
      if (r.status === 'fail') return null;
      gapped[n] = r.status === 'gapped' ? 1 : 0;
      U[n] = r.vec;
    }
  }

  // prune lineages of wildcards above the subtree of ungapped nodes (preorder)
  for (let b = nb - 1; b >= 0; --b) {
    const p = job.branchParent[b], n = job.branchChild[b];
    if ((p < 0 || gapped[p]) && nodeIsWild (job, sig, n, start, end)) {
      let ungappedChildren = 0;
      for (const c of job.children[n]) if (!gapped[c]) ++ungappedChildren;
      if (ungappedChildren === 1) { gapped[n] = 1; U[n] = null; }
    }
  }

  // signposts: nodes with no allowed state count as gapped; find clique roots
  let cliques = 0;
  for (let b = nb - 1; b >= 0; --b) {
    const p = job.branchParent[b], n = job.branchChild[b];
    if (!gapped[n] && U[n].every ((v) => v === 0)) { gapped[n] = 1; U[n] = null; }
    if (!gapped[n] && (p < 0 || gapped[p])) ++cliques;
  }
  if (cliques !== 1) return null;

  // pruning (postorder), rescaling at each node
  const logScale = new Float64Array (nodes);
  let logLike = null;
  for (let b = 0; b < nb; ++b) {
    const p = job.branchParent[b], c = job.branchChild[b];
    if (gapped[c]) continue;
    const Uc = U[c];
    let max = 0;
    for (let j = 0; j < S; ++j) if (Uc[j] > max) max = Uc[j];
    if (max > 0) { for (let j = 0; j < S; ++j) Uc[j] /= max; logScale[c] += Math.log (max); }
    if (p < 0 || gapped[p]) {
      // c is the root of the clique
      let L = 0;
      const prior = chain.prior.subarray (c * S, (c + 1) * S);
      for (let j = 0; j < S; ++j) L += prior[j] * Uc[j];
      logLike = Math.log (L) + logScale[c];
    } else {
      const M = chain.trans.subarray (c * S * S, (c + 1) * S * S);
      const Up = U[p];
      for (let i = 0; i < S; ++i) {
        let s = 0;
        for (let j = 0; j < S; ++j) s += M[i * S + j] * Uc[j];
        Up[i] *= s;
      }
      logScale[p] += logScale[c];
    }
  }
  return logLike + unattachedRowsLogLike (job, sig, start, end, wildEmit);
}

// Rows that are not in the tree are scored independently, each with the
// prior of the chain at the root (ECFG_EM_matrix::fill_up). Rows whose
// gaps are not allowed are skipped, as xrate does.
export function unattachedRowsLogLike (job, sig, start, end, wildEmit) {
  if (!job.unattachedRows.length) return 0;
  const chain = job.chains[sig.chain];
  const S = chain.states;
  const prior = chain.prior.subarray (job.root * S, (job.root + 1) * S);
  let ll = 0;
  for (const row of job.unattachedRows) {
    const r = rowVector (job, sig, row, start, end, wildEmit, S);
    if (r.status !== 'ok') continue;
    let p = 0;
    for (let x = 0; x < S; ++x) p += r.vec[x] * prior[x];
    ll += Math.log (p);
  }
  return ll;
}

// Emission log-likelihood, conditioned on the context columns if the
// signature has any: log P(context, emitted) - log P(context).
export function emissionLogLike (job, sig, start, end) {
  let marginal = 0;
  if (sig.hasContext) {
    const m = pruneLogLike (job, sig, start, end, true);
    if (m !== null) marginal = m;   // as xrate: if this fails, nothing is subtracted
  }
  const joint = pruneLogLike (job, sig, start, end, false);
  return joint === null ? -Infinity : joint - marginal;
}

// All of a signature's emissions at the given items (see itemsForSignature).
export function computeSignature (job, sig, items) {
  const out = new Float64Array (items.start.length);
  for (let i = 0; i < out.length; ++i)
    out[i] = emissionLogLike (job, sig, items.start[i], items.end[i]);
  return out;
}
