// Emission jobs: what xrate needs computed, as written by
// ECFG_emission_job (src/ecfg/emitjob.h). See ../README.md.
//
// prepareJob() turns the JSON form into typed arrays plus the derived tree
// tables that both the CPU oracle (oracle.js) and the WebGPU engine (gpu.js)
// use. itemsForSignature() lists the (start, end) subsequence coordinates at
// which a signature's emissions are needed, and where each goes in the output.

export function prepareJob (json) {
  const job = typeof json === 'string' ? JSON.parse (json) : json;
  if (job.format !== 'xrate-emission-job') throw new Error ('Not an xrate emission job');
  const A = job.alphabet.size;
  const tree = job.tree;
  const nodes = tree.nodes;
  const nBranches = tree.branch_child.length;

  // children lists, in the order of the postorder branch list
  const children = Array.from ({ length: nodes }, () => []);
  for (let b = 0; b < nBranches; ++b)
    if (tree.branch_parent[b] >= 0)
      children[tree.branch_parent[b]].push (tree.branch_child[b]);

  const complement = job.alphabet.complement.length
    ? Int32Array.from (job.alphabet.complement)
    : Int32Array.from ({ length: A }, (_, i) => i);

  const chains = job.chains.map ((c) => ({
    states: c.states,
    classes: c.classes,
    wordLen: c.word_len,
    ecfgChain: c.ecfg_chain,
    trans: Float64Array.from (c.trans),
    prior: Float64Array.from (c.prior),
  }));

  const signatures = job.signatures.map ((s, index) => {
    const K = s.l_context + s.l_emit + s.r_emit + s.r_context;
    // for each position: which end of the subsequence it is anchored to,
    // its offset from that anchor, and whether it is an emitted column
    // (see ECFG_state_info::column_index and is_emit_column)
    const anchorEnd = new Int32Array (K), offset = new Int32Array (K), isEmit = new Int32Array (K);
    for (let p = 0; p < K; ++p) {
      const q = p - s.l_context;
      if (q < s.l_emit) { anchorEnd[p] = 0; offset[p] = q; }
      else { anchorEnd[p] = 1; offset[p] = q - (s.l_emit + s.r_emit); }
      isEmit[p] = (q >= 0 && q < s.l_emit + s.r_emit) ? 1 : 0;
    }
    return {
      index,
      chain: s.chain,
      kind: s.kind,
      lContext: s.l_context, lEmit: s.l_emit, rEmit: s.r_emit, rContext: s.r_context,
      K,
      emitSize: s.l_emit + s.r_emit,
      hasContext: s.l_context + s.r_context > 0,
      mul: Int32Array.from (s.mul),
      comp: Int32Array.from (s.comp),
      gapsOk: s.gaps_ok,
      wildGaps: s.wild_gaps,
      anchorEnd, offset, isEmit,
      states: s.states,
    };
  });

  return {
    A,
    alphabetChars: job.alphabet.chars,
    complement,
    columns: job.columns,
    rows: job.rows,
    leafProb: Float64Array.from (job.leaf_prob),
    gap: Uint8Array.from (job.gap),
    nodes,
    root: tree.root,
    nBranches,
    branchParent: Int32Array.from (tree.branch_parent),
    branchChild: Int32Array.from (tree.branch_child),
    node2row: Int32Array.from (tree.node2row),
    unattachedRows: Int32Array.from (tree.unattached_rows),
    children,
    chains,
    signatures,
    stateSignature: job.state_signature,
    envelope: {
      maxSubseqLen: job.envelope.max_subseq_len,
      start: Int32Array.from (job.envelope.start),
      len: Int32Array.from (job.envelope.len),
    },
  };
}

// The (start, end) coordinates at which a signature's emissions are needed.
// Left signatures depend on the start only, and are computed for every start
// at which the emitted columns fit; Right signatures likewise for every end;
// Pair signatures for every subsequence of the envelope long enough to hold
// the emitted columns. Returns { start, end, outIndex, outLength }: item i
// goes to output[outIndex[i]], where the output is indexed by start (Left),
// end (Right) or envelope subsequence index (Pair), as in the reference files
// that xrate-emitjob writes.
export function itemsForSignature (job, sig) {
  const N = job.columns;
  const start = [], end = [], outIndex = [];
  let outLength;
  if (sig.kind === 'left') {
    outLength = N + 1;
    for (let i = 0; i + sig.lEmit <= N; ++i) { start.push (i); end.push (i + sig.lEmit); outIndex.push (i); }
  } else if (sig.kind === 'right') {
    outLength = N + 1;
    for (let j = sig.rEmit; j <= N; ++j) { start.push (j - sig.rEmit); end.push (j); outIndex.push (j); }
  } else {
    const env = job.envelope;
    outLength = env.start.length;
    for (let idx = 0; idx < env.start.length; ++idx)
      if (env.len[idx] >= sig.emitSize) {
        start.push (env.start[idx]);
        end.push (env.start[idx] + env.len[idx]);
        outIndex.push (idx);
      }
  }
  return {
    start: Int32Array.from (start),
    end: Int32Array.from (end),
    outIndex: Int32Array.from (outIndex),
    outLength,
  };
}

// Leaf (or row) vector of one alignment row for one emission, as
// ECFG_state_info::init_row computes it. Returns { status, vec } where status
// is 'ok', 'gapped' (all emitted columns are gaps, and gaps are allowed: the
// node drops out of the tree) or 'fail' (gaps are not allowed here: the
// emission has probability zero). vec is null unless status is 'ok'.
export function rowVector (job, sig, row, start, end, wildEmit, S) {
  const A = job.A, N = job.columns, K = sig.K;
  const factors = [];
  let gaps = 0;
  for (let p = 0; p < K; ++p) {
    const emit = sig.isEmit[p];
    const col = (sig.anchorEnd[p] ? end : start) + sig.offset[p];
    let wildcard = emit ? wildEmit : (col < 0 || col >= N);
    let f = null;
    if (!wildcard) {
      if (job.gap[row * N + col]) {
        if (!emit || (sig.gapsOk && sig.wildGaps)) wildcard = true;
        else ++gaps;
      } else {
        f = job.leafProb.subarray ((row * N + col) * A, (row * N + col + 1) * A);
      }
    }
    factors.push (wildcard ? null : f);
  }
  if (sig.gapsOk && gaps === sig.emitSize) return { status: 'gapped', vec: null };
  if (gaps) return { status: 'fail', vec: null };
  const vec = new Float64Array (S);
  for (let x = 0; x < S; ++x) {
    let v = 1;
    for (let p = 0; p < K; ++p) {
      const f = factors[p];
      if (f === null) continue;
      let d = Math.floor (x / sig.mul[p]) % A;
      if (sig.comp[p]) d = job.complement[d];
      v *= f[d];
    }
    vec[x] = v;
  }
  return { status: 'ok', vec };
}

// Whether a node counts as a wildcard for pruning redundant lineages
// (ECFG_state_info::node_is_wild): it has no alignment row, or wild gaps are
// allowed and all its emitted columns are gaps.
export function nodeIsWild (job, sig, node, start, end) {
  const row = job.node2row[node];
  if (row < 0) return true;
  const N = job.columns;
  for (let p = 0; p < sig.K; ++p)
    if (sig.isEmit[p]) {
      const col = (sig.anchorEnd[p] ? end : start) + sig.offset[p];
      if (!job.gap[row * N + col]) return false;
    }
  return sig.wildGaps;
}
