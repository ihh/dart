// WGSL generator for the emission kernel.
//
// One kernel computes, for many items (subsequences) and several chains at
// once, the Felsenstein pruning log-likelihood of an emission signature: the
// same algorithm as oracle.js (gaps, wildcards, the subtree of ungapped nodes,
// hidden classes, per-branch matrices), in single precision with rescaling.
//
// Layout: a workgroup of 64 invocations works on IPW = 64/T items at a time,
// T invocations ("lanes") per item, each lane owning the chain states
// lane, lane+T, lane+2T, ... The partial likelihood vectors of the nodes
// being worked on live in workgroup memory (SLOTS vectors per item, reused
// along the postorder traversal, plus one for leaf vectors), so lanes can read
// each other's entries when multiplying by a transition matrix. Each branch is
// two phases separated by barriers: (1) write the child's leaf vector if it is
// a leaf, and find the largest entry of the child's vector; (2) compute the
// child's message to its parent, scaled by a power of two from that maximum,
// and multiply it into the parent's vector (or, if the child is the root of
// the ungapped subtree, accumulate the likelihood against the prior).
//
// The kernel is specialized, by text substitution, for the tree, the
// alphabet, and the signature's shape (number of chain states, columns, how
// columns map onto chain states, gap handling); the chains' matrices are data,
// so signatures that differ only in their chain share a kernel and a dispatch.

export const WORKGROUP_SIZE = 64;

function nextPow2 (n) { let p = 1; while (p < n) p *= 2; return p; }

// Tree tables shared by all kernels of a job: per node, the workgroup-memory
// slot holding its partial vector while it is being built (internal nodes);
// per branch, whether it is the first branch to the parent in postorder.
export function treeLayout (job) {
  const nb = job.nBranches, nodes = job.nodes;
  const isLeaf = new Uint32Array (nodes);
  for (let n = 0; n < nodes; ++n) isLeaf[n] = job.children[n].length === 0 ? 1 : 0;
  const firstBranch = new Uint32Array (nb);
  const seen = new Uint8Array (nodes);
  for (let b = 0; b < nb; ++b) {
    const p = job.branchParent[b];
    if (p >= 0 && !seen[p]) { seen[p] = 1; firstBranch[b] = 1; }
  }
  // allocate slots along the postorder: a parent's slot is taken at its first
  // child's branch and released after its own branch
  const slot = new Int32Array (nodes).fill (-1);
  const free = [];
  let nSlots = 0;
  for (let b = 0; b < nb; ++b) {
    const p = job.branchParent[b], c = job.branchChild[b];
    if (p >= 0 && firstBranch[b]) slot[p] = free.length ? free.pop () : nSlots++;
    if (!isLeaf[c]) free.push (slot[c]);
  }
  const tmpSlot = nSlots;   // leaf vectors
  // children lists, flattened
  const childStart = new Uint32Array (nodes + 1), childList = [];
  for (let n = 0; n < nodes; ++n) { childStart[n] = childList.length; childList.push (...job.children[n]); }
  childStart[nodes] = childList.length;
  // If every leaf has an alignment row, no internal node has one, and every
  // internal node has at least two children, then with wildcard gaps every
  // node takes part in every emission (see oracle.js), and the kernel can skip
  // working out which nodes do.
  let plainTree = true;
  for (let n = 0; n < nodes; ++n)
    if (isLeaf[n] ? job.node2row[n] < 0 : (job.node2row[n] >= 0 || job.children[n].length < 2)) plainTree = false;
  return { isLeaf, firstBranch, slot, nSlots: nSlots + 1, tmpSlot, childStart, childList, plainTree };
}

// Shape key: signatures with the same key share a kernel.
export function shapeKey (job, sig) {
  const S = job.chains[sig.chain].states;
  return [S, sig.K, Array.from (sig.anchorEnd), Array.from (sig.offset), Array.from (sig.isEmit),
    Array.from (sig.mul), Array.from (sig.comp), sig.gapsOk, sig.wildGaps].join ('|');
}

function arr (type, values) {
  const v = Array.from (values);
  if (v.length === 0) v.push (0);   // WGSL has no zero-length arrays
  return `array<${type}, ${v.length}>(${v.map ((x) => type === 'f32' ? `${x}f` : (type === 'u32' ? `${x}u` : `${x}`)).join (', ')})`;
}

export function kernelSource (job, layout, sig) {
  const S = job.chains[sig.chain].states;
  const A = job.A, K = sig.K, N = job.columns;
  const T = Math.min (WORKGROUP_SIZE, nextPow2 (S));
  const IPW = WORKGROUP_SIZE / T;
  const SPL = Math.ceil (S / T);
  const NODES = job.nodes, NB = job.nBranches, SLOTS = layout.nSlots;
  const childListLen = Math.max (1, layout.childList.length);
  return /* wgsl */ `
// xrate emission kernel: S=${S} states, K=${K} columns, ${NODES} nodes
const S: u32 = ${S}u;
const A: u32 = ${A}u;
const K: u32 = ${K}u;
const T: u32 = ${T}u;
const IPW: u32 = ${IPW}u;
const SPL: u32 = ${SPL}u;
const NODES: u32 = ${NODES}u;
const NB: u32 = ${NB}u;
const SLOTS: u32 = ${SLOTS}u;
const TMP: u32 = ${layout.tmpSlot}u;
const N: i32 = ${N};
const EMIT_SIZE: u32 = ${sig.emitSize}u;
const GAPS_OK: bool = ${sig.gapsOk};
const WILD_GAPS: bool = ${sig.wildGaps};
// all nodes take part in every emission (wildcard gaps, plain tree)
const ALL_NODES: bool = ${layout.plainTree && sig.gapsOk && sig.wildGaps};
const LN2: f32 = 0.6931471805599453;

var<private> BR_PARENT: array<i32, ${NB}> = ${arr ('i32', job.branchParent)};
var<private> BR_CHILD: array<i32, ${NB}> = ${arr ('i32', job.branchChild)};
var<private> FIRST: array<u32, ${NB}> = ${arr ('u32', layout.firstBranch)};
var<private> NODE_ROW: array<i32, ${NODES}> = ${arr ('i32', job.node2row)};
var<private> NODE_SLOT: array<i32, ${NODES}> = ${arr ('i32', layout.slot)};
var<private> IS_LEAF: array<u32, ${NODES}> = ${arr ('u32', layout.isLeaf)};
var<private> CHILD_START: array<u32, ${NODES + 1}> = ${arr ('u32', layout.childStart)};
var<private> CHILD_LIST: array<i32, ${childListLen}> = ${arr ('i32', layout.childList)};
var<private> POS_END: array<u32, ${K}> = ${arr ('u32', sig.anchorEnd)};
var<private> POS_OFFSET: array<i32, ${K}> = ${arr ('i32', sig.offset)};
var<private> POS_EMIT: array<u32, ${K}> = ${arr ('u32', sig.isEmit)};
var<private> POS_MUL: array<u32, ${K}> = ${arr ('u32', sig.mul)};
var<private> POS_COMP: array<u32, ${K}> = ${arr ('u32', sig.comp)};
var<private> COMPLEMENT: array<u32, ${A}> = ${arr ('u32', job.complement)};

var<private> gapped: array<u32, ${NODES}>;

struct Params {
  nItems: u32,      // items per member
  nMembers: u32,    // signatures (chains) in this dispatch
  wildEmit: u32,    // 1: emitted columns are wildcards (marginal likelihood of the context)
  failValue: f32,   // result when the emission is impossible
}

@group(0) @binding(0) var<uniform> params: Params;
@group(0) @binding(1) var<storage, read> leafProb: array<f32>;   // [row][col][A]
@group(0) @binding(2) var<storage, read> gapFlag: array<u32>;    // [row][col]
@group(0) @binding(3) var<storage, read> trans: array<f32>;      // chains' [node][S][S], concatenated
@group(0) @binding(4) var<storage, read> prior: array<f32>;      // chains' [node][S], concatenated
@group(0) @binding(5) var<storage, read> items: array<vec2<i32>>; // (start, end)
@group(0) @binding(6) var<storage, read> members: array<vec2<u32>>; // (trans offset, prior offset)
@group(0) @binding(7) var<storage, read_write> result: array<f32>; // [member][item]

var<workgroup> U: array<f32, ${IPW * SLOTS * S}>;
var<workgroup> smax: array<atomic<u32>, ${2 * IPW}>;
var<workgroup> red: array<f32, ${WORKGROUP_SIZE}>;

fn column (p: u32, start: i32, end: i32) -> i32 {
  return select (start, end, POS_END[p] == 1u) + POS_OFFSET[p];
}

// 0: ok; 1: all emitted columns gapped (node drops out); 2: gaps not allowed
fn rowStatus (row: i32, start: i32, end: i32, wildEmit: bool) -> u32 {
  var gaps = 0u;
  for (var p = 0u; p < K; p++) {
    let emit = POS_EMIT[p] == 1u;
    let col = column (p, start, end);
    var wildcard = select (col < 0 || col >= N, wildEmit, emit);
    if (!wildcard && gapFlag[row * N + col] != 0u) {
      if (!emit || (GAPS_OK && WILD_GAPS)) { wildcard = true; } else { gaps++; }
    }
  }
  if (GAPS_OK && gaps == EMIT_SIZE) { return 1u; }
  if (gaps > 0u) { return 2u; }
  return 0u;
}

// entry x of a row's vector (rows with status 0 only)
fn rowValue (row: i32, x: u32, start: i32, end: i32, wildEmit: bool) -> f32 {
  var v = 1.0;
  for (var p = 0u; p < K; p++) {
    let emit = POS_EMIT[p] == 1u;
    let col = column (p, start, end);
    if (select (col < 0 || col >= N, wildEmit, emit)) { continue; }
    if (gapFlag[row * N + col] != 0u) { continue; }   // a gap that counts as a wildcard
    var d = (x / POS_MUL[p]) % A;
    if (POS_COMP[p] == 1u) { d = COMPLEMENT[d]; }
    v *= leafProb[(row * N + col) * i32 (A) + i32 (d)];
  }
  return v;
}

fn nodeIsWild (n: i32, start: i32, end: i32) -> bool {
  let row = NODE_ROW[n];
  if (row < 0) { return true; }
  for (var p = 0u; p < K; p++) {
    if (POS_EMIT[p] == 1u && gapFlag[row * N + column (p, start, end)] == 0u) { return false; }
  }
  return WILD_GAPS;
}

fn initValue (n: i32, x: u32, start: i32, end: i32, wildEmit: bool) -> f32 {
  let row = NODE_ROW[n];
  if (row < 0) { return 1.0; }
  return rowValue (row, x, start, end, wildEmit);
}

@compute @workgroup_size(${WORKGROUP_SIZE})
fn main (@builtin(local_invocation_index) lidx: u32,
         @builtin(workgroup_id) wid: vec3u,
         @builtin(num_workgroups) nwg: vec3u) {
  let li = lidx / T;
  let lane = lidx % T;
  let gid = (wid.y * nwg.x + wid.x) * IPW + li;
  let live = gid < params.nItems * params.nMembers;
  let wildEmit = params.wildEmit == 1u;
  var member = 0u;
  var item = 0u;
  if (live) { member = gid / params.nItems; item = gid % params.nItems; }
  let se = items[item];
  let start = se.x;
  let end = se.y;
  let tOff = members[member].x;
  let pOff = members[member].y;

  if (lidx < 2u * IPW) { atomicStore (&smax[lidx], 0u); }

  // which nodes take part: as ECFG_state_info::initialise and init_signposts
  var fail = !live;
  if (live && !ALL_NODES) {
    for (var b = 0u; b < NB; b++) {
      let n = BR_CHILD[b];
      let row = NODE_ROW[n];
      if (row < 0) {
        var g = 1u;
        for (var k = CHILD_START[n]; k < CHILD_START[n + 1]; k++) {
          if (gapped[CHILD_LIST[k]] == 0u) { g = 0u; }
        }
        gapped[n] = g;
      } else {
        let st = rowStatus (row, start, end, wildEmit);
        if (st == 2u) { fail = true; }
        gapped[n] = select (0u, 1u, st == 1u);
      }
    }
    // prune lineages of wildcards above the ungapped subtree (preorder)
    for (var bb = 0u; bb < NB; bb++) {
      let b = NB - 1u - bb;
      let p = BR_PARENT[b];
      let n = BR_CHILD[b];
      var parentGapped = true;
      if (p >= 0) { parentGapped = gapped[p] == 1u; }
      if (parentGapped && nodeIsWild (n, start, end)) {
        var ungappedChildren = 0u;
        for (var k = CHILD_START[n]; k < CHILD_START[n + 1]; k++) {
          if (gapped[CHILD_LIST[k]] == 0u) { ungappedChildren++; }
        }
        if (ungappedChildren == 1u) { gapped[n] = 1u; }
      }
    }
    var cliques = 0u;
    for (var b = 0u; b < NB; b++) {
      let p = BR_PARENT[b];
      let n = BR_CHILD[b];
      var parentGapped = true;
      if (p >= 0) { parentGapped = gapped[p] == 1u; }
      if (gapped[n] == 0u && parentGapped) { cliques++; }
    }
    if (cliques != 1u) { fail = true; }
  }
  workgroupBarrier ();

  // pruning
  var logScale = 0.0;
  var rootAcc = 0.0;
  let base = li * SLOTS;
  for (var b = 0u; b < NB; b++) {
    let c = BR_CHILD[b];
    let p = BR_PARENT[b];
    let work = !fail && gapped[c] == 0u;
    var cslot = TMP;
    if (IS_LEAF[c] == 0u) { cslot = u32 (NODE_SLOT[c]); }
    let uc = (base + cslot) * S;
    let sm = (b % 2u) * IPW + li;

    // phase 1: leaf vector; largest entry
    if (work) {
      var lmax = 0.0;
      for (var k = 0u; k < SPL; k++) {
        let x = lane + k * T;
        if (x < S) {
          if (IS_LEAF[c] == 1u) { U[uc + x] = rowValue (NODE_ROW[c], x, start, end, wildEmit); }
          lmax = max (lmax, U[uc + x]);
        }
      }
      atomicMax (&smax[sm], bitcast<u32> (lmax));
    }
    workgroupBarrier ();

    // phase 2: message to the parent, or likelihood at the root of the subtree
    var parentGapped = true;
    if (p >= 0) { parentGapped = gapped[p] == 1u; }
    if (work) {
      let mbits = atomicLoad (&smax[sm]);
      var e = 0;
      if (mbits != 0u) { e = i32 ((mbits >> 23u) & 0xffu) - 127; }
      let f = exp2 (f32 (-e));
      logScale += f32 (e) * LN2;
      if (parentGapped) {
        for (var k = 0u; k < SPL; k++) {
          let x = lane + k * T;
          if (x < S) { rootAcc += prior[pOff + u32 (c) * S + x] * U[uc + x] * f; }
        }
      } else {
        let up = (base + u32 (NODE_SLOT[p])) * S;
        let m = tOff + u32 (c) * S * S;
        for (var k = 0u; k < SPL; k++) {
          let i = lane + k * T;
          if (i < S) {
            var s = 0.0;
            for (var j = 0u; j < S; j++) { s += trans[m + i * S + j] * U[uc + j]; }
            var prev: f32;
            if (FIRST[b] == 1u) { prev = initValue (p, i, start, end, wildEmit); } else { prev = U[up + i]; }
            U[up + i] = prev * s * f;
          }
        }
      }
    } else if (!fail && FIRST[b] == 1u && !parentGapped) {
      let up = (base + u32 (NODE_SLOT[p])) * S;
      for (var k = 0u; k < SPL; k++) {
        let i = lane + k * T;
        if (i < S) { U[up + i] = initValue (p, i, start, end, wildEmit); }
      }
    }
    if (lane == 0u) { atomicStore (&smax[((b + 1u) % 2u) * IPW + li], 0u); }
    workgroupBarrier ();
  }

  red[lidx] = rootAcc;
  workgroupBarrier ();
  if (live && lane == 0u) {
    var L = 0.0;
    for (var l = 0u; l < T; l++) { L += red[li * T + l]; }
    var ll = params.failValue;
    if (!fail) { ll = log (L) + logScale; }
    result[gid] = ll;
  }
}
`;
}
