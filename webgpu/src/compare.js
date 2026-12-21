// Comparison of computed emission log-likelihoods with xrate's reference
// values (as written by xrate-emitjob -ref).

export function refValue (v) {
  if (v === null || v === undefined) return undefined;
  if (v === '-inf') return -Infinity;
  return v;
}

// Compares one signature's computed values (indexed like the reference) with
// a reference array. Returns { n, maxAbs, worst, mismatchInf }.
export function compareValues (computed, items, ref) {
  let n = 0, maxAbs = 0, worst = -1, mismatchInf = 0;
  for (let i = 0; i < items.outIndex.length; ++i) {
    const k = items.outIndex[i];
    const r = refValue (ref[k]);
    if (r === undefined) continue;
    const c = computed[i];
    ++n;
    if (r === -Infinity || c === -Infinity || !Number.isFinite (c)) {
      if (!(r === -Infinity && c === -Infinity)) ++mismatchInf;
      continue;
    }
    const d = Math.abs (c - r);
    if (d > maxAbs) { maxAbs = d; worst = k; }
  }
  return { n, maxAbs, worst, mismatchInf };
}
