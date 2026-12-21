// Emission tables in the text format that xrate reads
// (ECFG_emission_job::read_tables in src/ecfg/emitjob.cc):
//
//   xrate-emission-tables 1
//   signatures G
//   signature 0 left N+1
//   v v v ...                  (one value per start column; -inf if impossible)
//   signature 1 pair SUBSEQS
//   v v v ...                  (one value per envelope subsequence)
//   ...

import { itemsForSignature } from './job.js';

export function tableLength (job, sig) {
  return sig.kind === 'pair' ? job.envelope.start.length : job.columns + 1;
}

// results: { [sigIndex]: { items, values } } as returned by the engines.
// Returns one Float64Array per signature, -Infinity where nothing was computed.
export function emissionTables (job, results) {
  return job.signatures.map ((sig) => {
    const table = new Float64Array (tableLength (job, sig)).fill (-Infinity);
    const r = results[sig.index];
    const items = r.items || itemsForSignature (job, sig);
    for (let i = 0; i < items.outIndex.length; ++i) table[items.outIndex[i]] = r.values[i];
    return table;
  });
}

export function formatTables (job, tables, digits = 17) {
  const out = ['xrate-emission-tables 1', `signatures ${job.signatures.length}`];
  job.signatures.forEach ((sig, g) => {
    out.push (`signature ${g} ${sig.kind} ${tables[g].length}`);
    const vals = new Array (tables[g].length);
    for (let i = 0; i < vals.length; ++i) {
      const v = tables[g][i];
      vals[i] = v === -Infinity ? '-inf' : Number (v.toPrecision (digits)).toString ();
    }
    out.push (vals.join (' '));
  });
  return out.join ('\n') + '\n';
}
