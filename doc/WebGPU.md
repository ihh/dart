# WebGPU emissions for xrate

This is a design for computing xrate's phylogenetic emission likelihoods on a
GPU from the WebAssembly build: in web pages, in the
[JBrowse plugin](../jbrowse/packages/plugin-xrate/README.md), and under
Node.js. A working prototype is in [`webgpu/`](../webgpu/README.md). xrate
itself does not use it yet: the C++ hook is proposed in
[C++ integration](#c-integration) below.

## Summary

- **Where the time goes.** For an annotation run, xrate prunes once per
  (subsequence, emitting state) pair. With XDecoder on 8 sequences, 200
  columns and `-l 60`, that is 336,177 prunings, 57% of the run's
  instructions, for 95,781 distinct values. Single-column states don't
  depend on the subsequence's other end, and states with the same chain and
  column layout (e.g. XDecoder's `F` and `Fi`) have the same emissions. Pair
  states (base pairs) do need one pruning per (i, j) in the envelope, and
  they dominate: 92,781 of the 95,781.
- **What to build.** Put emissions behind a small interface. xrate describes
  the work as an *emission job*: leaf vectors, tree, per-branch transition
  matrices, and one *signature* per distinct kind of emission. An engine
  returns one table per signature, and xrate copies the tables into its DP
  matrix, the way it already does for BEAGLE. The engine is a WGSL kernel
  written for xrate and kept in this repository. Recommendation: **vendor it
  in dart; don't depend on subby.** subby is the reference for the method,
  not for the code (see [Options](#options)).
- **Prototype.** The job and the table hook are in C++
  (`src/ecfg/emitjob.{h,cc}`, committed). There is a double-precision
  JavaScript oracle and a WebGPU engine that runs in Node.js and in
  browsers, on the main thread or in a Worker. A `-emission-job` /
  `-emission-tables` patch for `ecfgmain.cc` is tested but not committed. A
  JSPI demonstration shows C++ compiled with `-fwasm-exceptions` waiting on
  the WebGPU engine.
- **Correctness.**
  - The oracle matches xrate's probability-space emissions to 1.7e-13 on 27
    test grammars and alignments.
  - The f32 WebGPU kernel matches to within 1.2e-4 nats. That is closer to
    the exact values than xrate's default log-space arithmetic, which is off
    by up to 0.25 nats.
  - End to end, xrate fed the oracle's tables produces the same annotation
    as `xrate -fp`. Fed the WebGPU tables, it agrees except where two parses
    tie (see [Precision](#precision)).
- **Speed.** There is no GPU here: every WebGPU number below comes from
  SwiftShader, a CPU implementation, and only tests correctness. By
  arithmetic, a 10 kb XDecoder run at `-l 120` needs about 80 GFLOP of
  emissions. That should take from a fraction of a second to about a second,
  even on an integrated laptop GPU, against about 6 minutes for xrate's
  current CPU emissions.
- **What else is slow.** Once emissions cost nothing, the DP becomes the
  bottleneck: 79 s at 2,000 columns and `-l 120`. Three small fixes outside
  the emission code (an O(N²·L) loop in the envelope, bifurcation lists
  rebuilt for every state in Outside, and wiggle weights evaluated per cell)
  cut that to 14 s with byte-identical output (patch tested, not
  committed). One of those loops also makes today's xrate quadratic in
  length: XDecoder on 10 kb at `-l 120` projects to about 38 minutes now,
  about 8 minutes with the DP fixes alone, about 3 minutes with per-signature
  CPU emissions as well, and about 70 s plus GPU time with GPU emissions.
  Memory is unchanged at about 0.15 MB per column plus 340 MB, so long
  genomes still need windows in a browser.

## What xrate computes per emission

For emitting state `s` and envelope subsequence `[i, j)`,
`ECFG_EM_matrix::fill_up` computes the following:

1. **Leaf vectors.** The state reads `l_context + l_emit` columns from `i`
   and `r_emit + r_context` columns ending at `j`. For each alignment row
   that is a tree node, the chain-state likelihood vector is a Kronecker
   product over those positions. The state index is
   `Σ mul[p]·(comp[p] ? complement(c) : c)`, the per-position probabilities
   come from the alignment (ambiguity codes give partial vectors), and the
   vector is replicated across hidden classes (`ECFG_state_info::init_row`).
2. **Gaps.**
   - With `gaps-ok` (the default), a node whose emitted columns are all
     gapped drops out of the tree. Partly gapped columns are wildcards
     unless the grammar says `strict-gaps`, in which case the emission is
     impossible (−∞).
   - With `no-gaps`, any gap is −∞.
   - Gapped or out-of-range *context* columns are wildcards.
   - Nodes that are left out are pruned, along with lineages that lead only
     to them. What remains must be one connected subtree (a *clique*). Its
     root takes its prior from that node's chain (`lineage_matrix`), which
     matters for hybrid and non-stationary chains.
3. **Pruning** over that subtree. Each branch uses its own transition
   matrix: hybrid chains give different chains on different lineages, and
   branch lengths are rounded to the chain's time resolution. The default is
   log space (`Column_matrix`, which sums with a lookup table); `-fp`
   selects probability space (`Fast_prune`).
4. **Context conditioning.** If the state has context columns, the result
   is joint − marginal, where the marginal treats the emitted columns as
   wildcards. If the marginal is impossible, nothing is subtracted.
5. **Unattached rows**, i.e. alignment rows not in the tree. Each adds
   log Σ_x π_root(x)·leaf(x).
6. **Annotation terms** for `#=GC` tracks the grammar conditions on
   (`calc_annot_emit_ll`). These are cheap and stay on the CPU.

Each state's emission depends only on its **signature**: its chain,
`l_context`, `l_emit`, `r_emit`, `r_context`, `mul`, `comp`, `gaps_ok` and
`wild_gaps`. A signature is *left* if it reads only columns anchored at `i`,
*right* if it reads only columns anchored at `j`, and *pair* if it reads
both. A left or right signature needs N+1 values and a pair signature one
value per envelope subsequence. For XDecoder that is 24 signatures for 33
emitting states: 15 left signatures with 4 states each, and 9 pair
signatures with 16 states, each shared by two grammar states.

## What subby offers, and what xrate needs beyond it

[subby](https://github.com/ihh/subby) computes per-column log-likelihoods,
expected substitution counts, dwell times and root or branch posteriors. It
has four implementations: a Python oracle (the test reference), JAX (for
training), WebGPU (for browsers) and Rust/WASM (a fallback). Its WebGPU
pruning runs one thread per column, with one dispatch per branch (R−1 in
sequence). It keeps partial vectors for every node and column in one
global buffer of R·C·A floats, and rescales each node in f32, accumulating
the log of the scale.

| xrate needs | subby | Gap |
| --- | --- | --- |
| Per-column pruning | Yes | — |
| Per-branch matrices from any chain: reversible, irreversible, parametric, rounded branch lengths | Matrices come from one model's eigendecomposition and branch lengths | Accept the transition matrices themselves (xrate already exponentiates them) |
| Different chains on different branches (hybrid chains) | One model per call | Per-branch matrices from different chains |
| Pair emissions over (i, j) and words with complement | Single columns, plus contiguous k-mers as tokens | Arbitrary column tuples, Kronecker leaf vectors with complement |
| Ambiguity codes / arbitrary leaf vectors | Tokens; custom leaf vectors in the oracle and JAX only (not WebGPU) | Arbitrary leaf vectors in WebGPU |
| Gap semantics: subtree drop-out with the clique root's own prior, strict gaps, no gaps | A gap is an all-ones vector | Same as `gaps-ok` only for one stationary chain; strict, no-gaps and hybrid priors are missing |
| Hidden classes | Rate-class mixtures, in separate passes | xrate's classes are chain states (class × symbol); the leaf vectors only need replicating |
| Context conditioning | — | A second pass and a subtraction |
| Unattached rows | — | Cheap; CPU |
| Many small signatures per run | One model per sequence of dispatches | Batch several chains in one dispatch |
| Output per subsequence | Per column | Tables per signature |
| Memory for N·L items | R·C·A global floats | 10.8M pair items × 15 nodes × 16 states × 4 B = 10 GB, so the partials must stay in workgroup memory or be chunked |
| Expected counts for training (`fill_down`) | Yes (eigensubstitution accumulation) | Not needed for annotation; the reference design for GPU training later |

subby's WebGPU code also creates two buffers (uniforms and a matrix copy) for
every branch of every call and never destroys them. That is harmless for one
call and a leak for thousands.

## Options

**(a) Call subby's WebGPU kernels from JavaScript.** Each pair (i, j) would
become a pseudo-column of 16-state tokens, giving 10.8M pseudo-columns at
10 kb. That needs everything in the "Gap" column above: arbitrary leaf
vectors on WebGPU, direct per-branch matrices, gap semantics and a
chunked, workgroup-resident layout (its R·C·A buffer would be 10 GB). In
practice it means rewriting subby's pruning kernel, through a repository
this project can't change. **Rejected.**

**(b) subby's Rust/WASM as the CPU fallback.** It has the same semantic gaps
as (a). And the CPU fallback already exists: xrate's own `fill_up`, which
gets cheaper once emissions are computed per signature (milestone 0 below).
**Rejected.**

**(c) An xrate-specific WebGPU kernel, vendored in dart.** **Chosen and
prototyped.** It is about 350 lines of WGSL generator and 190 lines of host
code (`webgpu/src/shader.js`, `gpu.js`), plus a 125-line oracle that
transcribes xrate's semantics line by line. Every semantic point above is
implemented and tested against xrate itself.

**(d) Don't bother.** Not recommended, but most of the CPU-side gain is
available without a GPU (milestones 0 and 1). Emissions are about half of an
XDecoder run, and the other half has easy fixes. A CPU-only xrate with
those fixes and per-signature emissions should be about 4–5× faster on
XDecoder at 2,000 columns and `-l 120` (an estimate: 14 s measured for the
DP, plus 2.2M pair emissions at 8.9 µs), and much more on longer
alignments. A GPU then takes the remaining emission time to nearly zero, a
further 2–3×. It is worth adding for pair grammars (RNA structure,
XDecoder) on long alignments.

### Vendor a specialized copy, or depend on subby?

**Vendor.** Depending on subby would mean:

- getting the changes above into subby: direct matrices, WebGPU leaf
  vectors, column tuples, gap modes, batching, workgroup-resident partials,
  buffer cleanup;
- tracking subby's releases from xrate's web build;
- shipping subby's eigen and counts machinery, which annotation doesn't
  use.

The vendored kernel is small, has one job, and is tested against xrate,
which is the ground truth. What to keep from subby is its method:

- an exact oracle in a simple language;
- golden-file tests shared across backends;
- f32 with per-node rescaling and a log-scale accumulator.

If GPU *training* is ever wanted, subby's eigensubstitution counts are the
algorithm to port for `fill_down`. Even then a vendored kernel with xrate's
data layout is probably simpler than adapting subby's API. If the user
prefers a shared library, the list above is the change request for subby.

## Is the DP itself GPU-friendly?

Partly, but it isn't worth doing yet.

- **Banded part.** At `-l L` the envelope holds every subsequence of length
  ≤ L. These can be filled in L wavefronts, one per length, each with N
  independent cells. Each cell costs O(states × incoming transitions) plus
  O(len) bifurcation splits.
- **Prefixes and suffixes.** xrate's envelope also holds every prefix and
  suffix, so that the top-level rules can span the alignment. A prefix
  `[0, j)` bifurcates into `[0, k) + [k, j)`, with `[k, j)` banded, and so
  depends on shorter prefixes. That is a sequential chain of N steps of
  O(L·rules) each. A GPU would need N dependent dispatches (or a persistent
  kernel), and Outside has the same structure in reverse.
- **CYK traceback, Outside, posterior wiggles and GFF output** all use the
  same matrices and would have to move too, or the matrices would have to be
  copied back.

In the measurements, the DP itself is no longer the cost once emissions are
precomputed. CYK and Inside take a few seconds at 2,000 columns. The rest
was the envelope loops, Outside's per-state bifurcation lists and the
wiggle output, which needed algorithmic fixes, not a GPU (see
[Measurements](#measurements)). Porting a generic ECFG DP to WGSL is a
large project with small returns. Leave the DP on the CPU.

## Architecture

```
 xrate (C++/wasm)                       engine (JavaScript)
 ────────────────                       ───────────────────
 build envelope, DP matrix
 ECFG_emission_job job (matrix)   ──►   prepareJob(job)
   leaf vectors, tree, matrices,         group signatures by shape
   signatures, envelope                  one WGSL kernel per shape
                                         dispatch: items × chains
                                  ◄──   tables: per signature,
 job.use_tables (matrix, tables)          by start | end | subseq
   (adds annotation terms)
 CYK / Inside / Outside on the CPU
```

### Data layout

The job (`ECFG_emission_job`, written as JSON by `write_json`; format in
[webgpu/README.md](../webgpu/README.md#job-format)) contains:

- `leaf_prob[(row·N + col)·A + sym]` and `gap[row·N + col]`: the alignment
  as xrate sees it (`Aligned_score_profile`), from which the engine builds
  word leaf vectors.
- The tree as a postorder branch list, plus `node2row` and the unattached
  rows.
- Per chain: `trans[(node·S + i)·S + j]`, the transition matrix on the
  branch above each node (`exp` of xrate's own `timepoint_data(t).M`), and
  `prior[node·S + i]`, the node's prior should it be the root of the clique.
  The engine therefore needs no matrix exponentials, and irreversible,
  parametric and hybrid chains are all handled the same way.
- Per signature: chain, kind, the four column counts, `mul`, `comp`,
  `gaps_ok`, `wild_gaps`, states. `state_signature[state]` maps grammar
  states to signatures.
- The envelope's subsequences, in xrate's order.

The GPU gets:

| Binding | Buffer |
| --- | --- |
| 0 | uniform `{ nItems, nMembers, wildEmit, failValue }` |
| 1 | `leafProb` f32 `[R·N·A]` |
| 2 | `gap` u32 `[R·N]` |
| 3, 4 | all chains' `trans` and `prior`, concatenated, f32 |
| 5 | items: `vec2<i32>` (start, end) |
| 6 | members: `vec2<u32>` (offsets into trans and prior), one per signature sharing the kernel |
| 7 | results, f32 `[members × items]` (log-likelihoods) |

The kernel is specialized by text substitution. The tree, the alphabet and
the signature's shape (S, column positions, `mul`, `comp`, gap mode) become
constants, and the matrices stay data. That way the 15 left signatures of
XDecoder share one kernel and one dispatch, and so do its 9 pair
signatures. Each 64-invocation workgroup computes 64/T items, with T =
nextPow2(S) lanes per item (at most 64; lanes loop over larger state
spaces). Partial vectors live in workgroup memory, in slots allocated along
the postorder, so nothing per node goes to global memory. Each branch takes
two barriers:

1. write the child's leaf vector and find the child's maximum;
2. multiply the rescaled child message into the parent.

The scales are powers of two summed in log space. A pre-pass works out
which nodes drop out for each item. It is skipped when the tree is plain
(every leaf has a row and no internal node does) and gaps are wildcards,
because then every node always takes part.

Context signatures take two passes, the marginal (`wildEmit = 1`) and the
joint, and the host subtracts them. Unattached rows are added on the host.

Workgroup memory per workgroup is (slots + 1) × 64/T × S × 4 bytes. That is
well under the portable 16 KB for the grammars tested, the largest being
Pfold's 73-node tree and 64-state codon chains. Chains with several hundred
states would need a variant that keeps the partials in global memory.

## C++ integration

### Committed: the job, and copying tables in

`src/ecfg/emitjob.h` declares:

```cpp
struct ECFG_emission_job {
  ECFG_emission_job (const ECFG_EM_matrix& matrix);   // after the matrix is constructed
  void write_json (ostream& out) const;
  int table_length (int sig) const;   // N+1 (left, right) or env.subseqs() (pair)
  bool read_tables (istream& in, vector<vector<Loge> >& tables, sstring& error) const;
  void use_tables (ECFG_EM_matrix& matrix, const vector<vector<Loge> >& tables) const;
  ...
};
```

`use_tables` builds an `Emit_loglike_matrix` (subsequences × states). Each
emitting state reads its signature's table by start, end or subsequence
index, and gets −∞ if the subsequence is shorter than the emission.
`use_tables` then calls the existing `use_precomputed_phyloemit`, which
installs the matrix, clears `fill_up_flag` and adds the annotation terms.
That is the same path `compute_phylo_likelihoods_with_beagle` takes, so
ecfgdp needs no changes.

### Proposed: the call site (patch, not committed)

`ecfgmain.cc` was out of bounds for this work, so the hook is a patch
(about 40 lines). It adds two options and one method:

```cpp
opts.add ("ej -emission-job", emission_job_filename, "...write the job and skip the DP", false);
opts.add ("et -emission-tables", emission_tables_filename, "...read tables instead of pruning", false);

bool ECFG_main::prepare_emissions (ECFG_EM_matrix& matrix);   // false: job written, skip the DP
```

`prepare_emissions` is called in `annotate_alignments` right after each of
the two places where `compute_phylo_likelihoods_with_beagle()` may be
called: after the `ECFG_CYK_matrix` is built, and after the Inside-only
`ECFG_inside_matrix` is built. In both places it runs before `fill()`.
The CYK emissions are already handed on to Inside-Outside with
`use_precomputed`, so one table read serves all three algorithms. The
options require exactly one alignment and one grammar.

### Proposed: the in-process hook for WebAssembly

For the browser, the job should go to the GPU without being written out as
JSON:

```cpp
#ifdef __EMSCRIPTEN__
// JavaScript reads the job's arrays straight from the wasm heap, runs the
// engine, writes each table into the buffers C++ allocated, and resolves.
EM_ASYNC_JS(int, xrate_js_emissions,
            (const char* meta_json, int meta_len,      // everything except the big arrays
             const double* leaf_prob, const int* gap,  // R·N·A, R·N
             const int* subseq_start, const int* subseq_len, int subseqs,
             double* const* tables, const int* table_lengths), { ... });
#endif

bool ECFG_emission_job::compute_in_js (vector<vector<Loge> >& tables) const;   // false: no GPU
```

A `-webgpu` option would call `compute_in_js` from `prepare_emissions`, and
fall back to `fill_up` (by returning without tables) when it fails. Inside
`EM_ASYNC_JS`, the heap views must be re-read after each `await`, because
memory can grow. The demonstration does this.

For **training**, the E-step (`ECFG_trainer` via
`ECFG_inside_outside_matrix`) needs emissions for each new set of
parameters, so `prepare_emissions` would be called on every iteration's
matrix. That works with the in-process transport but not with the
two-phase one. Only the Inside half of the E-step gets faster, though. The
Outside pass accumulates expected substitution counts with `fill_down`,
which prunes and peels each (subsequence, state) again on the CPU. Speeding
that up needs a GPU `fill_down` (milestone 5).

## Getting emissions from WebAssembly to the GPU

WebGPU is asynchronous. xrate's C++ is synchronous and runs inside
`callMain`. Four transports were considered:

1. **Two phases through the filesystem. Works today.** Run xrate with
   `-emission-job job.json` (parse, build the envelope, write the job, skip
   the DP). Compute the tables in JavaScript. Run xrate again with
   `-emission-tables`.
   - It needs no build change, and works wherever WebGPU does.
   - It parses the grammar twice (1.4 s for XDecoder natively).
   - It serves annotation only, not training.
   - The JSON is bulky: 2.8 MB for the job and 26 MB of text tables at
     2,000 columns with `-l 120`. A binary format would fix that.

   Tested end to end natively (see [Testing](#testing)).
2. **JSPI (JavaScript Promise Integration). Recommended next.** Build
   with `-sJSPI`, and C++ can `await` a JavaScript promise through
   `EM_ASYNC_JS`. `webgpu/jspi/` shows it working with `-fwasm-exceptions`,
   xrate's exception model:
   - In Chromium it waits for the real WebGPU engine to compute XDecoder's
     7,896 emissions, resumes, and throws and catches a C++ exception after
     resuming.
   - It also runs in Node.js 24. Node.js 22 has only the older JSPI API and
     fails.

   `callMain` then returns a promise, so `XrateRunner` would await it. JSPI
   is not in every browser yet. Build it as a second variant
   (`xrate-web-jspi.mjs`) and choose at run time with
   `typeof WebAssembly.Suspending === 'function' && navigator.gpu`.
3. **Asyncify. Possible fallback for browsers without JSPI.** Emscripten
   warns that Asyncify "is not compatible with `-fwasm-exceptions`", and
   that code mixing the two may not compile. Even so, the harness (all of
   libxrate, with an `await` inside `main`'s `try` block) built and ran
   correctly with `-sASYNCIFY -fwasm-exceptions`, and wrote the same job.
   The costs:
   - the wasm grew from 1.56 to 2.66 MB (+71%);
   - the CPU code got about 30% slower (Fast_prune 28 µs against 22 µs per
     pair emission; 3.9 s against 2.8 s in total);
   - `callMain` returns before the run finishes.

   The same harness built with `-sJSPI` was unchanged in size (+0.06%) and
   speed. Only consider Asyncify if JSPI is missing where it matters, and
   test it on the real hook first.
4. **SharedArrayBuffer and `Atomics.wait`. Rejected as the default.** The
   xrate worker would block until a GPU worker fills shared memory. That
   needs cross-origin isolation (COOP/COEP), which few JBrowse deployments
   have (see [jbrowse/DESIGN.md](../jbrowse/DESIGN.md)).

## JBrowse plugin integration

The plugin runs xrate in a pool of Web Workers, one per window of a long
alignment (`navigator.hardwareConcurrency − 1` of them).

- **Where the GPU device lives.** `webgpu/src/worker.js` is a dedicated GPU
  worker. It owns one device and computes jobs posted to it, transferring
  the result arrays back; it is tested in Chromium. There are two ways to
  connect it:
  1. *One device per xrate worker* (simplest): each worker creates its own
     `EmissionGPU` (WebGPU works in dedicated workers). It costs a pipeline
     compile per worker and some GPU memory each.
  2. *One shared GPU worker*: xrate workers send jobs over `MessageChannel`
     ports and get tables back. The GPU is one device anyway, so this
     serializes nothing that wasn't already serial, and compiles kernels
     once.

  Start with (1) and measure.
- **With the two-phase transport**, the window queue runs phase 1 in an
  xrate worker, sends the job to the GPU, then runs phase 2 in an xrate
  worker. With JSPI it is a single run per window.
- **Windows.** GPU emissions remove most of the time cost of larger
  windows, but not the memory cost (see below), so windowing stays. For a
  COVID genome (30 kb) it is required.
- **Analysis framework.** An analysis declares that it can use precomputed
  emissions. The runner decides per run (GPU available? JSPI? training?)
  and records which engine was used, so that results can say so.

## Fallbacks

- If there is no WebGPU, no adapter, or the adapter is a fallback
  (`adapter.isFallbackAdapter`, or `info.architecture === 'swiftshader'`),
  use xrate's own CPU emissions. SwiftShader is slower than xrate's CPU path
  (12–19 µs per pair emission on 4 threads, against 8.9 µs native on one
  thread with `-fp`).
- If a device is lost or a dispatch fails, rerun that window on the CPU.
- If the browser has no JSPI, use the two-phase transport for annotation
  and the CPU for training.

## Precision

The kernel works in f32 and rescales each node by a power of two, so
underflow is not an issue. Against exact (double, probability-space)
values, the largest errors in the test set are:

| Case | Max error (nats) |
| --- | --- |
| XDecoder | 1.2e-4 |
| Protein, 58 sequences | 6.1e-5 |
| Pfold on 37 sequences | 4.4e-5 |
| Codons | 3e-6 |

xrate's *default* log-space emissions are much less exact, because
`NatsPSum` uses a lookup table: up to 0.04 nats on XDecoder (8 sequences),
0.13 on Pfold (37) and 0.25 on the protein case (58). With exact
emissions, XDecoder's CYK parse differs from the default in 25 and 27 of
200 columns of its `#=GC` lines.

f32 can break near-ties in CYK differently. The codon preset on
`tests/data/tree.stk` has two parses with the same score to 0.001 bits, and
the WebGPU tables pick the other one. Posterior-based outputs (wiggles,
`--postprob`) don't have this problem: their differences were at most 1.3e-9.

## Testing

All of the following run here, without a GPU:

- **xrate as reference.** `webgpu/harness/xrate-emitjob` (C++, linked with
  libxrate, native or wasm) writes a job and xrate's own `fill_up` values for
  every signature and item, in log space and with `Fast_prune`. It also
  spot-checks that left and right signatures really don't depend on the
  other end.
  - `webgpu/test/cases.txt` lists 27 cases. Between them they cover:
    - 4, 8, 16, 20 and 64 chain states, and hidden classes;
    - irreversible, hybrid and parametric chains;
    - context (dinucleotide and CpG) and complement;
    - left, right and pair signatures, and a fold envelope;
    - all three gap modes, ambiguity codes, internal-node rows, all-gap
      columns and unattached rows.
  - The wasm build of the harness writes the same jobs, apart from
    relative differences of up to 6e-6 in a few matrix entries (a different
    libm), and its reference passes the oracle.
- **Oracle** (`node test/check.mjs`): matches xrate's `Fast_prune` values
  to 1e-9 (actually ≤ 1.7e-13) on all cases except `unattached`, where xrate
  is wrong (below).
- **WebGPU under Node.js** (`--backend=webgpu`, Dawn on SwiftShader) and
  **in Chromium** (`test/browser.mjs`, on the main thread and in a Worker):
  all cases within 2e-3 + 2e-5·|value| nats.
- **End to end** (patched xrate): `-emission-job`, then
  `compute-tables.mjs`, then `-emission-tables`, compared with `xrate -fp`:
  - XDecoder, Pfold, gappy Pfold, protein and CpG: identical `#=GC` lines,
    and wiggles within 1.3e-9.
  - Codon: the tie described under [Precision](#precision).
- **JSPI** (`webgpu/jspi/run.mjs`): Node.js 24 and Chromium.
- **CI.** Playwright's Chromium includes SwiftShader, so `browser.mjs` can
  run in CI. The jobs and references could be stored as golden files,
  subby-style, so that CI needs no native xrate build. All 27 cases come to
  17 MB of JSON, most of it two cases (ny-phylohmm, xdecoder); they compress well, or
  could be trimmed.

## Measurements

All native, on this machine (4 cores, no GPU), XDecoder on 8 sequences
(15 nodes), unless stated otherwise.

| | 200 cols, `-l 60` | 2,000 cols, `-l 120` |
| --- | --- | --- |
| xrate now (log-space emissions) | 4.9 s | 156 s (4,000 cols: 461 s) |
| xrate with the three DP fixes (CPU emissions) | — | 98 s, same output |
| phase 1: parse, write job | 1.4 s | 1.7 s |
| emissions, JS oracle (f64, one thread) | 3.7 s | 87 s |
| emissions, WebGPU on SwiftShader (CPU, 4 threads) | 3.7 s | 31 s |
| phase 2: xrate with tables | 2.3 s | 79 s |
| phase 2 with the three DP fixes | — | 14 s (644 MB peak) |

The JS and SwiftShader figures include Node.js start-up and shader
compilation.

Per emission:

| Engine | Time per emission |
| --- | --- |
| xrate, log space | 15.7 µs (pair, 8 sequences); 77–81 µs (pair, Pfold on 37 sequences) |
| xrate, `-fp` | 8.9 µs and 21 µs on the same two cases |
| xrate as wasm in Node.js | 101 µs and 22 µs on Pfold/Purine (log space and `-fp`) |
| JS oracle | 31 µs per pair, 3 µs per left (8 sequences) |
| WebGPU on SwiftShader | 12.3 µs (200 columns); 19.2 µs over 11M emissions (10,000 columns, `-l 120`: 210 s, 600 MB) |

**Expected real-GPU time** (an estimate; nothing was measured on a GPU). A
10,000-column XDecoder run at `-l 120` has 10.8M pair emissions. Each takes
14 branches × 16 × 16 multiply-adds, about 77 GFLOP in all, plus leaf setup
and 44 MB of results. The kernel is bound by workgroup memory and barriers,
so assume 5–10% of peak:

| GPU | Expected time |
| --- | --- |
| Discrete GPU (10–40 TFLOPS f32) | 0.02–0.15 s |
| Integrated laptop GPU (1–4 TFLOPS) | 0.2–1.5 s |
| For comparison: xrate's CPU emissions now (2 × 10.8M × 15.7 µs, plus the left states) | about 6 minutes |
| For comparison: per-signature CPU emissions with `-fp` | about 1.6 minutes |

**The DP after emissions.** Phase 2 at 2,000 columns spent its 79 s in
Outside (`ECFG_outside_matrix::fill`) and in `make_wiggle`, according to
stack samples. Three fixes, each giving byte-identical output, brought it
to 14 s:

1. `ECFG_envelope::get_bif_outl` and `get_bif_outr` scanned every start
   (respectively every end) of the sequence for every subsequence. That is
   O(N) per call and O(N²·L) per Outside fill. The code had a TODO saying
   so. Restricting the scan to the envelope makes it O(L): 79 s → 33 s.
2. `ECFG_outside_matrix::fill` rebuilt both bifurcation lists for every
   state of every subsequence, even states that are not bifurcation
   children. Its comment says "criminally inefficient… if gprof confirms
   this". Building the lists only for bifurcation children, once per source
   subsequence: 33 s → 19 s.
3. `ECFG_scores::make_wiggle` evaluated each component's weight (a
   parametric function) for every subsequence, and recomputed the same
   posterior for every track that used it. Evaluating weights once and
   caching posteriors per subsequence: 19 s → 14 s.

**Is a 10 kb genome practical?** xrate today is not linear in the
alignment's length. It took 156 s at 2,000 columns and 461 s at 4,000,
which fits 0.041·N + 1.9e-5·N² seconds; the quadratic part is the envelope
loops above. Extrapolating to XDecoder at `-l 120` on 10,000 columns,
natively (the fixed versions are linear):

| Configuration | Time |
| --- | --- |
| xrate now | about 38 minutes |
| DP fixes, with today's emissions | about 8 minutes (98 s at 2,000 columns) |
| DP fixes plus per-signature `-fp` CPU emissions | about 3 minutes |
| DP fixes plus GPU emissions | about 70 s plus the GPU time |

WebAssembly adds roughly 1.5–2× to the CPU parts. **Memory is the
remaining limit.** Peak memory was 644 MB at 2,000 columns and 948 MB at
4,000, i.e. about 0.15 MB per column plus 340 MB, or roughly 1.9 GB at
10 kb. That is at or beyond what one browser worker can have (wasm32
memory is capped at 2–4 GB), so windows stay. The DP keeps
several subsequences × states matrices of doubles (CYK, Inside, Outside,
emissions). Storing emissions per signature instead of per state, and the
matrices as floats, would roughly halve that. That is separate work.

## xrate issues found along the way

- **Unattached rows are scored wrongly** (`ECFG_EM_matrix::fill_up`). The
  scratch vectors `ll_row` and `prob_row` are never cleared, and `init_row`
  writes only the observed symbols' entries. A row's contribution therefore
  depends on earlier calls: log 0.25, then log 0.5, then log 0.75, then 0.
  The fix is to zero `prob_scratch` (and `ll_scratch`) before each
  `init_row`, in `fill_up` and `fill_down`. The test case `unattached`
  records this as a known difference.
- **Log-space emissions are inexact** (lookup-table `NatsPSum`): up to
  0.25 nats per emission (see [Precision](#precision)). For annotation,
  probability-space pruning with rescaling (what `Fast_prune` does, plus
  rescaling) would be both faster and exact.
- **XDecoder's parameters are not normalized.** The `PP` pgroup sums to
  1.000431 and the null-model groups to about 1.0003–1.0005. With `-fp`,
  each emission that comes out slightly positive gets a "positive emit
  log-likelihood" warning: 23,565 of them for 200 columns at `-l 60`.
- The O(N²·L) envelope loops and the Outside and wiggle inefficiencies
  above.

## Milestones

0. **CPU emissions per signature** (in ecfgdp, independent of the GPU).
   Compute each left or right signature once per column and each pair
   signature once per subsequence, in probability space with rescaling, and
   copy the results in with `use_tables`. Fix the unattached-row bug. That
   is 3.5× fewer prunings on XDecoder, each about 1.8× cheaper, in every
   build.
1. **DP fixes**: the three above (patch tested; `make test` passes).
2. **Two-phase transport in the web runner**: the `-emission-job` /
   `-emission-tables` patch, a binary table format, the GPU worker, feature
   detection and the CPU fallback. Annotation only.
3. **JSPI build variant** with the in-process hook (heap views, no JSON),
   which also serves training's E-step.
4. **Measure on real GPUs** (at least one discrete and one integrated) and
   tune: items per workgroup, ordering items for cache locality, chunking
   very large jobs, streaming the readback, perhaps subgroups.
5. *(Optional)* GPU `fill_down` for training, following subby's
   eigensubstitution counts; native GPU through Dawn or wgpu-native using
   the same WGSL.

## Open questions

- Is a JSPI-only in-process path acceptable for the browser, with the
  two-phase path elsewhere?
- Precision policy. GPU f32 emissions are closer to the exact values than
  xrate's default log space, but they can break CYK ties differently from
  `-fp`. Should results say which engine produced them?
- Should annotation switch its default to probability-space emissions
  (with rescaling)? They are faster and exact, and would make CPU and GPU
  results agree.
- Should the unattached-row bug and XDecoder's pgroup normalization be
  fixed now? Both change existing outputs.
