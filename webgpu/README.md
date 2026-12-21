# WebGPU emissions for xrate (prototype)

A prototype of the design in [doc/WebGPU.md](../doc/WebGPU.md): computing
xrate's phylogenetic emission log-likelihoods (Felsenstein pruning for every
emitting state and subsequence) on a GPU, from JavaScript, for the
WebAssembly build of xrate and the JBrowse plugin.

xrate describes the work as an **emission job** (`src/ecfg/emitjob.h`): the
alignment's leaf vectors, the tree, each chain's per-branch transition
matrices and root priors, and one **signature** per distinct kind of emission
(which columns it reads, how they map onto chain states, gap handling). A
signature is *left* (reads only the subsequence's start), *right* (only its
end) or *pair* (both); a left or right signature is computed once per column,
a pair signature once per subsequence of the envelope. The engine returns a
table of log-likelihoods per signature, which xrate would use in place of its
own `fill_up` (the C++ hook is proposed in doc/WebGPU.md, not implemented).

## Layout

| Path | What |
| --- | --- |
| `src/job.js` | Reads an emission job (JSON) into typed arrays; the items (start, end) of each signature. |
| `src/oracle.js` | The reference engine: double precision, on the CPU, a line-by-line transcription of xrate's semantics. |
| `src/shader.js` | Generates the WGSL kernel for a signature shape. |
| `src/gpu.js` | `EmissionGPU`: the WebGPU engine (browser or Node.js). |
| `src/worker.js` | A dedicated Web Worker that owns the GPU device and computes jobs on request. |
| `src/compare.js` | Comparison with xrate's values. |
| `harness/` | `xrate-emitjob`, a C++ program linked with libxrate that writes a job and xrate's own emission values. |
| `test/cases.txt` | The test cases: grammars and alignments chosen to cover every feature of the job. |
| `test/make-jobs.sh` | Writes the jobs and reference values for the test cases. |
| `test/check.mjs` | Checks the oracle, or the WebGPU engine under Node.js, against xrate. |
| `test/browser.mjs` | Checks the WebGPU engine in headless Chromium, on the page and in a Worker. |
| `test/bench.mjs` | Times an engine on a job. |
| `test/compute-tables.mjs`, `src/tables.js` | Computes a job's emission tables and writes them in the format xrate reads (`ECFG_emission_job::read_tables`). |
| `jspi/` | A demonstration of the in-process transport: C++ (WebAssembly, with wasm exceptions) waiting for an asynchronous WebGPU computation through JSPI. |

## Running the tests

Build xrate and the harness, then write the test cases (into any directory):

```sh
make -j4                          # at the top of the repository
make -C webgpu/harness            # build/release/xrate-emitjob
webgpu/test/make-jobs.sh /tmp/xrate-cases
```

The oracle needs only Node.js (18 or later):

```sh
cd webgpu
node test/check.mjs /tmp/xrate-cases            # oracle vs xrate, to 1e-9
```

The WebGPU engine under Node.js uses the `webgpu` npm package (Google's Dawn):

```sh
npm install                                     # installs 'webgpu' (optional dependency)
node test/check.mjs --backend=webgpu /tmp/xrate-cases
```

Without a GPU, Dawn can run on SwiftShader, a CPU implementation of Vulkan,
if it is told where SwiftShader's Vulkan driver is, e.g.

```sh
VK_ICD_FILENAMES=/path/to/vk_swiftshader_icd.json node test/check.mjs --backend=webgpu /tmp/xrate-cases
```

(Chromium ships one: `chrome-linux64/vk_swiftshader_icd.json` next to the
`chrome` binary that Playwright installs.)

In a browser (Playwright's Chromium, headless, with `--enable-unsafe-webgpu`;
without a GPU, Chromium uses SwiftShader):

```sh
node test/browser.mjs /tmp/xrate-cases          # main thread and Worker
```

Each test prints, per case, the number of emissions compared and whether all
were within tolerance: 1e-9 for the oracle and 2e-3 + 2e-5·|value| nats for
WebGPU (single precision), against xrate's probability-space values
(`Fast_prune`). `VERBOSE=1` prints the largest difference per signature, and
the difference from xrate's default log-space values, which are less exact:
their sums use a lookup table (up to 0.25 nats off on a 58-sequence protein
alignment). The case `unattached` is a known difference, caused by a bug in
xrate (see doc/WebGPU.md).

SwiftShader runs on the CPU: times measured on it say nothing about GPU
speed. Shader compilation dominates the small cases (up to 17 s for Pfold's
73-node tree under Dawn, 3 s in Chromium); pipelines are cached per engine.

## Timing

```sh
xrate-emitjob -g ../grammars/XDecoder.eg -l 120 aln.stk -job big.job.json   # any job
node test/bench.mjs big.job.json --backend=oracle --kind=pair --limit=20000
node test/bench.mjs big.job.json --backend=webgpu --repeat=2
```

## The JSPI demonstration

```sh
source /path/to/emsdk/emsdk_env.sh
make -C webgpu/jspi                              # build/jspi/hook-demo.{mjs,wasm}
node webgpu/jspi/run.mjs                         # needs Node.js 24 (22 has an older JSPI API)
node webgpu/jspi/run.mjs --browser /tmp/xrate-cases xdecoder   # Chromium, real WebGPU engine
```

## Job format

`xrate-emitjob -job FILE` (C++: `ECFG_emission_job::write_json`) writes:

```
{ "format": "xrate-emission-job", "version": 1,
  "alphabet": { "size": A, "chars": "acgu", "complement": [..] },
  "columns": N, "rows": R,
  "leaf_prob": [R*N*A],          // (row*N + col)*A + sym: P(observed residue | sym), 1 for wildcards
  "gap": [R*N],                  // 1 if the alignment has a gap there
  "tree": { "nodes", "root", "branch_parent", "branch_child", "branch_length",
            "node2row", "unattached_rows" },      // branches in postorder; last is (-1, root)
  "chains": [ { "ecfg_chain", "states", "classes", "word_len",
                "trans": [nodes*S*S],   // per node: P(child state j | parent state i) on its branch
                "prior": [nodes*S] } ], // per node: equilibrium of the node's chain (the clique root's prior)
  "signatures": [ { "chain", "kind": "left"|"right"|"pair",
                    "l_context", "l_emit", "r_emit", "r_context",
                    "mul": [..], "comp": [..],  // per position: chain-state multiplier, complemented?
                    "gaps_ok", "wild_gaps", "states": [ecfg state names] } ],
  "state_signature": [..],       // per grammar state: its signature, or -1
  "envelope": { "max_subseq_len", "start": [..], "len": [..] } }
```

`-ref FILE` writes, per signature, xrate's values: indexed by start (left),
end (right), or envelope subsequence (pair), in log space (`values`) and,
with `-timefp`, in probability space (`values_fast_prune`); `null` where the
signature does not apply, `"-inf"` for impossible emissions.

## Feeding the tables back to xrate

`src/ecfg/emitjob.{h,cc}` can read tables back
(`ECFG_emission_job::read_tables`) and install them in a DP matrix in place
of xrate's own pruning (`use_tables`). xrate's command line does not expose
this yet: doc/WebGPU.md proposes options `-emission-job FILE` (write the job
and skip the DP) and `-emission-tables FILE` (read tables instead of
pruning). With those, the two-phase run is:

```sh
xrate -g grammars/XDecoder.eg -l 60 aln.stk -emission-job job.json
node webgpu/test/compute-tables.mjs --backend=webgpu job.json tables.txt
xrate -g grammars/XDecoder.eg -l 60 aln.stk -emission-tables tables.txt -wig out.wig
```

The table format is text:

```
xrate-emission-tables 1
signatures G
signature 0 left N+1
v v v ...          (log-likelihood per start column; -inf where impossible)
signature 1 pair SUBSEQS
v v v ...          (per envelope subsequence, in xrate's order)
...
```

Right signatures are indexed by end column (N+1 values). The values are the
emission log-likelihoods without annotation terms, which xrate adds.
