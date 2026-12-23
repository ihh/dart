# xrate tests

```sh
make test              # build xrate, then run all the tests (about a minute)
make test TESTS=scheme # run only the tests whose names contain "scheme"
make test-wasm         # run the tests on the WebAssembly build (Node.js)
make check-gc          # Scheme tests with garbage collection on every allocation
```

`make test` first runs the C++ unit tests of the Scheme interpreter
(`tests/unit/test_scheme.cc`), then `tests/run-tests.pl`, which runs xrate
on test inputs and checks the results. The runner can also be used directly:

```sh
tests/run-tests.pl                          # all tests, using bin/xrate
tests/run-tests.pl regression/pfold xrange  # tests whose names contain these
tests/run-tests.pl --xrate "node bin/xrate.js"
tests/run-tests.pl --list                   # list the tests
tests/run-tests.pl --update regression      # store new expected outputs
```

Each test's files (the command, standard output and error, and any output
files) are left in `tests/output/SUITE/TEST/`. The exit status is 0 if every
test passed.

## Test suites

| Suite | What it tests | Files |
|---|---|---|
| `scheme` | The Scheme language available in grammars: R7RS, libraries, xrate's codon library, and xrate's own procedures (alignments, trees, training) | `scheme/*.eg` |
| `regression` | xrate commands (annotation, training, tree estimation, presets, errors), compared with stored outputs | `regression/cases`, `regression/expected/` |
| `grammars` | Loading and macro-expanding every grammar in `grammars/`, with and without an alignment | `grammars/expected.txt` |
| `xrange` | Training on simulated alignments: the trained rates must fall in given ranges | `xrange/` |
| `simulation` | Training on simulated alignments: expected substitution counts and trained parameters must agree with the simulation | `simulation/` |
| `analyses` | The analysis grammars (`grammars/analyses/`) on alignments simulated with `xrate --simulate`: the analysis must recover the simulated annotation and parameters | `tools/validate-analysis.pl` |

### scheme

Each `tests/scheme/NAME.eg` is a grammar file whose `&scheme-discard`
blocks load `tests/scheme/check.scm` and make checks such as

```scheme
(check "integer division" (quotient 7 2) 3)
(check-approx "ln-gamma" (ln-gamma 5) (log 24))
(check-error "car of a number" (car 5) "not a pair")
(check-summary)
```

Each check prints `ok - NAME` or `not ok - NAME: details`; `check-summary`
makes xrate exit with an error if any check failed. The files end by
including `tests/scheme/minimal.eg`, a minimal grammar, because xrate needs
one to run. A line `;; xrate-args: ARGUMENTS` changes xrate's arguments
(default: `-noa -x $OUT/expanded.eg`, with no alignment).

### regression

Each line of `tests/regression/cases` is a test:

```
NAME | ARGUMENTS | EXIT STATUS | REGEX THAT STANDARD ERROR MUST MATCH
```

The last two fields are optional (the default exit status is 0); `$OUT` in
the arguments is the test's output directory. Every file in
`tests/regression/expected/NAME/` must match the file of the same name that
the test produced (`stdout` is the standard output), and every non-empty
file the test produced must have an expected version. Standard error is not
compared, apart from the regular expression.

### grammars

Every grammar in `grammars/` is run with `-x` (write the macro-expanded
grammar) and no alignment, and again with `tests/data/tree.stk` (so that
tree-dependent macros such as `&foreach-node` are expanded). The exit status
and a fingerprint of the expanded grammar (see below) are compared with
`tests/grammars/expected.txt`. Some grammars are expected to fail: the
grammar templates in `grammars/generators/`, grammars that need an
alignment, and a few with errors (see the `exit=1` lines).

### analyses

`tests/tools/validate-analysis.pl` validates each analysis grammar by
simulation: it simulates an alignment from the grammar with known
parameters (`xrate --simulate`, with a fixed seed), runs the analysis as an
application would (training the neutral or M0 model first, filling in the
grammar's `&define`s, then training and annotating), and measures what is
recovered: the accuracy of the annotation, the area under the ROC curve of
the wiggle tracks, and the error of the estimated parameters. The tests run
it with `--size small --check` (alignments of 150–1000 columns, a few
seconds each), which fails if a measure is worse than a threshold in the
script; `--size large` runs the bigger validation described in
[../doc/grammars.md](../doc/grammars.md#analysis-grammars):

```sh
tests/tools/validate-analysis.pl --size large --out /tmp/validation all
```

`tests/tools/em-audit.py` is a related but separate tool, not part of
`make test`. It checks whether each of xrate's parameter updates really
maximizes the expected complete-data log-likelihood, by running one E-step
at a time (`xrate -t OUT.eg -mr 1`), reading the expected counts back out of
`OUT.eg`, and comparing xrate's M-step with the exact maximizer computed
from the same counts. It needs only Python 3 and a built `bin/xrate`:

```sh
tests/tools/em-audit.py                  # all experiments, a couple of minutes
tests/tools/em-audit.py rind             # or: irrev rev rind pi groups updaterates ell
```

[../doc/EM-audit.md](../doc/EM-audit.md) records what it found, and
[../doc/EM-theory.tex](../doc/EM-theory.tex) derives the mathematics it
audits against.

`tests/tools/check-latex.py` checks a LaTeX source for the errors a compiler
would catch — unbalanced environments, braces and maths delimiters,
references to undefined labels, citations of absent bibitems, and undefined
control sequences — so that `doc/EM-theory.tex` can be edited where no LaTeX
toolchain is installed. It needs only Python 3, so `make test` runs it; its
vocabulary of known commands covers base LaTeX and the packages
`doc/EM-theory.tex` loads (`amsmath`, `amssymb`, `amsthm`, `geometry`,
`hyperref`), so a new package's commands have to be added to the `KNOWN`
list in the script alongside the `\usepackage` line.

```sh
make doc-test                                     # or, directly:
tests/tools/check-latex.py doc/EM-theory.tex
tests/tools/check-latex.py --pedantic doc/EM-theory.tex   # also unused labels
```

`make doc` builds the PDF, and reports what to install if `pdflatex` is
not on the path. Nothing else in the build needs LaTeX.

### xrange and simulation

These train grammars on alignments simulated from known models, and check
that the trained parameters are close to the true ones.
`tests/xrange/NAME.stockholm` gives xrate's options in a `#=GF CC xrate`
line, and `NAME.xrange` gives a range `MIN:MAX` for each entry of the
trained rate matrix, as printed by `perl/xgram2hsm.pl`.
`tests/simulation/check-recovery.pl` compares expected substitution counts
and trained parameters with the simulated ones, using tolerances given in
the grammar files (see the comments in the script).

## Windowing

Two tools under `tests/tools/` measure and predict the error that the
[JBrowse plugin's](../jbrowse/packages/plugin-xrate/README.md) overlapping
windows introduce. They are not part of any test suite; they are run by hand,
and [doc/Windowing.md](../doc/Windowing.md) records what they found.

`tests/tools/window-overlap.pl GRAMMAR` works out from the grammar alone how
much overlap a given tolerance needs: it expands the macros, classifies the
grammar (regular, context-free, context-dependent), and for a regular grammar
reduces it to a transition matrix over emitting states and reports its second
eigenvalue and its Birkhoff contraction coefficient.

`tests/tools/window-error.pl GRAMMAR ALIGNMENT` measures the error. With
`--mode edge` it cuts the alignment at several points and runs each prefix and
suffix on its own, reporting how much the results differ from the
whole-alignment ones against distance from the cut; with `--mode windows` it
reproduces the plugin's scheme end to end at several overlaps. It compares
wiggle tracks, `#=GC` annotation rows and base-pair posteriors.

```sh
tests/tools/window-overlap.pl --epsilon 0.01 grammars/analyses/*.eg
tests/tools/window-error.pl --rescale --out /tmp/w --mode edge --cuts 2000,4000 \
  grammars/analyses/conservation-acceleration.eg /tmp/sim.stk
```

## Comparing outputs

Numbers in outputs may differ slightly between compilers, platforms and the
WebAssembly build, so outputs are compared by `tests/tools/OutputCompare.pm`:
lines are split into numbers and text; the text must be identical, and
numbers must agree to a relative tolerance of 1e-4. The `(unix-time ...)`
that xrate writes into trained grammars is ignored. `tests/tools/numdiff.pl
EXPECTED ACTUAL` does the same comparison from the command line.

Outputs larger than 100 kB are stored as fingerprints rather than in full
(`FILE.fingerprint` in `regression/expected`, and all of
`grammars/expected.txt`): the number of lines, the md5 of the text with
every number replaced by `#`, the count of numbers, and three checksums of
their values, which must agree to within 1e-5 of the sum of their absolute
values. `tests/tools/numdiff.pl --fingerprint FILE` prints a fingerprint.

## Updating expected outputs

When a change to xrate changes its output on purpose, run the affected tests
with `--update`, which stores the new outputs of the regression and grammars
tests that ran as expected (with the right exit status), and review the
changes with `git diff` before committing. Tests that fail in other ways
must still be fixed.

## Test data

`tests/data/` holds small alignments, trees and grammars:

| File | Contents |
|---|---|
| `tree.stk` | 4 DNA sequences (46 columns) with a tree: the main test alignment |
| `codon.stk` | 4 coding sequences (15 codons) with a tree, for codon models |
| `small.stk` | 4 sequences with GF, GS, GR and GC annotations, for the Scheme API |
| `tiny.stk` | an alignment whose rows include internal nodes (wildcards), with a tree in an `NJ` tag |
| `notree.stk` | an alignment with no tree, for neighbor-joining |
| `dualstrand.stk`, `bp.stk` | pairs of alignments, each the reverse complement of the other, for the strand-symmetric `grammars/ncRnaDualStrand.eg` |
| `hybrid.eg`, `hybrid.stock` | a grammar with hybrid chains, and an alignment for it |
| `bug1.eg`, `bug1.stock` | an irreversible-substitution grammar that once crashed xrate during training |
| `dummy.stock` | a one-column alignment |
| `tree.nh`, `tree4.nh`, `tree12.nh` | Newick trees (two leaves; the tree of `tree.stk`; 12 mammals, with every node named) for simulation (`-sim`) |
| `Short-Purine.mul`, `sane.stk`, `invrep.stk`, `dinuc.stk`, `bigtree.nh`, `newexample.eg` | further examples, not used by the tests |

`data/xrate/` (used by some regression tests) holds two larger example
alignments, `Purine.stock` (an Rfam RNA family) and `Lysine.stock`.

## The viral corpus

`data/viral/` holds the genomes the JBrowse analyses run on, and four tools
under `tests/tools/` build it. None is part of a test suite; each writes into
`data/viral/` and is run when the corpus needs rebuilding. Each is
deterministic: accessions are pinned, and re-running gives the same bytes.

| tool | writes | what it does |
|---|---|---|
| `fetch-viral.sh` | `data/viral/*.{fa,gbk}` | the reference genomes, from NCBI `eutils` |
| `fetch-viral-sets.sh` | `data/viral/sets/*.fa` | the comparative sets, from the accessions pinned in `sets/accessions.tsv` |
| `gbk-to-gff3.py` | `data/viral/annotations/*.gff3` | the CDS features of each reference, which make the aligner's gap penalties frame-aware |
| `align-viral-sets.sh` | `data/viral/alignments/*.stock` | each set aligned to its reference, with `third_party/nextclade-align` (`make aligner`) |

NCBI asks automated clients for a tool name, which the fetch scripts give; no
contact details are sent.

```sh
tests/tools/fetch-viral.sh
tests/tools/fetch-viral-sets.sh
python3 tests/tools/gbk-to-gff3.py --out-dir data/viral/annotations data/viral/*.gbk
make aligner && tests/tools/align-viral-sets.sh
```

`MIN_SEED_COVER` sets how much of a query seed matches must cover before it is
aligned; the default, 0.001, is explained in
`data/viral/alignments/README.md`.

## The grammar library

`tests/tools/grammar-library.py` writes `grammars/library.json`: the grammars
the JBrowse plugin offers for training. It runs `xrate -g G -x ... -noa
tests/data/tree.stk` over every grammar in `grammars/` and keeps those that
succeed and whose expanded grammar declares a grammar block, recording each
one's path, size, grammar names and alphabets; it prints the rest with the
error that stopped each, which should match
[doc/grammars.md](../doc/grammars.md#grammars-that-fail-to-load). Grammars
over 400 kB are left out, because the plugin fetches them over the network.

It is not part of a test suite. Run it with `make grammar-library` after
adding, removing or changing a grammar; the result is committed so that
building the plugin does not need `xrate`.
