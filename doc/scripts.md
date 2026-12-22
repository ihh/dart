# Scripts

The repository includes Perl scripts and modules, in `perl/`, and a Python
package, in `python/`, for preparing input for `xrate`, inspecting its
output and building grammars programmatically. They are not needed to run
`xrate`. This page describes each of them. The test-suite helper
`tests/tools/numdiff.pl` is described in the [tests README](../tests/README.md).

## Contents

- [Running the Perl scripts](#running-the-perl-scripts)
- [Alignment tools](#alignment-tools): `fasta2stockholm.pl`,
  `stockholm2fasta.pl`, `colorstock.pl`, `windowlicker.pl`
- [Grammar tools](#grammar-tools): `compareParams.pl`, `copyparams.pl`,
  `toParams.pl`, `visualizeRates.pl`
- [Log viewer](#log-viewer): `dartlog.pl`
- [HSM format tools](#hsm-format-tools): `hsm2xgram.pl`, `xgram2hsm.pl`,
  `old_xrate.pl`
- [Web interface prototype](#web-interface-prototype): `xratecgi.pl`
- [Perl modules](#perl-modules)
- [Python package](#python-package)

## Running the Perl scripts

The scripts need Perl 5 and no modules from CPAN, except where noted. They
find the modules in `perl/` themselves, so they can be run from any
directory, for example from the top of the repository:

```sh
perl/stockholm2fasta.pl tests/data/tree.stk
```

Several scripts run `xrate`. Unless stated otherwise they run it as
`xrate`, so put `bin/` on your `PATH` first:

```sh
export PATH=$PWD/bin:$PATH
```

To use the modules from your own scripts, add `perl/` to Perl's search
path:

```sh
perl -I perl -MStockholm::Database -e \
  'print Stockholm::Database->from_file("tests/data/tree.stk")->[0]->get_gf("NH")'
```

## Alignment tools

### fasta2stockholm.pl

```text
fasta2stockholm.pl [<gapped FASTA alignment file(s)>]
```

Converts aligned FASTA to Stockholm, writing one alignment per input file
(standard input if none is given). Sequences keep their input order. The
script stops with an error if the sequences are not all the same length or
if a name is repeated. Use it to prepare FASTA alignments for `xrate`,
which does not read FASTA (see [file formats](formats.md#fasta)).

### stockholm2fasta.pl

```text
stockholm2fasta.pl [-g] [-s] [-c <cols>] [<Stockholm file(s)>]
```

Converts Stockholm alignments to FASTA, ignoring all markup. By default
gaps (`-` and `.`) are removed; `-g` keeps them. `-c` sets the line length
(default 50). Use `-s` to sort the sequences by name: without it, the order
is that of a Perl hash, which is effectively random.

### colorstock.pl

```text
colorstock.pl [options] <Stockholm file>
```

Displays an RNA alignment with ANSI terminal colours (or HTML, with
`-html`), colouring each unbroken stem of the consensus secondary structure
(`#=GC SS_cons`, or the tag given by `-gc`) and highlighting columns with
compensatory mutations. Other options restrict the colouring to
covariant columns (`-cov`) or canonical base pairs (`-can`), highlight a
sequence (`-inv SEQ`) or its differences from the others (`-diff SEQ`,
`-ref SEQ`), set the line width (`-cols N`), page the output through `less`
(`-less`), or print only a summary:

```sh
perl/colorstock.pl -summ data/xrate/Purine.stock
```

```text
104 columns, 22 paired, 21 covariant; 3 stems
```

Run `perldoc perl/colorstock.pl` for the full description.

### windowlicker.pl

```text
windowlicker.pl [options] [<Stockholm file>] [-- <xrate options>]
```

Runs `xrate` on sliding windows of a long alignment, passing the options
after `--` to `xrate`, and merges the results. Options set the region
(`-s`, `-e`), window size (`-w`, default 200) and step (`-d`, default half
the window), the strand (`-dir f`, `r` or `fr`; reverse-strand windows are
reverse-complemented), and a reference sequence (`-r NAME`). The
reference sequence's coordinates are used in GFF and wiggle output
(`-gff FILE`, `-wig FILE`); windows in which it is too gappy (`-g`) or has
too little sequence complexity (`-b`) are skipped, and `-slice` removes the
columns in which it has gaps. `-terse` omits the sequences from the output and `-cat` prints
the windows without running `xrate`. It runs `$DARTDIR/bin/xrate`, or
`bin/xrate` relative to the script if `DARTDIR` is not set (`-x PATH`
overrides this). For example:

```sh
perl/windowlicker.pl -w 50 -d 50 -terse data/xrate/Purine.stock -- -g grammars/pfold.eg -s
```

The script has no `-h` option; any unknown option prints the usage
message.

## Grammar tools

These scripts read and write grammar files with the `PhyloGram` module.
`copyparams.pl` and `toParams.pl` run `xrate` to lay out their output
grammars; if `xrate` is not on the `PATH`, the output is written on one
line.

### compareParams.pl

```text
compareParams.pl <grammar files>
```

Lists every parameter defined in any of the grammar files, with its value
in each, as S-expressions:

```text
((param piA) ((file grammars/hky85.eg) (def .25)) ((file grammars/2rate_hky85.eg) (def .25)))
```

### copyparams.pl

```text
copyparams.pl [-e <regexp>] <source-grammar> <dest-grammar>
```

Copies parameter values from one grammar to another and prints the
result, for example to start training from values estimated with a
different grammar. Only parameters already defined in the destination
grammar are copied; `-e` restricts the copy to parameters whose names match
a Perl regular expression. Skipped parameters are listed on standard error.

### toParams.pl

```text
toParams.pl [--const] [--symmetric] <grammar file>
```

Converts the numeric initial probabilities and rates of each chain into
named parameters (in `pgroup` and `rate` blocks, or `const-pgroup` and
`const-rate` with `--const`) and makes the chains `parametric`. With
`--symmetric`, complementary states and substitutions share parameters,
making the model strand-symmetric. The grammar is written to standard
output.

### visualizeRates.pl

```text
visualizeRates.pl <grammar or .dat files> [options]
```

Draws "bubble plots" of a chain's initial distribution and substitution
rates, as PostScript (or Encapsulated PostScript with `--toeps`), for
nucleotide, dinucleotide, codon and amino-acid chains. Options choose the
chain (`-ch`), colour scheme (`-c`), scaling and codon ordering; `-h` lists
them. It needs MetaPost (`mpost`), LaTeX and `dvips`, plus `ps2epsi` and
`eps2eps` for `--toeps`, and writes temporary files (`tmp`, `bubbles.*`)
in the current directory. If these programs are missing, it reports that
it created the output file although it did not.

Rates written as expressions are evaluated the way `xrate` evaluates them
(`PFunc_builder::init_pfunc`): terms side by side and `*` both multiply, `+`
sums, `/` divides by the next factor only, `(const x)` is the value of `x`,
and `(x ^ n)` is a power. `tests/tools/test-chaindat.pl` checks this, and
`make test` runs it.

The [web page](../web/README.md#rate-matrices) draws the same plots as SVG
in the browser, from a grammar xrate has just trained, with no MetaPost or
LaTeX; `web/bubble-plot.js` can be used on its own to draw a rate matrix
in another page.

## Log viewer

### dartlog.pl

```text
dartlog.pl [options] [<log file(s)>]
```

Displays `xrate` log files with colours, and optionally with the source
file and line (`-fl`), date and time (`-dt`), level (`-lev`) and tags (`-tag`) of
each message; `-f` turns all of these on. Messages can be filtered by level
(`-min`) and tag (`-skip`, `-show`). Output goes through `less` unless
`-cat` or `-tail` is given. The metadata come from the XML stamps that
`xrate` adds to each message in a log file (`-logfile`) or, with
`-logtime`, on standard error; without them only the messages are shown.
See [logging](xrate.md#logging).

## HSM format tools

HSM is the plain-text rate-matrix format of earlier DART programs: a line
with the number of hidden classes and the alphabet size, a line of tokens,
the equilibrium distribution, then the rate matrices.

### hsm2xgram.pl

```text
hsm2xgram.pl [<HSM file>]
```

Converts an HSM file (or standard input) to a grammar file with one chain.

### xgram2hsm.pl

```text
xgram2hsm.pl <grammar file>
```

Converts a grammar with a single chain over single tokens, with numeric
rates, to HSM format. It fails on parametric chains.

### old_xrate.pl

```text
old_xrate.pl [-i <HSM file>] [-irrev] [-c <classes>] <xrate options and alignments>
```

Trains a substitution model with `xrate` and prints it in HSM format,
emulating an older version of `xrate`. The starting model is the `rev`
preset, the `irrev` preset (`-irrev`), the `aa`, `aa2`, ... preset for
the given number of classes (`-c`), or a model read from an HSM file
(`-i`). It needs `xrate`, `hsm2xgram.pl` and `xgram2hsm.pl` on the `PATH`,
and writes `tmp-input.eg` and `tmp-output.eg` in the current directory.

## Web interface prototype

### xratecgi.pl

A CGI script that offers tree estimation, annotation and training with
`xrate`, and loading, saving and uploading of alignments and grammars,
through a web form. It is an unfinished prototype: the tree and bubble-plot
drawing tasks are not implemented, the paths of the web server and of
DART (default `/Users/yam/dart` unless `DARTDIR` is set) are hard-coded,
and it does not check its input carefully enough for a public server. It
needs the `CGI` Perl module, which is no longer part of the Perl core
distribution (install it from CPAN). For a browser interface, see
[WebAssembly](WebAssembly.md).

## Perl modules

| Module | Purpose |
|---|---|
| `DartSexpr` | Parse, query, modify and print S-expressions, such as grammar files |
| `PhyloGram` | Grammar files: build and edit grammars, find chains and parameters (`all_chains`, `find_chain`, `param_hash`), and run `xrate` to train (`train`), annotate (`annotate`) or lay out (`tidy_string`) them |
| `PhyloGram::Chain` | Markov chains within a `PhyloGram`: initial probabilities, rates, scaling |
| `PhyloGram::Dna`, `PhyloGram::Protein` | Empty grammars with a DNA or protein alphabet |
| `Stockholm` | One Stockholm alignment: read, write and edit rows and markup |
| `Stockholm::Database` | A file of Stockholm alignments (an array of `Stockholm` objects) |
| `Newick` | Rooted trees in Newick format |
| `Bubbles`, `ChainDat` | Drawing code for `visualizeRates.pl` |

`DartSexpr`, `PhyloGram`, `PhyloGram::Chain`, `Stockholm`,
`Stockholm::Database` and `Newick` have POD documentation
(`perldoc perl/PhyloGram.pm`); some examples there refer to files that are
not in this repository. For example, to list a grammar's parameters:

```sh
perl -I perl -MPhyloGram -e \
  'print join(" ", sort keys %{PhyloGram->from_file("grammars/hky85.eg")->param_hash}), "\n"'
```

Known problems:

- `PhyloGram::find_chain` looks for `terminal` declarations, but grammars
  written by `xrate` (including the result of `train`) use the short form
  `term`, so it fails on them.
- `PhyloGram::estimate_missing_trees_by_nj` and
  `estimate_branch_lengths_by_em` pass options (`--tree`, `--branches`)
  that `xrate` no longer accepts; `xrate` exits with an error and the
  alignment database is left empty.

## Python package

`python/XGram` is a Python interface to `xrate`, written by Andreas Heger:

- `XGram.Parser` and `XGram.Lexer` parse grammar files into the objects of
  `XGram.Model` (grammars, chains, rules, parameters, alphabets).
- `XGram.Generator` writes them back as grammar files;
  `XGram.Generator.Prebuilt` builds common models (DNA, codon, RNA,
  protein family and protein site models).
- `XGram.XGram` runs `xrate` to annotate, train or build trees, and parses
  the results; `XGram.Run` holds the per-iteration training results.
- `XGram.Utils` has helpers for alignments.
- `XGram/data` has example alignments and grammars, `XGram/test` example
  scripts and `XGram/Tests` unit tests.

The package was written for Python 2 (2.4 or later) with PLY and BioPython.
It does not run under Python 3, and it uses `Bio.Alphabet`, which was
removed from BioPython in version 1.78, so it needs an old Python 2
installation. It also predates the renaming of the program: the
executable defaults to `xgram`, so set it explicitly, and the
`buildTree` method passes `--tree`, which `xrate` no longer accepts:

```python
from XGram.XGram import XGram
xgram = XGram()
xgram.mExecutable = "/path/to/dart/bin/xrate"
```

`setup.py` installs the package with `distutils`; it includes
`XGram.test` but not `XGram.Tests`.
