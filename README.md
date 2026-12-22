# xrate

xrate analyzes multiple sequence alignments with *phylo-grammars*:
probabilistic models that combine a stochastic grammar (a hidden Markov
model or a stochastic context-free grammar) with continuous-time Markov
chains that model substitutions along a phylogenetic tree. With one
program, and a model written in a small grammar language, you can:

- **train** a model's rates and probabilities on alignments by EM;
- **annotate** alignments, for example with conserved regions, coding
  regions or RNA secondary structure, along with posterior probabilities;
- **estimate trees**: neighbor-joining trees and maximum-likelihood branch
  lengths under any model;
- **score** alignments, and reconstruct ancestral sequences.

Models range from point substitution models (Jukes-Cantor, HKY85, general
reversible, codon and amino acid models) to phylo-HMMs and phylo-SCFGs
with hidden rate classes and lineage-specific rates. Grammar files can use
macros, and Scheme code for models that are easier to compute than to
write out.

xrate runs on the command line, and, compiled to WebAssembly, in web
browsers: this repository includes a web page that runs it and a plugin
for the JBrowse 2 genome browser.

```sh
make
bin/xrate -g grammars/hky85.eg -t trained.eg tests/data/tree.stk
```

## Building

You need GNU make, a C++17 compiler (such as g++ or clang++) and a C
compiler. There are no other dependencies. The tests also need perl.

```sh
make            # bin/xrate
make test       # run the tests
```

`make DEBUG=1` builds an unoptimized binary with extra checks. Copy
`bin/xrate` wherever you like; it needs no other files.

Two source files are generated, by perl scripts in `tools/`, and committed:
`src/util/logtags.h`, the list of logging tags, and
`src/util/scheme_embedded.cc`, the Scheme files that are compiled into
xrate. If you add or remove a logging tag (a `CTAG` or `CLOG` statement), or
change one of those Scheme files, run `make generate` and commit the
results. `make test` checks that they are up to date.

The WebAssembly build needs the
[Emscripten SDK](https://emscripten.org); the web page and the JBrowse
plugin are built on it:

```sh
source /path/to/emsdk/emsdk_env.sh
make wasm       # bin/xrate.js (for Node.js) and bin/xrate-web.mjs (for browsers)
make web        # a static web site in build/web
make jbrowse    # the JBrowse plugins, in jbrowse/packages/*/dist (needs pnpm)
```

See [doc/WebAssembly.md](doc/WebAssembly.md).

The alignments the JBrowse analyses run on come from a separate aligner, in
`nextclade-align/`, which needs a [Rust](https://rustup.rs) toolchain and is
not part of the xrate build:

```sh
make aligner        # nextclade-align/target/release/align
make aligner-test   # its tests
make aligner-wasm   # the WebAssembly build the JBrowse plugin loads
```

See [nextclade-align/README.md](nextclade-align/README.md).

`aligner/` is a second, separate crate: a codon-aware pair HMM that aligns two
sequences and infers their reading frame in one dynamic program, rather than
scoring indels with frame-aware penalties as `nextclade-align` does. It is a
research prototype, not used by the plugin, and nothing else in the repository
depends on it:

```sh
make pairhmm        # aligner/target/release/aligner
make pairhmm-test   # its tests
```

See [aligner/README.md](aligner/README.md).

The JBrowse plugin offers a library of grammars for training. Which grammars
are in it is decided by running `xrate` over `grammars/`:

```sh
make grammar-library   # writes grammars/library.json
```

The file is committed, so building the plugin does not need `xrate`; run this
after adding or changing a grammar. See
[doc/grammars.md](doc/grammars.md#grammars-that-fail-to-load).

## Documentation

| Page | Contents |
| --- | --- |
| [doc/tutorial.md](doc/tutorial.md) | a tutorial: building models step by step, from Jukes-Cantor to a gamma-distributed rate-class phylo-HMM |
| [doc/xrate.md](doc/xrate.md) | the `xrate` program: what it does, its options, common tasks |
| [doc/grammar-format.md](doc/grammar-format.md) | the grammar language |
| [doc/macros.md](doc/macros.md) | macros in grammar files |
| [doc/XrateScheme.md](doc/XrateScheme.md) | Scheme in grammar files |
| [doc/grammars.md](doc/grammars.md) | the grammars in `grammars/`: what each one models and how to use it |
| [doc/formats.md](doc/formats.md) | file formats: Stockholm, Newick, GFF, wiggle |
| [doc/scripts.md](doc/scripts.md) | the Perl and Python scripts in `perl/` and `python/` |
| [doc/WebAssembly.md](doc/WebAssembly.md) | the WebAssembly build |
| [web/README.md](web/README.md) | the web page, bubble plots of rate matrices, and running xrate from JavaScript |
| [jbrowse/README.md](jbrowse/README.md) | the JBrowse 2 plugins |
| [nextclade-align/README.md](nextclade-align/README.md) | the aligner that makes the alignments, and how it was extracted |
| [aligner/README.md](aligner/README.md) | the codon-aware pair HMM: a research prototype that aligns and finds genes at once |
| [tests/README.md](tests/README.md) | the tests |

## Repository layout

| Directory | Contents |
| --- | --- |
| `src/` | the C++ source: `ecfg/` is xrate itself; the other directories are the libraries it uses (sequences, trees, rate matrices, dynamic programming, utilities) |
| `scheme/` | Scheme code built into xrate, including its standard library |
| `third_party/chibi-scheme/` | the Scheme interpreter, [chibi-scheme](https://github.com/ashinn/chibi-scheme) |
| `grammars/` | example grammars, and grammars from published papers |
| `data/` | example alignments |
| `perl/`, `python/` | scripts and libraries for working with xrate's files |
| `web/` | the web page |
| `jbrowse/` | the JBrowse 2 plugins |
| `tests/` | the tests |
| `tools/` | scripts used by the build |
| `doc/` | the documentation |

## History

xrate was written mostly by Ian Holmes, as one of the programs in DART, a
package of programs for probabilistic bioinformatics that also included
Handel, Stemloc and Evoldoer. This repository now contains xrate alone; the
other programs are in its history. Contributors of code to DART include
Sean Eddy, Graeme Mitchison, Robert Davies, Bill Bruno, Ian Holmes, David
MacKay, Gerton Lunter, Oscar Westesson, Pete Klosterman, Ariel Schwartz,
Robert Bradley, Andrew Uzilov, Yuri Bendaña, Sharon Chao, Kenny Duong,
Avinash Varadarajan, Lars Barquist, Andreas Heger and Gabriel Wu.

Earlier versions of xrate embedded the Guile Scheme interpreter. It now
embeds chibi-scheme, which is small enough to compile into the program,
including the WebAssembly build. Grammars written for the Guile versions
mostly work unchanged; see
[doc/XrateScheme.md](doc/XrateScheme.md#coming-from-guile).

If you use xrate, please cite:

> Klosterman PS, Uzilov AV, Bendaña YR, Bradley RK, Chao S, Kosiol C,
> Goldman N, Holmes I. XRate: a fast prototyping, training and annotation
> tool for phylo-grammars. *BMC Bioinformatics* 7:428 (2006).
> [doi:10.1186/1471-2105-7-428](https://doi.org/10.1186/1471-2105-7-428)

## License

xrate is dual-licensed: you may use it under the GNU General Public License,
version 2 ([LICENSE-GPL-2.0](LICENSE-GPL-2.0)), or the Apache License,
version 2.0 ([LICENSE-APACHE-2.0](LICENSE-APACHE-2.0)), at your option
(`GPL-2.0-only OR Apache-2.0`). It includes code from other projects, under
their own (permissive) licenses: chibi-scheme (BSD license,
`third_party/chibi-scheme/COPYING`), the Newmat matrix library by R. B.
Davies (`src/newmat`), randlib (`src/randlib`) and Henry Spencer's
regular-expression library (`src/util/Regexp.*`). Two optional tools are
under their authors' licenses only: the Python XGram package
(`python/XGram`, GPL version 2 or later) and `perl/Newick.pm` (Perl's
terms). [LICENSE](LICENSE) has the details. The JBrowse RNA visualization
plugins (`jbrowse/packages/plugin-rna-*`) are under the Apache License 2.0
alone, like JBrowse itself.
