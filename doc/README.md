# xrate documentation

- [Tutorial](tutorial.md): building models step by step, from Jukes-Cantor
  to a gamma-distributed rate-class phylo-HMM
- [The xrate program](xrate.md): what it does, its options, common tasks
- [Grammar format](grammar-format.md): the grammar language
- [Macros](macros.md) in grammar files
- [Scheme](XrateScheme.md) in grammar files
- [Grammar catalogue](grammars.md): the grammars in `grammars/`
- [EM theory](EM-theory.tex): the expected-complete-data-likelihood (EM)
  derivation for a rate matrix on a tree, from the sufficient statistics to
  the M-step for each parameterization (LaTeX; `make doc`)
- [Scheme review](scheme-review.md): where the macro layer and embedded
  Scheme meet badly, and what could change without breaking existing grammars
- [EM convergence](EM-convergence.md): how many rounds training takes, what
  the stopping options do, and why there is no acceleration step
- [EM audit](EM-audit.md): whether each parameter update really maximizes the
  expected complete-data log-likelihood, with the derivations and measurements
- [File formats](formats.md): Stockholm, Newick, GFF, wiggle
- [Scripts](scripts.md): the Perl and Python scripts in `perl/` and `python/`
- [WebAssembly](WebAssembly.md): xrate in Node.js and web browsers; see also
  the [web page](../web/README.md) and the [JBrowse plugin](../jbrowse/packages/plugin-xrate/README.md)
- [WebGPU](WebGPU.md): design for computing xrate's phylogenetic emissions on
  a GPU from the WebAssembly build, with a [prototype](../webgpu/README.md)
- [Windowing](Windowing.md): when running a long alignment in overlapping
  windows changes the answer, and by how much
- [Memory](memory.md): what the SCFG dynamic programming spends its memory on,
  and the streaming and checkpointed fills that cut it, with the measurements

The repository's [README](../README.md) describes how to build xrate, and
[tests/README.md](../tests/README.md) the tests.
