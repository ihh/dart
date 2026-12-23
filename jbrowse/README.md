# JBrowse 2 plugins

This directory is a [pnpm](https://pnpm.io) workspace of plugins for
[JBrowse 2](https://jbrowse.org/jb2/) (version 5 or later):

| Package | What it does |
| --- | --- |
| [plugin-xrate](packages/plugin-xrate/README.md) | runs xrate, compiled to WebAssembly, on multiple alignments in the browser, and shows its annotations as tracks |
| [plugin-rna-structure](packages/plugin-rna-structure/README.md) | draws RNA secondary structures of features that carry one |
| [plugin-rna-arcs](packages/plugin-rna-arcs/README.md) | serves RNA base pairs, from inline pairs, BEDPE files, or features with a dot-bracket structure, which JBrowse's mark display draws as arcs |
| [plugin-rna-dotplot](packages/plugin-rna-dotplot/README.md) | shows base-pair probabilities as a Hi-C-style triangle, from inline pairs, BEDPE files, or ViennaRNA dot plots |

The xrate analyses draw base pairs with the two RNA plugins when they are
installed; the RNA plugins do not need xrate.

[UPSTREAMING.md](UPSTREAMING.md) describes how the RNA plugins could move
into the jbrowse-components monorepo, and which of their
drawing JBrowse 5 does itself.

[DESIGN.md](DESIGN.md) describes where they are going: built-in analyses
(conserved and accelerated regions, lineage-specific acceleration, dN/dS,
RNA structure prediction) and, ultimately, XDecoder in the browser.

## Building and testing

The xrate plugin includes xrate's WebAssembly build, so build that first
(see [doc/WebAssembly.md](../doc/WebAssembly.md)). Then, from this
directory:

```sh
pnpm install
pnpm build       # every plugin, into packages/*/dist
pnpm test        # every plugin's unit tests (Node.js)
pnpm test:e2e    # every plugin in JBrowse Web, in headless Chromium (needs Playwright)
```

`make jbrowse`, at the repository root, builds xrate's WebAssembly and then
the plugins. In a package's directory, the same `pnpm` commands work on that
package alone.

The end-to-end tests download JBrowse Web into `.jbrowse/` the first time
they run (or use the copy that `JBROWSE_WEB` names).
