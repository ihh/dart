# FastTree

Approximately-maximum-likelihood phylogenetic trees, for alignments with
more sequences than an exact method can take. It is used here for the
**topology**: xrate then fits the branch lengths under the analysis's own
model, which is what makes the tree worth having (see below).

## Provenance

`FastTree.c` is FastTree 2.2.1, taken unchanged from
[morgannprice/fasttree](https://github.com/morgannprice/fasttree). It is one
self-contained C file and needs no other source.

Copyright (C) 2008-2015 The Regents of the University of California, by
Morgan N. Price. It is under the GNU General Public License, version 2 or
later; `LICENSE` is the version 2 text.

Cite: Price MN, Dehal PS, Arkin AP (2010), "FastTree 2 -- Approximately
Maximum-Likelihood Trees for Large Alignments", PLoS ONE 5(3): e9490.

## What it is licensed under, and what that means here

xrate is dual-licensed, GPL-2.0-only **or** Apache-2.0, at the user's
option. FastTree is GPL-2.0-or-later, with no permissive alternative, so a
program built from both can only be conveyed under the GPL. That is why
FastTree is not part of the default build and not a dependency of anything:

- `make fasttree-wasm` builds it, and nothing else does;
- the JBrowse plugin uses it when the artefact is there and falls back to
  xrate's own neighbour-joining when it is not, so it is never needed;
- a distribution that includes the built artefact is GPL-2.0-only, and the
  root `LICENSE` says so.

Everything else needed to build and run xrate stays under the dual license
or a permissive one.

## Building

```sh
make fasttree-wasm        # bin/fasttree-web.mjs and bin/fasttree-web.wasm
```

It is compiled with `-DNO_SSE`, since the SSE3 intrinsics it uses by default
are not what Emscripten's SIMD wants, and with `-DUSE_DOUBLE` left off, as
upstream's own Makefile does.

## Why the branch lengths are refitted

FastTree's branch lengths come from its own model, not from the grammar the
analysis is about to run, and using them as they stand is worse than what
xrate already does. On `data/xrate/Purine.stock` (37 sequences, 104
columns), scored with `grammars/rev.eg`:

| Tree | Inside score |
| --- | --- |
| xrate `-nj -obl`, which is what the plugin does without FastTree | −5067.43 bits |
| FastTree topology, xrate `-obl` branch lengths | **−4690.81 bits** |
| FastTree topology and FastTree branch lengths | −7546.03 bits |

So the topology is worth 376.6 bits here, and the branch lengths have to be
refitted to collect it.
