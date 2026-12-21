# Moving the RNA plugins into jbrowse-components

The three RNA visualization plugins (`plugin-rna-arcs`, `plugin-rna-dotplot`
and `plugin-rna-structure`) are kept ready to move into the
[jbrowse-components](https://github.com/GMOD/jbrowse-components) monorepo,
should that ever be wanted. Each one:

- is under the Apache License 2.0 (its own `LICENSE`), like JBrowse;
- contains no xrate code and imports nothing from the other packages here
  (each parses the structure notations it needs itself, so the small
  overlap between them is deliberate);
- has no runtime dependencies: JBrowse, React, MUI and mobx are dev
  dependencies, provided by JBrowse at run time;
- reads its test data from its own `test/` directory, never from elsewhere
  in this repository (the arcs and dot plot plugins use a two-row excerpt
  of Rfam's purine riboswitch alignment, RF00167, which is CC0, in
  `test/data/`);
- uses Vitest only through `describe`, `it` and `expect` (no `vi.*`), so
  its unit tests run unchanged under Jest.

The xrate plugin is different: it bundles xrate's WebAssembly build, which
is built from this repository, so it stays here.

## What moving a plugin would involve

1. Copy `packages/<name>` to `plugins/<name>` (dropping `rollup.config.mjs`,
   `vitest.config.ts` and `test/e2e.mjs`), and rename the package
   `@jbrowse/plugin-<name>`, with `"main": "src/index.ts"` and the
   monorepo's `build` script (tsc to ESM), as its other plugins have.
2. Register it in `products/jbrowse-web` (and desktop, if wanted) as a
   core plugin, rather than loading it at run time from `dist/`.
3. Add `.ts` extensions to relative imports, as the monorepo's lint rules
   require (`import { arcPath } from './geometry.ts'`).
4. Move `test/*.test.ts` alongside the sources, or keep `test/`, for Jest;
   replace the Vitest imports with Jest's globals.
5. Replace each `test/e2e.mjs` (which downloads JBrowse Web 4.3 and drives
   it with Playwright) with the monorepo's own integration tests, using its
   demo data or the plugins' own test data.
6. Check against the JBrowse version current at the time: the plugins are
   written for JBrowse 4.3, and JBrowse 5 (in beta) may change the APIs
   they use: the display model (`LinearBasePairArcDisplay` composes
   `LinearPairedArcDisplay`'s state model), `BaseFeatureDataAdapter`, the
   Hi-C display (`plugin-rna-dotplot`'s adapter feeds it), and the feature
   widget's extension points (`plugin-rna-structure`).

## Changes that could go into JBrowse itself instead

`plugin-rna-arcs` adds its own display, `LinearBasePairArcDisplay`,
because JBrowse's `LinearPairedArcDisplay` draws an arc from the left edge
of one base to the left edge of the other (half a base off at base level),
and caps each arc's depth at the track's height (so nested arcs cross);
see the plugin's README. Both could instead be options of
`LinearPairedArcDisplay`: an anchor (`start` or `center` of each end) and
an arc shape whose depth at every point grows with the distance to both
ends (`src/LinearBasePairArcDisplay/geometry.ts`), after which the plugin
would need only its adapter and color function.
