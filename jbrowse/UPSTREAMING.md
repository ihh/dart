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

Two of the three are now an adapter apiece, since JBrowse 5 draws what they
used to draw (see [What JBrowse itself draws](#what-jbrowse-itself-draws)),
which is most of what moving one would have been for.

## What moving a plugin would involve

1. Copy `packages/<name>` to `plugins/<name>` (dropping `rollup.config.mjs`,
   `vitest.config.ts` and `test/e2e.mjs`), and rename the package
   `@jbrowse/plugin-<name>`, with `"main": "src/index.ts"` and the
   monorepo's own build script, as its other plugins have.
2. Register it in `products/jbrowse-web` (and desktop, if wanted) as a
   core plugin, rather than loading it at run time from `dist/`.
3. Add `.ts` extensions to relative imports, as the monorepo's lint rules
   require (`import { readPairs } from './basePairs.ts'`).
4. Move `test/*.test.ts` alongside the sources, or keep `test/`, for Jest;
   replace the Vitest imports with Jest's globals.
5. Replace each `test/e2e.mjs` (which fetches a JBrowse Web build and drives
   it with Playwright) with the monorepo's own integration tests, using its
   demo data or the plugins' own test data.

## What JBrowse itself draws

Both displays these plugins carried in JBrowse 4.3 are settings of JBrowse's
own displays in 5, so neither plugin registers a display any more. Each
adapter's track opens on the right one through `Core-preProcessTrackConfig`,
and a track that names its own `displays` keeps them.

- **Base pairs are `link` marks of `LinearMarkDisplay`**
  (`plugin-rna-arcs/src/trackConfig.ts`): `bandPosition: 0.5` stands each foot
  on the centre of its base rather than its left edge, and
  `interpolate: "nested"` raises each curve as the square root of its width, so
  a pair inside another never crosses it. Both were added to JBrowse for base
  pairs
  ([ADR-303](https://github.com/GMOD/jbrowse-components/blob/main/agent-docs/architecture-decision-records/adr-303-a-nested-link-rises-as-the-root-of-its-width.md)),
  which is what `LinearBasePairArcDisplay` existed to do.
- **Probabilities are `LinearHicDisplay`'s `encoding.color`**
  (`plugin-rna-dotplot/src/trackConfig.ts`): a linear scale pinned from 0 to 1,
  where the display's own follows the counts it has loaded. The adapter answers
  `getHeader` with the bin sizes it offers, and
  `getMultiRegionContactRecords` with a matrix per pair of displayed regions.

## The two menus the xrate plugin adds to

`plugin-xrate` adds an item to two menus, so that an analysis can be started
from a stretch of the genome: the linear genome view's rubber-band menu
(`rubberBandLaunchMenuItems`, under `Launch`) and a feature's context menu on
`LinearBasicDisplay`. Both go through `addViewMenuItems` and
`addDisplayMenuItems` (`src/menus.ts`), which take the menu by a name they
check against a registry, capture the previous method and concatenate, so a
typo is a compile error rather than an extension that silently stops applying.

Both are registered from the plugin's `install()`. A plugin's `configure()`
runs after the pluggable elements are created, and registering there throws.

## Changes that could still go into JBrowse itself

Nothing outstanding. A base-pair track is an adapter and a mark list, and a
probability track an adapter and a color scale.
