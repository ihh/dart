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
6. Check against the JBrowse version current at the time. The plugins are
   written for JBrowse 4.3; these are the JBrowse 5 changes that reach them,
   from its
   [upgrade guide](https://github.com/GMOD/jbrowse-components/blob/main/website/docs/developer_guides/upgrading_v5.md):

   - A view or display state model is a lazy loader, so `stateModel` throws
     at install or configure time and `session.addView` throws for a type
     whose model has not loaded. `extendStateModel`, `extendViewType` /
     `extendDisplayType` and `await session.launchView` replace the 4.3
     idioms. Wrapping done inside a `Core-extendPluggableElement` callback
     still sees a loaded model, because that point now fires when the loader
     resolves.
   - `addViewMenuItems` / `addDisplayMenuItems` add an item to a named menu
     of a type you do not own, which is what `plugin-xrate`'s `src/menus.ts`
     does by hand.
   - An extension point whose `args` are an array is registered with
     `contributeToExtensionPoint`, and `Core-extraFeaturePanel` accumulates
     React components rather than taking a `{ name, Component }` descriptor
     (`plugin-rna-structure` returns the descriptor).
   - `MultiLinearWiggleDisplay` is gone and `LinearWiggleDisplay` draws one
     source or many; `defaultRendering` is `mark`, and a wiggle's or a Hi-C
     display's color is one `encoding.color` object. The tracks the xrate
     analyses write set neither, so they are unaffected.
   - The renderer registry is gone. None of these plugins registers a
     renderer, and none imports a `@jbrowse/core` subpath that v5 stopped
     publishing.

## The two menus the xrate plugin adds to

`plugin-xrate` adds an item to two menus, so that an analysis can be started
from a stretch of the genome: the linear genome view's rubber-band menu, and a
feature's context menu on a linear display. Neither has a named extension
point; both are reached by wrapping the state model's `rubberBandMenuItems` or
`contextMenuItems` inside a `Core-extendPluggableElement` callback
(`src/menus.ts`).

That is the supported way, not a workaround: JBrowse demonstrates it for the
rubber-band menu in `products/jbrowse-react-linear-genome-view`'s
`WithInlinePlugins` story, and
[#1806](https://github.com/GMOD/jbrowse-components/issues/1806) ("Add ability
to add extra items to the region select dropdown via plugins") was closed as
completed on that basis. So there is nothing to ask for here.

JBrowse 5 improves it anyway. `addDisplayMenuItems` takes the menu to add to by
name, `contextMenuItems` among them, resolves the display type (or a list of
them) and does the super-capture and concatenation itself;
`extendViewType` / `extendDisplayType` replace matching on a name, and
`addViewMenuItems` is the equivalent for a view. Whether its `menu` parameter
accepts `rubberBandMenuItems` is not written down in the menus guide or the
extension-points reference; it has the same shape as `menuItems`, so it
probably does. Worth checking when the plugins move, rather than asking
upstream before trying it.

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
