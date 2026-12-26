# Struct\*: packages/struct

Struct\* is the structure module (**beta** until people have tested it: the app's `viewerSpec.badge`, the docs' first
page and the changelog say so): a headless plugin over the Mol\* engine (`@molstar/engine`), its default UI and the app
that composes them; the beta is the plugin's and the viewer's. `query-language` (`@molstar/struct-query-language`, the
structure query languages) is a library below `@molstar/model`, which uses it: it imports only `@molstar/core`, never
the engine or the rest of Struct\*. What only Struct\* needs goes in `@molstar/struct-plugin`, not into the engine,
which the classic UI shares until v7 reconciles the two. Its development scaffold is
[.scaffolds/struct](../../.scaffolds/struct/AGENTS.md) (agent context, never cited by code: code and specs cite the
packages' `_spec/` sections).

| Package                                                               | What                                                                                                                                                                         |
| --------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `plugin` (`@molstar/struct-plugin`)                                   | the headless plugin: the engine layer, features and extensions, commands as undoable steps, `plugin.api`, the log, security and stores ([_spec](plugin/_spec/README.md))     |
| `query-language` (`@molstar/struct-query-language`)                   | the structure query languages: MolQL, MolScript, the PyMOL, VMD and Jmol transpilers; a library below `model`                                                                |
| `mvs/builder`, `mvs/runtime` (`@molstar/mvs-builder`, `@molstar/mvs`) | MolViewSpec: the standalone builder (light, below `model`) and the runtime on the engine; names kept, renamed with MVS v2                                                    |
| `storybook` (private)                                                 | the design pages, the mocks and the code mocks (the public API as types)                                                                                                     |
| `_measure`                                                            | the bundle sizes (`node packages/struct/_measure/sizes.mjs`, `pnpm -C packages/struct/plugin size`); the app's first load (`node packages/struct/_measure/load.mjs --build`) |

- **Tests build plugins only through `@molstar/struct-plugin/testing`** (`testStructPlugin()`, fixture assets, a manual
  clock): no network, no real timers but `settle()`'s.
- **A typed command adds its probes** to `plugin/src/_test/api-types.ts` (`@ts-expect-error` on a wrong call), checked
  by `tsc -b`.
- **A new code joins a part of `plugin/src/reporting/catalog/`** and the spec's catalog; a test asserts it.
- **rxjs only in `plugin/src/engine/bridge.ts`**; the plugin imports no view layer (`biome.json` enforces both).
- **v5's structure is kept where code relies on it** (the state tree's transformer chain, a load's properties nodes); a
  departure is a recorded decision in the spec. Why: a dropped decorator broke two extensions' undo (slice-6).
- **Open items** are [TODO.md](TODO.md).
