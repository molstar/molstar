# @molstar/engine

The plugin engine: `PluginContext`, its registries, state transforms, builders and behaviors. Struct\*
(`@molstar/struct-plugin`) and the classic UI (`@molstar/plugin-ui-v5`) both run on it; what only Struct\* needs goes in
`@molstar/struct-plugin`, and v7 reconciles which parts are engine and which the v5 plugin. This spec holds the
decisions the code follows; paths without a package prefix are relative to `packages/engine/core/src/`.

| Section                              | What                                                                                   |
| ------------------------------------ | -------------------------------------------------------------------------------------- |
| [1. Composition](#1-composition)     | what a plugin registers, transformers, snapshots, the import boundary, the slim target |
| [2. Response Data](#2-response-data) | `Download` and `ReadFile` give the bytes; the consumer picks the form                  |

## 1. Composition

### 1.1 Registries and entries

- **Registries start empty.** A plugin registers what `PluginSpec.registry` lists, in order, and nothing else. Why: an
  application's bundle holds the providers its spec imports and no others, and creating a plugin resolves nothing.
- **Entries are data**: providers only. No `requires`, no dependency resolution, no functions run at registration.
  `PluginSpec` keeps `behaviors`, `config`, `canvas3d` and `layout` besides `registry`; actions, animations and custom
  formats are entries.
- **Identity**: registration is by provider, counted. A different provider under a registered name is an error.
  `plugin.register(entry)` returns an undo.
- **Defaults are explicit**: `DefaultRegistry` (`default-registry.ts`), `DefaultPluginSpec()` (`default-spec.ts`) and
  the UI's `DefaultPluginUISpec()` give the full built-in set; `Viewer.create` keeps its options.
- **Lenient names**: an unregistered representation or theme name falls back to the registry default with a warning
  naming the provider and scope; an empty registry is an error that points at the catalog or `DefaultRegistry`.
- **Presets** resolve by `id` or an optional `alias`; the built-in short names (`'default'`, `'auto'`, ...) are aliases.
  An unresolved string throws. A preset statically imports the providers it runs and brings them in its entry; policy
  (the preset a format applies after loading) goes through config.
- **Script languages** other than MolScript register by importing their transpiler
  (`@molstar/struct-query-language/transpilers/<lang>`); nothing about them goes in the spec.

### 1.2 Transformers

- Transformers stay in the global `StateTransformer` registry and register when their module is imported; they are not
  listed in a spec. Why: snapshots name transformers by id, and an id must resolve wherever its module is loaded.
- `state/transforms/catalog.ts` value-imports every built-in transform and format module and exports nothing;
  `default-registry.ts` imports it, so the default plugin and the Viewer restore any 5.x snapshot. Slim apps import leaf
  modules.
- Transform modules are grouped by functionality under `state/transforms/<area>/`; a format's parse transformers live
  with its provider and entry under `state/formats/<family>/`. Ids, names and the `DeflateData` id stay as in 5.x.
- `transformer.toAction()` returns a cached action: a transformer and its action share one identity and id;
  `StateActionManager` counts registrations by id.

### 1.3 Snapshots

- **Fatal check first**: `PluginState.validateSnapshotTransformers` lists every transformer id of the behavior tree, the
  data tree and the transition frames that is not registered, and throws before anything changes (`setSnapshot` before
  `animation.stop()`, `setStateSnapshot` for every entry before `clear()`).
- **No frame after a snapshot**: `setSnapshot` waits for the frame under way and drops those that wait, a playing
  animation's (`animation.stop()`) and a scrubbed transition's (`snapshot.dropFrames()`). Why: a frame of the last step
  applied after the next step made the last one's scene again, over it.
- **A frame's camera** (`include_camera`) eases over the frame's length from where the frame before it ends: a move
  under way is completed first. Why: begun again from where the camera is, it never got past its start on a page that
  draws no oftener than the frames come, and the camera stood still.
- **Then a warning**: after the behavior tree is applied, `PluginState.reportUnregisteredNames` warns for each
  representation, colour or size name its scope lacks. It cannot be fatal: behaviors the snapshot enables register
  providers, and 5.x snapshots naming themes an app does not ship degrade rather than fail.

### 1.4 Name types and the import boundary

- Built-in name types (`BuiltInTrajectoryFormat` and siblings, the preset id and alias types) are derived in their
  catalog module (`state/formats/<family>/catalog.ts`) from the provider list and imported elsewhere with `import type`.
  Namespace types (`ColorTheme.BuiltIn`, ...) keep their paths; their namespace values are removed.
- **Base modules value-import no catalog and no default composition.** Catalogs, `default-spec.ts`,
  `default-registry.ts` and apps (`apps/*`, `examples/*`, `cli/*`, `servers/*`, `smoke/*`) may.
  `@molstar/engine/context`, `@molstar/engine/spec`, `@molstar/plugin-ui-v5` and `@molstar/plugin-ui-v5/spec` reach no
  default spec or catalog by value. `scripts/workspace/import-graph.mjs` checks it, with `verbatimModuleSyntax`
  semantics: only `import type` and `export type` are erased.
- `themes/external-*.ts` and `state/queries/structure/*` reach no transform module, `PluginContext` or catalog by value.

### 1.5 The slim target

`examples/slim-plugin` (an SDF ligand as ball-and-stick, three behaviors, no script language, no canvas effect) is the
acceptance target of composition. The modules it must not reach are pinned in `scripts/workspace/slim-exclusions.json`
(the mmCIF and CCP4 parsers, cartoon, the volume representations, the other presets, every catalog and default
composition, the transpilers, video export, the optional passes and effects). Three checks:

- `scripts/workspace/import-graph.mjs`: the example's value-import graph reaches no excluded module;
- `scripts/workspace/slim-bundle.mjs`: its split ESM and single-file IIFE builds list no excluded input;
- `node smoke/run.mjs slim`: the packed packages, installed in a consumer, render the ligand with no console error,
  register only the slim providers, warn for an unregistered `cartoon` and refuse a PyMOL script.

`knownLeaks` in the exclusions lists a module still reached, with a reason; there are none.

### 1.6 Registry baseline

`scripts/workspace/registry-compare.mjs` compares what the default spec and the Viewer register (`registry-dump.mjs`)
with the step-0 baseline in `scripts/workspace/data/baselines/`. Providers match by name and order, and every baseline
transformer id is still registered, apart from these intentional differences (a change that adds one adds its row):

| Registry      | Difference from the baseline                                                                                                       |
| ------------- | ---------------------------------------------------------------------------------------------------------------------------------- |
| Color themes  | `external-structure` and `external-volume` in all three scopes, as in 5.x                                                          |
| Drag and drop | the open-anything handler listed as `open-files` (`DefaultDragAndDrop`, fallback), not hard-coded                                  |
| Formats       | `xsc` after the coordinates; `splat`, `spz`, `sog` (Gaussian splats); with the particles, `particle_pack` (`.mspk`)                |
| Data actions  | the parsers take Response Data, the text ones Binary Data too (§2): `Response Data` is a from-type of its own                      |
| Data actions  | `transform-shape-provider` and, with the particles, `transform-particle-list`                                                      |
| Data actions  | with the particles: `particle-list-from-pack`, `particle-tile-set-from-list`, `particle-tile-set-from-pack`, `particle-tiles-view` |
| Behaviors     | in the Viewer, with the particles: `particle-tiles-follow-camera`                                                                  |

## 2. Response Data

`Download` and `ReadFile` read eagerly and give `Data.Response`: the bytes held, the form chosen by the consumer.

- **`asResponse`**, `true` when unset. Why eager: the download's cost, progress and errors belong to its node (a 404
  fails `Download`, not `ParseCif`). Why a param, not a new transform: old snapshots, actions and `t === Download`
  checks keep working. `isBinary` is ignored with it. `builders.data.download` and `readFile` are overloaded so that
  callers passing `asResponse: false` keep the `String | Binary` type.
- **One hold**: `Data.ResponseBody` takes one shared hold of the asset manager's bytes (no copy, no decode) and gives it
  back on dispose. `read(ctx, 'binary' | 'string' | 'json')` serves every form from it, repeatably, unlike a `fetch`
  body; `'binary'` is read-only (a consumer that writes copies).
- **One form at a time**: once a reader asks for text, the body decodes once and lets go of the bytes, as does the asset
  manager (`core/src/util/_spec/assets.md` §6). Why: a text format holds one copy, its text; CIF holds one copy of its
  bytes.
- **Every parser takes Response Data.** The io parsers are unchanged: a transform converts at the top of `apply`
  (`SO.Data.readText` for a text format, `SO.Data.readBytes` for a binary one). A text parser takes
  `String | Binary | Response`; a binary parser `Binary | Response`. Readers that write into their input or keep views
  of it read a copy (`readBytes(a, { copy: true })`: DSN6, TRR, DCD, VTP).
- `ParseCif` gives the bytes to `CIF.parse` (text or BinaryCIF by the first byte) without decoding; `ParseDx` reads a
  `.dxbin` response as binary.
- **Sniffing never converts**: the body is a `Sniffable` (core `util/sniffable.ts`: `header`, `sniffBytes`, `sniffText`,
  `heldBytes`). `DataFormatProvider.applicable` gives a provider that sets `sniffsResponse` the body itself, a
  binary-by-extension provider its bytes, the others its text.
- **Decompression**: `Download`, `ReadFile` and `DownloadBlob` take `decompress: 'auto' | 'none'` (unset `auto`): gzip,
  told by its bytes, is inflated and cached in the asset manager. Why: servers host `.gz` files without
  `Content-Encoding`. `DeflateData` passes non-gzip bytes through, so older pipelines still work.
- `ReadResponse { isBinary }` turns a response into String or Binary Data for a custom transform that reads neither.
- `ajaxGet` and `ajaxGetMany` are `fetchData` and `fetchDataMany`; the old names stay as deprecated aliases.
