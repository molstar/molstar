---
title: Migrating from v5
description: The changes that affect most v5 code when it moves to Mol* v6, and where to find the full list.
---

This page covers the moves that most v5 code meets. The full list of API changes, with every moved module and symbol, is
the [migration ledger](https://github.com/molstar/molstar/blob/master/.changelogs/v6/migration.md).

If you embed the Viewer through `Viewer.create` or the `molstar` script tag, little changes: the Viewer's options and
loading calls are the same, and the classic `molstar` global keeps its names. The rest of this page is for code that
imports the library.

## Node, ESM and packages

- **ESM only.** The packages are ES modules; there is no CommonJS build and no `require` export condition.
- **Node 22.13** or later.
- **`molstar` is for a page**: `mount` and what it takes, and the browser builds at 5.x's paths. Library, server and CLI
  code installs the `@molstar/*` packages that own what it uses
  ([the packages](/docs/v6/start/installation/#the-packages)). `molstar/lib/...` paths are gone: importing one throws
  where it went.

## Imports

`molstar/lib/<folder>/<path>` becomes a subpath of the package that owns the folder:

| v5                                             | v6                                                |
| ---------------------------------------------- | ------------------------------------------------- |
| `mol-util`, `mol-math`, `mol-data`, `mol-task` | `@molstar/core/util`, `/math`, `/data`, `/task`   |
| `mol-state`                                    | `@molstar/core/state`                             |
| `mol-io`                                       | `@molstar/io`                                     |
| `mol-model`                                    | `@molstar/model/model`                            |
| `mol-model-formats`, `mol-model-props`         | `@molstar/model/formats`, `@molstar/model/props`  |
| `mol-gl`, `mol-geo`, `mol-repr`, `mol-theme`   | `@molstar/graphics/gl`, `/geo`, `/repr`, `/theme` |
| `mol-canvas3d`                                 | `@molstar/graphics/canvas3d`                      |
| `mol-plugin`                                   | `@molstar/engine`                                 |
| `mol-plugin-state`                             | `@molstar/engine/state`                           |
| `mol-plugin-ui`                                | `@molstar/plugin-ui-v5`                           |
| `apps/viewer`                                  | `@molstar/viewer-v5`                              |
| `mol-script` (language, transpilers)           | `@molstar/struct-query-language`                  |
| `extensions/<name>`                            | `@molstar/<name>-extension`                       |
| `extensions/mvs`                               | `@molstar/mvs` (and `@molstar/mvs-builder`)       |

For example, `molstar/lib/mol-util/color` is `@molstar/core/util/color`, and `molstar/lib/mol-plugin/context` is
`@molstar/engine/context`. Some modules moved further or were split. Two maps in the repository record where every v5
file went, so a person or a tool can rewrite imports from them:

- [`migration-map.json`](https://github.com/molstar/molstar/blob/master/scripts/workspace/data/migration-map.json): each
  v5 source file (`src/mol-plugin/context.ts`) to its v6 file (`packages/engine/core/src/context.ts`), to several where
  it was split, or to `null` where it was removed.
- [`migration-symbols.json`](https://github.com/molstar/molstar/blob/master/scripts/workspace/data/migration-symbols.json):
  for the split files, each exported symbol to its v6 file.

A v6 file's import path is its package name and its path under `src/` without the extension:
`packages/engine/core/src/context.ts` is `@molstar/engine/context`.

## Default specs and empty registries

- `DefaultPluginSpec` moved to `@molstar/engine/default-spec`, and `DefaultPluginUISpec` to
  `@molstar/plugin-ui-v5/default-spec`. `@molstar/engine/spec` and `@molstar/plugin-ui-v5/spec` keep the types and
  helpers.
- `createPluginUI` needs a `spec`; it no longer falls back to the default UI spec.
- A plugin starts with empty registries. A spec built from `DefaultPluginSpec()` or `DefaultPluginUISpec()` lists
  `DefaultRegistry` and needs no change. A spec written as a literal, which in v5 still got every built-in provider, now
  gets none: add `registry: DefaultRegistry` (from `@molstar/engine/default-registry`), or the entries it needs.
- `PluginSpec.actions`, `animations` and `customFormats` are removed. They are registry entries now, and a plugin given
  one of them throws:

| v5                                  | v6                                                                            |
| ----------------------------------- | ----------------------------------------------------------------------------- |
| `actions: [PluginSpec.Action(a)]`   | `registry: [..., { actions: [a] }]`                                           |
| `animations: [...]`                 | `registry: [..., { animations: [...] }]`                                      |
| `customFormats: [[name, provider]]` | `registry: [..., { formats: [DataFormatProvider.withName(provider, name)] }]` |

- A data format provider needs a `name`.
- The `BuiltIn` catalogs moved out of the registries: `ColorTheme.BuiltIn` is `BuiltInColorThemes` in
  `@molstar/graphics/theme/color/catalog`, and the representation catalogs are in
  `@molstar/graphics/repr/{structure,volume,particles}/catalog`.

[Plugin composition](/docs/v6/library/plugin-composition/) explains the registries and entries.

## `StateTransforms`

The `StateTransforms` object is gone. Import each transformer from the module that defines it:

| v5                                                         | v6                                                          |
| ---------------------------------------------------------- | ----------------------------------------------------------- |
| `StateTransforms.Data.Download`                            | `@molstar/engine/state/transforms/data/fetch`               |
| `StateTransforms.Data.ParseCif`                            | `@molstar/engine/state/formats/cif`                         |
| `StateTransforms.Model.TrajectoryFromMmCif`                | `@molstar/engine/state/formats/trajectory/mmcif`            |
| `StateTransforms.Model.StructureFromModel`                 | `@molstar/engine/state/transforms/structure/hierarchy`      |
| `StateTransforms.Model.StructureComponent`                 | `@molstar/engine/state/transforms/structure/selection`      |
| `StateTransforms.Representation.StructureRepresentation3D` | `@molstar/engine/state/transforms/structure/representation` |
| `StateTransforms.Volume.VolumeFromCcp4`                    | `@molstar/engine/state/formats/volume/ccp4`                 |

Format-specific transformers sit next to their format; the rest are under
`state/transforms/{data,misc,shape,structure, volume,particles}/`. A transformer registers when its module is imported,
and restoring a snapshot checks that every transformer it names is registered. The default specs import them all
(`@molstar/engine/state/transforms/catalog`); a custom spec imports what its snapshots need.

The classic global `molstar.lib.plugin.StateTransforms` keeps its v5 shape for script-tag pages.

## Presets

Representation and hierarchy presets are one module each, under
`@molstar/engine/state/builder/structure/representation-presets/` and `.../hierarchy-presets/`. They apply by id or by
their v5 short name, which is now an alias (`'default'`, `'auto'`, `'all-models'`). A name that is not registered
throws.

## Script languages

PyMOL, VMD and Jmol are no longer enabled by default in a custom spec. Import
`@molstar/struct-query-language/transpilers/pymol`, `.../vmd`, `.../jmol` or `.../all` to enable them; the default specs
and the Viewer import `all`. MolScript is always there. See [the query language](/docs/v6/selections/query-language/).

## Other moves

- **Video export**: the MP4 extension is `@molstar/video-export-extension`, and its names use `Video` for `Mp4`
  (`VideoExport`, `VideoHeadlessPluginContext`). See [Video export](/docs/v6/library/video-export/).
- **Graphics backend**: the Viewer's `preferWebgl1` option still works, and is now `graphicsBackend` (`'auto'`,
  `'webgpu'`, `'webgl'`, `'webgl2'` or `'webgl1'`). `'auto'`, the default, picks WebGPU where the device supports what
  WebGL2 does. `plugin.canvas3d.webgl` is gone with every backend: `plugin.canvas3d.graphics` is the context, whichever
  it is (`isWebGLContext` of `@molstar/graphics/gl/contexts/webgl` tells a WebGL one).
- **Headless**: `HeadlessPluginContext` renders images only; animation is in the video export extension.
