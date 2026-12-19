---
title: Installation
description: 'Install Mol* v6 from npm: Struct*, the new viewer; the classic plugin and Viewer from v5; or the library layers. What each package is and how they fit.'
---

The v6 packages are on npm under the `@molstar` scope, with the `dev` tag. Always ask for `@dev` or an exact version
(`6.0.0-dev.1`): the `@molstar` packages have no stable release yet, and `molstar` without a tag is still 5.x. Every
package has the same version; install the ones you use at one version, and pin it when you want builds that do not move.

The packages are ES modules with TypeScript declarations; there is no CommonJS build. Node 22.13 or later for Node use
and for tooling.

## Choose a starting point

### Struct\*, the v6 viewer

[Struct\*](/docs/v6/viewers/struct/) is the new structure viewer: a headless plugin (`@molstar/struct-plugin`) and its
default UI (`@molstar/struct-viewer`). Start here for a new app. It is in beta: its API will change between dev
releases.

```sh
npm install @molstar/struct-viewer@dev
```

```ts
import { createStructViewerHost } from '@molstar/struct-viewer/host';

const host = await createStructViewerHost('viewer', { loads: [{ kind: 'entry', source: 'pdb', ids: ['1cbs'] }] });
```

npm installs the packages it builds on (the layers, `@molstar/engine`, `@molstar/ui`, Seq\*). For only the plugin,
without a UI (in Node, or under a UI of your own), install `@molstar/struct-plugin@dev`.

### The classic plugin and Viewer, as in v5

The v5 plugin, its React UI and its Viewer, as packages: `@molstar/engine` (the plugin engine: the `PluginContext`, the
state tree, builders and behaviors), `@molstar/plugin-ui-v5` (the classic UI) and `@molstar/viewer-v5`
(`Viewer.create`). Start here to move a v5 app to v6 with the fewest changes; see
[migrating from v5](/docs/v6/start/migrating-from-v5/).

```sh
npm install @molstar/engine@dev @molstar/plugin-ui-v5@dev react react-dom
```

or, for the whole Viewer:

```sh
npm install @molstar/viewer-v5@dev @molstar/plugin-ui-v5@dev
```

The engine is shared: Struct\* runs on it too. The classic UI (`@molstar/plugin-ui-v5`, `@molstar/viewer-v5`) is the
part Struct\* replaces. [A first viewer](/docs/v6/start/first-plugin/) has both in a page.

Without a bundler, the `molstar` package carries the classic Viewer as ready-built browser files
([the classic Viewer without a bundler](/docs/v6/start/first-plugin/#the-classic-viewer-without-a-bundler)).

### The library

To read, model or draw structures with no plugin at all, install the layers you use, for example
`npm install @molstar/model@dev` to parse files and query structures. Each layer installs the ones below it.

## TypeScript and WebGPU

The declarations of `@molstar/graphics` use the WebGPU types (`GPUDevice`, `GPUTexture`, …). TypeScript 7 has them built
in; TypeScript 5 does not, so a project that type-checks libraries (`skipLibCheck: false`) reports
`Cannot find name 'GPUDevice'`. Install the types:

```sh
npm install -D @webgpu/types
```

and reference them once, in a `.d.ts` file the project includes:

```ts
/// <reference types="@webgpu/types" />
```

Or list them in `compilerOptions.types`; that list replaces the automatic `@types` loading, so it also names `webxr`
(installed with `@molstar/graphics`) and `node`: `"types": ["@webgpu/types", "webxr", "node"]`. With
`skipLibCheck: true` no setup is needed.

## The packages

The library is in layers, each depending only on the ones to its right:

```text
@molstar/engine → @molstar/graphics → @molstar/model → @molstar/io → @molstar/core
```

`@molstar/struct-query-language` sits beside them: it depends only on `@molstar/core`, and `@molstar/model` uses it. Its
folder is Struct\*'s, but it is a library, not part of Struct\*'s beta.

**Viewers**

| Package                  | What                                                                                            |
| ------------------------ | ----------------------------------------------------------------------------------------------- |
| `@molstar/struct-viewer` | Struct\*: the v6 structure viewer, its default UI ([Struct\*](/docs/v6/viewers/struct/))        |
| `@molstar/struct-plugin` | Struct\*: the headless structure plugin, every action a command with undo                       |
| `@molstar/seq-viewer`    | Seq\*: the sequence viewer ([Seq\*](/docs/v6/viewers/seq/))                                     |
| `@molstar/seq-core`      | Seq\*: the sequence view language and its model                                                 |
| `@molstar/ui`            | the shared UI of Struct\* and Seq\*: a small DOM runtime, the shell, components                 |
| `@molstar/viewer-v5`     | the classic Viewer app from v5 and its `Viewer` API                                             |
| `molstar`                | the browser distribution: the classic Viewer and MVS Stories as script-tag and ES module builds |

**The engine and the classic plugin**

| Package                     | What                                                                                                     |
| --------------------------- | -------------------------------------------------------------------------------------------------------- |
| `@molstar/engine`           | the plugin engine: context, state, transforms, behaviors, builders, the default registry and spec        |
| `@molstar/plugin-ui-v5`     | the classic React UI of the plugin and its skins (`react` and `react-dom` as peers)                      |
| `@molstar/engine-headless`  | a plugin in Node, for screenshots ([Headless rendering](/docs/v6/library/headless/))                     |
| `@molstar/<name>-extension` | extensions, e.g. `@molstar/pdbe-extension`, `@molstar/rcsb-extension`, `@molstar/video-export-extension` |

**The library**

| Package                                | What                                                                                                                               |
| -------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------- |
| `@molstar/core`                        | utilities, data structures, maths, tasks, the state tree, colours                                                                  |
| `@molstar/io`                          | readers and writers (CIF, BinaryCIF, PDB, CCP4 and others)                                                                         |
| `@molstar/model`                       | structures, volumes, shapes, formats, properties, queries                                                                          |
| `@molstar/graphics`                    | WebGL and WebGPU, geometry, themes, representations, `Canvas3D`                                                                    |
| `@molstar/mvs-builder`, `@molstar/mvs` | MolViewSpec: the standalone builder, and the runtime that loads it into a plugin                                                   |
| `@molstar/struct-query-language`       | the structure query languages: MolQL, MolScript and the PyMOL, VMD and Jmol transpilers ([page](/docs/v6/library/query-language/)) |

**Tools**: the command-line tools (`@molstar/<name>-cli`, [CLIs](/docs/v6/tools/command-line/)) and the servers
(`@molstar/<name>-server`, [servers](/docs/v6/tools/servers/)), each installed on its own and run with `npx`.

## Extensions

An extension plugs into the plugin of your app, so it takes the packages it plugs into as peers: install them at the
same version, so the app has one copy of each. npm 7 and later install required peers for you. An extension's Struct\*
entry (`@molstar/<name>-extension/struct-plugin`) also needs `@molstar/struct-plugin`, an optional peer that a
classic-plugin app does not install.

```sh
npm install @molstar/struct-viewer@dev @molstar/pdbe-extension@dev
```

## Imports

Import from a package's subpaths, which follow its source folders: `@molstar/core/util/color`,
`@molstar/engine/state/transforms/structure/representation`. There are no barrel modules that re-export a whole layer.
