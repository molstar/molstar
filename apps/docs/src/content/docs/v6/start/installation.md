---
title: Installation
description: 'Which version to write, 5 or 6, and what to install from npm: Struct*, the classic plugin and Viewer, or the library layers.'
---

The v6 packages are **not on npm yet**. They will be there under the `@molstar` scope, first with the `dev` tag, and the
commands in these docs are written for that; until then, build them from
[the repository](https://github.com/molstar/molstar), or use 5.x and the [v5 docs](/docs/v5/). Every package has the
same version; install the ones you use at one version.

The packages are ES modules with TypeScript declarations; there is no CommonJS build. Node 22.13 or later for Node use
and for tooling.

## Which version to write

The numbers in these docs are examples, and may be older than what there is. Before you copy one, ask npm:

```sh
npm view molstar dist-tags
npm view @molstar/struct-viewer dist-tags
```

| npm says                                      | Write                                                           |
| --------------------------------------------- | --------------------------------------------------------------- |
| `latest` is 5.x and there is no `dev`, or 404 | v6 is not published: `molstar@5`, with the [v5 docs](/docs/v5/) |
| `dev` is 6.0.0-dev.x                          | that exact version, for `molstar` and every `@molstar` package  |
| `latest` is 6.x                               | that exact version; these docs apply                            |

- Without a terminal, `https://registry.npmjs.org/-/package/molstar/dist-tags` says the same.
- **In a page, from a CDN**: the exact version in every address, the same in all of them. Not `@latest`: it moves the
  page to the next major version when there is one.
- **In a project** that has Mol\* already, keep its major version and use the docs for that: `npm ls molstar` shows it
  for 5.x, `npm ls @molstar/core` for 6.x.

## Choose a starting point

### Molecules in a page, in a few lines

The `molstar` package: a structure in an element of your page, from a CDN with nothing to install or build, or from npm.
No CSS file.

```html
<div id="app" style="height: 400px"></div>
<script type="module">
  import { mount, structure, show } from 'https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-view.js';

  mount('app', structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand')));
</script>
```

A page without modules loads `build/view/molstar-view.global.js` and has the same names in the global `molstar`. The
[package's readme](https://github.com/molstar/molstar/tree/master/distributions/molstar) has a whole page, updates and a
file of your own. `await features()` has the plugin's features to add to a `mount` of your own, `await panels()` the
viewer's panels (the module only).

Beside the module are its types, `build/view/molstar-view.d.ts`, one file to read or to check a page with, and
`build/view/molstar-view.md`, every part, word and command. The readme says how, and what to use for what.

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

| Package                  | What                                                                                                                        |
| ------------------------ | --------------------------------------------------------------------------------------------------------------------------- |
| `@molstar/struct-viewer` | Struct\*: the v6 structure viewer, its default UI ([Struct\*](/docs/v6/viewers/struct/))                                    |
| `@molstar/struct-plugin` | Struct\*: the headless structure plugin, every action a command with undo                                                   |
| `@molstar/seq-viewer`    | Seq\*: the sequence viewer ([Seq\*](/docs/v6/viewers/seq/))                                                                 |
| `@molstar/seq-core`      | Seq\*: the sequence view language and its model                                                                             |
| `@molstar/ui`            | the shared UI of Struct\* and Seq\*: a small DOM runtime, the shell, components                                             |
| `@molstar/viewer-v5`     | the classic Viewer app from v5 and its `Viewer` API                                                                         |
| `molstar`                | `mount` and the parts of a scene for a page, as a module and a script; the classic Viewer and MVS Stories as browser builds |

**The engine and the classic plugin**

| Package                     | What                                                                                                     |
| --------------------------- | -------------------------------------------------------------------------------------------------------- |
| `@molstar/engine`           | the plugin engine: context, state, transforms, behaviors, builders, the default registry and spec        |
| `@molstar/plugin-ui-v5`     | the classic React UI of the plugin and its skins (`react` and `react-dom` as peers)                      |
| `@molstar/engine-headless`  | a plugin in Node, for screenshots ([Headless rendering](/docs/v6/library/headless/))                     |
| `@molstar/<name>-extension` | extensions, e.g. `@molstar/pdbe-extension`, `@molstar/rcsb-extension`, `@molstar/video-export-extension` |

**The library**

| Package                                | What                                                                                                                                  |
| -------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------- |
| `@molstar/core`                        | utilities, data structures, maths, tasks, the state tree, colours                                                                     |
| `@molstar/io`                          | readers and writers (CIF, BinaryCIF, PDB, CCP4 and others)                                                                            |
| `@molstar/model`                       | structures, volumes, shapes, formats, properties, queries                                                                             |
| `@molstar/graphics`                    | WebGL and WebGPU, geometry, themes, representations, `Canvas3D`                                                                       |
| `@molstar/mvs-builder`, `@molstar/mvs` | MolViewSpec: the standalone builder, and the runtime that loads it into a plugin                                                      |
| `@molstar/struct-query-language`       | the structure query languages: MolQL, MolScript and the PyMOL, VMD and Jmol transpilers ([page](/docs/v6/selections/query-language/)) |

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
Struct\*'s packages name their entries instead: the root first, then the subpaths their `package.json` lists
(`@molstar/struct-plugin/default`, `@molstar/struct-viewer/host`).
