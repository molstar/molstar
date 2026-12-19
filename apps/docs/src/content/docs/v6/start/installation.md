---
title: Installation
description: 'Install the Mol* v6 packages from npm and find your way around them: the layers, the extensions, the viewers and the browser distribution.'
---

## Installing

The v6 packages are published to npm under the `@molstar` scope with the `dev` tag. Install the ones you use, all at the
same version:

```sh
npm install @molstar/plugin@dev @molstar/plugin-ui@dev @molstar/core@dev
```

Always ask for the `dev` tag or an exact version (`6.0.0-dev.1`): the `@molstar` packages have no stable release yet,
and `molstar` without a tag is still 5.x. Pin the exact version when you want builds that do not move.

The packages are ES modules with TypeScript declarations. Node 22.13 or later is required for Node use and for tooling.
`@molstar/plugin-ui` needs `react` and `react-dom` as peers.

### TypeScript and WebGPU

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
@molstar/plugin → @molstar/graphics → @molstar/model → @molstar/io → @molstar/core
```

| Package                                   | What                                                                                                        |
| ----------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `@molstar/core`                           | utilities, data structures, maths, tasks, the state tree, colours                                           |
| `@molstar/io`                             | readers and writers (CIF, BinaryCIF, PDB, CCP4 and others)                                                  |
| `@molstar/model`                          | structures, volumes, shapes, formats, properties, queries                                                   |
| `@molstar/graphics`                       | WebGL and WebGPU, geometry, themes, representations, `Canvas3D`                                             |
| `@molstar/plugin`                         | the plugin context, state, behaviors, builders, the default registry and spec                               |
| `@molstar/plugin-ui`                      | the React UI of the plugin and its skins                                                                    |
| `@molstar/plugin-headless`                | a plugin in Node, for screenshots ([Headless rendering](/docs/v6/library/headless/))                        |
| `@molstar/mvs-builder`, `@molstar/mvs`    | MolViewSpec: the standalone builder, and the runtime that loads it into a plugin                            |
| `@molstar/query-language`                 | MolScript and the PyMOL, VMD and Jmol transpilers                                                           |
| `@molstar/ui`                             | the shared UI of Struct\* and Seq\*: a small DOM runtime, the shell, components                             |
| `@molstar/<name>-extension`               | extensions, e.g. `@molstar/pdbe-extension`, `@molstar/rcsb-extension`, `@molstar/video-export-extension`    |
| `@molstar/viewer-v5`                      | the classic (v5) Viewer app and its `Viewer` API                                                            |
| `@molstar/struct-plugin`, `struct-viewer` | Struct\*: the headless structure plugin and its default UI ([Struct\* and Seq\*](/docs/v6/viewers/struct/)) |
| `@molstar/seq-core`, `seq-viewer`         | Seq\*: the sequence view language and its viewer                                                            |
| `@molstar/<name>-cli`, `<name>-server`    | command-line tools and servers ([CLIs](/docs/v6/library/headless/), [servers](/docs/v6/tools/servers/))     |
| `molstar`                                 | the browser distribution: the Viewer and MVS Stories as script-tag and ES module builds                     |

Import from a package's subpaths, which follow its source folders: `@molstar/core/util/color`,
`@molstar/plugin/state/transforms/structure/representation`. There are no barrel modules that re-export a whole layer.
