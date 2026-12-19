---
title: Getting started
description: Install the Mol* v6 packages from npm, find your way around them, and put a first plugin in a page.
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
| `@molstar/plugin-headless`                | a plugin in Node, for screenshots ([Headless rendering](/docs/v6/headless/))                                |
| `@molstar/mvs-builder`, `@molstar/mvs`    | MolViewSpec: the standalone builder, and the runtime that loads it into a plugin                            |
| `@molstar/query-language`                 | MolScript and the PyMOL, VMD and Jmol transpilers                                                           |
| `@molstar/ui`                             | the shared UI of Struct\* and Seq\*: a small DOM runtime, the shell, components                             |
| `@molstar/<name>-extension`               | extensions, e.g. `@molstar/pdbe-extension`, `@molstar/rcsb-extension`, `@molstar/video-export-extension`    |
| `@molstar/viewer`                         | the Viewer app and its `Viewer` API                                                                         |
| `@molstar/struct-plugin`, `struct-viewer` | Struct\*: the headless structure plugin and its default UI ([Struct\* and Seq\*](/docs/v6/struct-and-seq/)) |
| `@molstar/seq-core`, `seq-viewer`         | Seq\*: the sequence view language and its viewer                                                            |
| `@molstar/<name>-cli`, `<name>-server`    | command-line tools and servers ([CLIs](/docs/v6/headless/), [servers](/docs/v6/servers/))                   |
| `molstar`                                 | the browser distribution: the Viewer and MVS Stories as script-tag and ES module builds                     |

Import from a package's subpaths, which follow its source folders: `@molstar/core/util/color`,
`@molstar/plugin/state/transforms/structure/representation`. There are no barrel modules that re-export a whole layer.

## A first plugin with a bundler

The plugin with the default UI, as in v5, from the default spec:

```ts
import { createPluginUI } from '@molstar/plugin-ui';
import { DefaultPluginUISpec } from '@molstar/plugin-ui/default-spec';
import { renderReact18 } from '@molstar/plugin-ui/react18';
import '@molstar/plugin-ui/skin/light.css';

const plugin = await createPluginUI({
  target: document.getElementById('app')!,
  spec: DefaultPluginUISpec(),
  render: renderReact18,
});

const data = await plugin.builders.data.download({ url: 'https://files.rcsb.org/download/1cbs.pdb' });
const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'default');
```

`spec` is required: `createPluginUI` no longer falls back to the default spec. The skins are compiled CSS (`light.css`,
`dark.css`, `blue.css`); the `.scss` sources are published too, for a build that runs Sass.

`DefaultPluginUISpec()` brings every built-in format, representation and theme. To list only what your app uses, see
[Plugin composition](/docs/v6/plugin-composition/).

The Viewer app is also a package, `@molstar/viewer`, with the same `Viewer.create` API as in v5. Install
`@molstar/plugin-ui` next to it for the skin:

```ts
import { Viewer } from '@molstar/viewer';
import '@molstar/plugin-ui/skin/light.css';

const viewer = await Viewer.create('app', { layoutIsExpanded: false });
await viewer.loadPdb('1cbs');
```

## Without a bundler

The `molstar` package carries ready-built browser files in `build/`, which a CDN serves as they are.

A script tag, with the `molstar` global as in v5:

```html
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/viewer/molstar.css" />
<div id="app" style="width: 800px; height: 600px"></div>
<script src="https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/viewer/molstar.js"></script>
<script>
  molstar.Viewer.create('app', { layoutIsExpanded: false }).then((viewer) => viewer.loadPdb('1cbs'));
</script>
```

The classic global keeps v5's names: `molstar.Viewer`, `molstar.lib.plugin`, `molstar.lib.structure` and the rest.

Native ES modules, from `build/esm/`:

```html
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/esm/viewer.css" />
<div id="app" style="width: 800px; height: 600px"></div>
<script type="module">
  import { Viewer } from 'https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/esm/viewer.js';
  const viewer = await Viewer.create('app', { layoutIsExpanded: false });
  await viewer.loadPdb('1cbs');
</script>
```

`build/esm/` also has a set of library entry points (`core/`, `io/`, `model/`, `plugin/`, `plugin-ui/`) that share
chunks with the Viewer, and an `import-map.json` that maps their package names. Its paths assume the folder is served at
`/build/esm/`; serve it there, or adapt the map, and put the map in the page before any module script.

`build/mvs-stories/` holds the MVS Stories script and styles.

## Examples

The repository's [`examples/`](https://github.com/molstar/molstar/tree/master/examples) folder has small apps on the v6
packages, among them `slim-plugin` (a plugin with only what an SDF ligand needs), `basic-wrapper` (a plugin wrapped in
an API of its own), `react` (the plugin and its UI in a React app), `canvas-host` (Mol\* next to another renderer) and
`image-renderer` (screenshots in Node).
