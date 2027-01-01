---
title: A first viewer
description: 'The v6 viewer Struct*, or the classic plugin and Viewer from v5, in a page: with a bundler or from the browser bundles; where the examples are.'
---

## Struct\*

[Struct\*](/docs/v6/viewers/struct/) is the v6 structure viewer (in beta). One call makes the plugin and its UI in an
element:

```ts
import { createStructViewerHost } from '@molstar/struct-viewer/host';

const host = await createStructViewerHost('viewer', {
  options: { theme: 'dark' },
  loads: [{ kind: 'entry', source: 'pdb', ids: ['1cbs'] }],
});
await host.loaded;
```

Or as a custom element, after `defineStructViewerElement()` from `@molstar/struct-viewer/element`:

```html
<struct-viewer pdb="1cbs" style="height: 480px"></struct-viewer>
```

[Embedding Struct\*](/docs/v6/viewers/embedding-struct/) has the canvas without a UI, a panel of your own and your own
colors.

## The classic plugin with a bundler

The v5 plugin with its React UI, from the default spec:

```ts
import { createPluginUI } from '@molstar/plugin-ui-v5';
import { DefaultPluginUISpec } from '@molstar/plugin-ui-v5/default-spec';
import { renderReact18 } from '@molstar/plugin-ui-v5/react18';
import '@molstar/plugin-ui-v5/skin/light.css';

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
[Plugin composition](/docs/v6/library/plugin-composition/).

The classic Viewer app is also a package, `@molstar/viewer-v5`, with the same `Viewer.create` API as in v5. Install
`@molstar/plugin-ui-v5` next to it for the skin:

```ts
import { Viewer } from '@molstar/viewer-v5';
import '@molstar/plugin-ui-v5/skin/light.css';

const viewer = await Viewer.create('app', { layoutIsExpanded: false });
await viewer.loadPdb('1cbs');
```

## The classic Viewer without a bundler

The `molstar` package carries the classic Viewer as ready-built browser files in `build/`, which a CDN serves as they
are. Mol\* 6 is not on npm yet, so the addresses below do not answer today:
[which version to write](/docs/v6/start/installation/#which-version-to-write) says how to check.

A script tag, with the `molstar` global as in v5:

```html
<!-- Mol* 6. Check the version first: https://molstar.org/docs/v6/start/installation/#which-version-to-write -->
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
<!-- Mol* 6. Check the version first: https://molstar.org/docs/v6/start/installation/#which-version-to-write -->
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
packages, among them `parts-in-page` (a lesson whose picture is said in parts), `script-in-page` (a practical whose
picture is PyMOL commands), `view-in-page` (a described scene beside a table), `struct-canvas`, `struct-in-page`,
`struct-practical`, `struct-less-tabs`, `struct-own-build`, `p53-genome`, `antibody-formats`, `struct-own-words`,
`struct-panel`, `struct-mutants`, `struct-notebook`, `struct-density`, `struct-react-panel` and `struct-own-look`
(Struct\* in a page, a project a way), and for the classic plugin `slim-plugin` (a plugin with only what an SDF ligand
needs), `basic-wrapper` (a plugin wrapped in an API of its own), `react` (the plugin and its UI in a React app),
`canvas-host` (Mol\* next to another renderer) and `image-renderer` (screenshots in Node).
