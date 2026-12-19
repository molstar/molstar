---
title: Struct* and Seq*
description: 'Struct*, the new structure viewer on a headless plugin, and Seq*, the sequence viewer: what they are, installing and embedding them, and where their documentation is.'
---

Struct\* and Seq\* are new in v6. Both are built on `@molstar/ui`, a shared UI package with a small DOM runtime on
`@molstar/core`'s reactive states, and both keep their state in models that work without a DOM.

<!-- prettier-ignore-start -->
:::caution[Beta]
Struct\* is in beta and Seq\* is under way. 6.0.0-dev.1 is their first publish, and their APIs will change.
:::
<!-- prettier-ignore-end -->

## Struct\*

Struct\* is the structure module: a headless plugin over the Mol\* engine, its default UI, and an app that composes
them.

| Package                  | What                                                                                   |
| ------------------------ | -------------------------------------------------------------------------------------- |
| `@molstar/struct-plugin` | the headless plugin: features, every action a command with undo, `plugin.api`, the log |
| `@molstar/struct-viewer` | the default UI over the plugin, and the ways a page embeds it                          |

Try the [Struct\* viewer](/struct-viewer/beta/). It reads the v5 Viewer's URL parameters (`?pdb=1cbs`,
`?snapshot-url=...`), so a v5 link opens in it.

### Embedding Struct\*

```sh
npm install @molstar/struct-viewer@dev
```

One call makes the plugin and the viewer in an element, the counterpart of v5's `Viewer.create`:

```ts
import { createStructViewerHost } from '@molstar/struct-viewer/host';

const host = await createStructViewerHost('viewer', {
  options: { embedded: true, theme: 'dark' },
  loads: [{ kind: 'entry', source: 'pdb', ids: ['1cbs'] }],
});
await host.loaded;

await host.load({ kind: 'url', url: 'https://example.org/model.bcif', format: 'mmcif', binary: true });
await host.dispose();
```

The options and loads use v5's names: `embedded`, `theme`, `pixelScale`, `illumination` and the other `ViewerOptions`,
and a load for each of v5's loading calls (`entry`, `url`, `snapshot`, `mvs`, `emdb`).

Or define the custom element and put it in the markup; its attributes are the app's URL parameters:

```ts
import { defineStructViewerElement } from '@molstar/struct-viewer/element';

defineStructViewerElement();
```

```html
<struct-viewer pdb="1cbs" theme="dark" hide-controls style="height: 480px"></struct-viewer>
```

The viewer fills the element it is given, and several viewers on one page each have their own plugin. A host can also
skip the viewer and draw its own UI over the plugin (`createStructPlugin` from `@molstar/struct-plugin`).

The full documentation (concepts, features, extending, embedding, performance) is in the [UI Storybook](/ui-storybook/),
under **Struct\* › Viewer › Docs**.

## Seq\*

Seq\* is SeqViewSpec, a language for sequence views, and a viewer for it. A spec is a tree, JSON by default, that says
what data there is (sequences, alignments, annotations, the maps between them) and how to show it (sections of tracks of
layers). Every position lives in a coordinate system and maps connect the systems, so data placed on one system shows on
every system it maps to.

| Package               | What                                                                                     |
| --------------------- | ---------------------------------------------------------------------------------------- |
| `@molstar/seq-core`   | the language, the coordinate model, sources and the data store, queries, the SVG backend |
| `@molstar/seq-viewer` | DOM-free models, the Canvas2D backend and the default UI (`createSeqViewer`)             |

```sh
npm install @molstar/seq-viewer@dev
```

Seq\*'s documentation (the language, its building blocks, sources, rendering, syncing with a structure viewer) and live
examples are in the [UI Storybook](/ui-storybook/), under **Seq\***.
