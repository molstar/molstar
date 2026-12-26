---
title: Seq*
description: 'Seq*, the sequence viewer: SeqViewSpec, its packages and where its documentation is.'
---

Built on `@molstar/ui`, the shared UI package (a small DOM runtime on `@molstar/core`'s reactive states), it keeps its
state in models that work without a DOM.

<!-- prettier-ignore-start -->
:::caution[Under way]
Seq\* is under way. It is not on npm yet, and its API will change.
:::
<!-- prettier-ignore-end -->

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

In a page, in one call: letters, or a SeqViewSpec. With the `molstar` package it also takes a mounted structure, and the
two are linked: hover, selection and focus.

```ts
import { mount, mountSequence, structure } from 'molstar';

const view = mount('app', structure('1cbs'));
mountSequence('letters', view);
mountSequence('own', 'MPNFSGNWKIIRSENFEELLK');
```

A sequence can have numberings of its own (`numbering('author', { method: 'segments', … })`); a page has the rulers
count by one without changing the spec, and back:

```ts
viewer.setRulerNumbering('author');
viewer.setRulerNumbering(undefined);
```

Seq\*'s documentation (the language, its building blocks, sources, rendering, syncing with a structure viewer) and live
examples are in the [UI Storybook](https://molstar.org/ui-storybook/), under **Seq\***.
