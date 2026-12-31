---
title: Struct*
description: 'Struct*, the new structure viewer on a headless plugin: its packages, installing and embedding it, and where its documentation is.'
---

Built on `@molstar/ui`, the shared UI package (a small DOM runtime on `@molstar/core`'s reactive states), it keeps its
state in models that work without a DOM.

<!-- prettier-ignore-start -->
:::caution[Beta]
Struct\* is in beta. It is not on npm yet, and its API will change.
:::
<!-- prettier-ignore-end -->

Struct\* is the structure module: a headless plugin over the Mol\* engine, its default UI, and an app that composes
them.

| Package                  | What                                                                                   |
| ------------------------ | -------------------------------------------------------------------------------------- |
| `@molstar/struct-plugin` | the headless plugin: features, every action a command with undo, `plugin.api`, the log |
| `@molstar/struct-viewer` | the default UI over the plugin, and the ways a page embeds it                          |

Try the [Struct\* viewer](https://molstar.org/struct-viewer/beta/). It reads the v5 Viewer's URL parameters
(`?pdb=1cbs`, `?snapshot-url=...`), so a v5 link opens in it.

## Embedding Struct\*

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

The viewer fills the element it is given, and several viewers on one page each have their own plugin.

[Embedding Struct\*](/docs/v6/viewers/embedding-struct/) has the other ways, each with its code: the canvas alone, fewer
tabs, a panel of your own in plain DOM or React, your own colors. The viewer in one file is 12 MB because it has nearly
everything; [Viewer size](/docs/v6/viewers/viewer-size/) says what is in it and how to have less.

### Clicks and keys on the canvas

A click focuses what is under it. A second click on it, a click on nothing or Escape ends the focus, and the camera and
the sequence go back to where they were before it, unless they were moved on purpose since: by you, by a camera command,
by a structure loaded and framed (a spin does not count); "Focus cleared · Restore" takes it back. With nothing focused,
a click on nothing resets the camera. With the pointer on the canvas, `W` `A` `S` `D` move the camera, `Page Up` and
`Page Down` move it up and down, `Q` and `E` roll it, `R` resets it and `F` frames the scene. Help (`?`) lists every
key.

An application changes what a click does by the pointer bindings' `table`, and the camera's own keys by
`config.camera.bindings`:

```ts
plugin.behaviors.update('core.behavior.pointer-bindings', {
  table: { 'canvas.click-empty@interact': 'camera.reset' },
});
```

### A scene as a web page

**Export › Web page** saves what is on the screen as a page of its own, a zip or one HTML file, which opens with no
network: Mol\* and the structures are in it, and the snapshots are told as a story. What goes in, and what cannot, is
listed before you save. The page is a start: its words, look and script are yours to change.
[Where to put it](/docs/v6/start/on-the-web/). The default viewer has it; it is `AppExport` and `AppExportViews` of
`@molstar/app-builder-extension`.

### Residue numbers

A residue often has two numbers: its place in the sequence as the file gives it, and its author's. The labels name both
where they differ. The ruler of the sequence counts the file's; **Numbers** in the Sequence menu, or
`sequence.set-numbering`, has it count by the author's, and an app sets what it starts with:

```ts
import { createStructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';

const spec = DefaultStructPluginSpec();
const plugin = await createStructPlugin({ ...spec, config: { ...spec.config, sequence: { numbering: 'auth' } } });
await plugin.commands.run('sequence.set-numbering', { numbering: 'label' });
```

A typed range reads the author's numbers whatever the ruler shows (`A:100-102`); `label:A:7-9` reads the file's. The
answer says which it took where the two differ, and which chain where the letter is another chain's in the file. One
copy of a chain in an assembly is named by its operator: `A (ASM-2):100`.

### What the browser keeps

A viewer you embed keeps nothing between visits unless you give it a storage. With one it keeps the settings a person
changed and the layout (panels, theme), and nothing of what they looked at: no structure, no scene.
`config.persist.keep` chooses, one switch for each:

| `keep`     | What                                                                            | Default |
| ---------- | ------------------------------------------------------------------------------- | ------- |
| `settings` | the settings changed; `['device']` keeps those areas only                       | on      |
| `layout`   | the panels and their sizes, the theme                                           | on      |
| `presets`  | the looks saved by `preset.save-current`                                        | off     |
| `sessions` | sessions saved in the browser                                                   | off     |
| `restore`  | the scene after each step (written only: the viewer does not open it again yet) | off     |

```ts
import { createStructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { browserStorage, domPorts } from '@molstar/struct-viewer';

const spec = DefaultStructPluginSpec();
const plugin = await createStructPlugin(
  { ...spec, config: { ...spec.config, persist: { keep: { layout: false, presets: true } } } },
  { ...domPorts(), storage: browserStorage(), persistKey: 'my-app' },
);
```

What is not kept still works until the page closes. Settings › Storage lists what is kept, and forgets it.

The full documentation (concepts, features, extending, embedding, performance) is in the
[UI Storybook](https://molstar.org/ui-storybook/), under **Struct\* › Viewer › Docs**.
