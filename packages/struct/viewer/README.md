# @molstar/struct-viewer

A complete molecular structure viewer to put in an app: scene, selection, measurements, density, sessions; leave parts
out, add your own.

```js
import { createMVSBuilder, mount } from '@molstar/struct-viewer/mount';

function scene(color) {
  const mvs = createMVSBuilder();
  const s = mvs.download({ url: 'https://models.rcsb.org/1cbs.bcif' }).parse({ format: 'bcif' }).assemblyStructure();
  s.component({ selector: 'polymer' }).representation({ type: 'cartoon' }).color({ color });
  s.component({ selector: 'ligand' }).representation({ type: 'ball_and_stick' }).color({ color: 'orange' });
  return mvs;
}
const view = mount('app', scene('steelblue')); // an element or its id
view.on('click', ({ at }) => at && console.log(at.chain, at.name, at.residue)); // no `at`: a click on nothing
await view.update(scene('teal'));
console.log(await view.describe()); // what is shown, in words: is it what you meant?
```

The default UI for `@molstar/struct-plugin`, composed from `@molstar/ui`'s shell and stage. `createStructViewer` and
`StructViewerSpec` create and configure it; the package also holds the browser page's ports, the playback bar's pieces
and the theme. For app authors embedding Struct*.

## You need this, use that

| You need                                                                | Use                                                                                                                         |
| ----------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------- |
| a scene you describe (structures, colors, labels), updated, with clicks | `mount` of `@molstar/struct-viewer/mount`                                                                                   |
| a structure shown as Mol\* shows it, or loaded by commands              | `createStructCanvas` of `@molstar/struct-viewer/canvas`                                                                     |
| a story told by a page of your own: the steps' bar, the narration's     | `StoryPlaybackBar`, `NarrationBar` of `@molstar/struct-viewer/story`, with `createMarkdownHost` of `…/markdown`             |
| one panel of the viewer, its menus or its sequence, over either         | `createStructUi` and others of `@molstar/struct-viewer/ui`                                                                  |
| one slider, one color                                                   | `plugin.value`, and `ui.control` of `@molstar/struct-viewer/ui`                                                             |
| the whole viewer                                                        | `createStructViewerHost` of `@molstar/struct-viewer/host`                                                                   |
| a smaller one, with only the features you name                          | `createStructViewer` over a `createStructPlugin` of yours ([Viewer size](https://molstar.org/docs/v6/viewers/viewer-size/)) |

## A scene in a page

`mount(element, scene, options)`: the scene is MolViewSpec, said whole, as in the code above. Say it again, changed, and
only what changed is drawn again.

- **Files**: an address in the scene is read as a file's: one in your page's own folder (`./my.cif`) or a public
  `https:` one. For any other your page can read (`/data/my.cif`, `http:`, `blob:`) say that the page wrote the scene:
  `mount('app', scene, { readAs: 'host' })`. It holds for every scene of the view; one somebody else gave you:
  `view.update(theirs, { readAs: 'file' })`.
- **What went wrong** is a value: `const { ok, issues } = await view.ready`. The console has one line, at the first
  problem; `{ guide: true }` prints each. `ready` comes once the first picture is drawn. `await view.describe()` says
  what is shown, measured (`distance 2.6 Å: A TYR 134 OH to A REA 200 O1`) and selected, what is hidden and what a
  person moved. `await view.describe({ can: true })` says what there is: the commands, the words of a place, the
  formats; `{ can: 'representation' }` those commands with their arguments. `element.molstar.describe` is the same.
- **The tooltip** says what is under the pointer; your own words:
  `{ tooltip: (e) => (e.at?.residue === 175 ? 'R175H' : e.label) }`, or an element; none: `{ tooltip: false }`. Its look
  is `[data-molstar-tooltip]` in your CSS.
- **What was loaded** as rows for your own table or plot: `await view.residues('A:45-60')`,
  `await view.atoms({ name: 'REA' })`. A row's `at` is a place, for `plugin.commands.run('focus.set', { target: at })`.
- **A person's undo** takes back what they did; what your page said last stands.
- **Commands of another feature** on `view.plugin`: `createMount([MolViewSpec], { features: [Tools, Measurement] })`,
  the features of `@molstar/struct-plugin/default`.
- **A click** gives `at`, the author's numbers, and `component`, a MolViewSpec selector as it is
  (`s.component({ selector: e.component })`); on nothing both are undefined. `hover` is the same, on nothing once the
  pointer leaves.
- **Scrolling** over the picture scrolls the page until your reader clicks in it; a pinch, and the wheel with ⌘ or Ctrl,
  zoom it always. `{ scroll: 'picture' }` for a page that is nothing else.
- The background is the page's, a dark theme's too; `{ background: '#fff' }` sets another.
- `await view.plugin` is the whole of Mol\*, for what a scene does not say; `view.dispose()` ends it.

A page made with it: [`examples/view-in-page`](https://github.com/molstar/molstar/tree/master/examples/view-in-page).

## A structure in a page

The canvas alone, no viewer UI; the element needs a height:

```js
import { createStructCanvas } from '@molstar/struct-viewer/canvas';

const canvas = await createStructCanvas(element, { loads: [{ kind: 'url', url: './model.cif' }] });
```

It takes the page's color behind it; `background` sets another, or `'transparent'`.

One panel of the viewer in an element of your page, over that canvas: `createStructUi` of `@molstar/struct-viewer/ui`:

```js
import { createStructUi } from '@molstar/struct-viewer/ui';

createStructUi(canvas.plugin).mount('core.tab.export', element);
```

`core.tab.scene` is what is in the picture, each thing with its look. In a wide page, what is picked can open elsewhere:

```js
const ui = createStructUi(canvas.plugin);
ui.mount('core.tab.scene', 'contents');
ui.mount('core.scene.inspector', 'details');
```

Its Preset and Styles are there with the feature `LookMenu`, Animation with `Trajectory`, its State tree with
`StateTree`.

One control is `ui.control`, for one value of the scene, by a name (`plugin.value`). It waits until the thing is there:

```ts
const level = plugin.value('density', 'isovalue');
createStructUi(plugin).control(level, element);
```

One `createStructUi(plugin)` serves them all. `color`, `opacity`, `visible`, `colorBy` and `style` are the other words;
`isovalue` comes with the feature `Volume`. An element of your own works on the same value:
`input.oninput = () => level.onChange(+input.value)`, `input.onchange = () => level.commit()`, its ends by
`level.limits.subscribe(({ min, max, step }) => Object.assign(input, { min, max, step }))`.

`core.tab.selection` is what to do with a selection, `core.selection.field` a field to type one in ("A:10-20", PyMOL's
words), `core.selection.mode` what a click does, `core.frame.selection-bar` the bar over the picture. They need the
feature `Selection` in the canvas's `spec`:

```js
import { MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { QueryLanguages, Selection } from '@molstar/struct-plugin/default';

const spec = { features: [...MinimalStructPluginSpec().features, Selection, QueryLanguages] };
const canvas = await createStructCanvas(element, { spec, loads });
```

`QueryLanguages` reads PyMOL's, VMD's, Jmol's and ChimeraX's words; without it a selection is typed as an address
(`A:10-20, HEM`). Ctrl+Z in a panel takes back what your reader did, never what your page loaded first.

The canvas's right-click menus over it, their code loaded apart: `mountCanvasMenus(canvas.plugin, element)`, and the
sequence of what is shown: `mountSequenceBand(canvas.plugin, element)`, both of `@molstar/struct-viewer/ui`. A genome
ring in an element whose height is the page's: `mountSequenceBand(canvas.plugin, element, { fit: true })`, as large as
the element ([`examples/p53-genome`](https://github.com/molstar/molstar/tree/master/examples/p53-genome)).

The whole viewer: `createStructViewerHost` of `@molstar/struct-viewer/host`, with the same `loads`. Fewer tabs, a panel
of your own, your own colors: [Embedding Struct\*](https://molstar.org/docs/v6/viewers/embedding-struct/), each with an
example project.

## Install

```sh
npm install @molstar/struct-viewer@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/struct/viewer>
- Licence: MIT
