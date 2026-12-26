# Scene and Selection alone, then one control

<!-- A draft of 2026-12-24, reviewed and revised 2026-12-25; PANELS (section 1) built. After Export alone (viewer › Hosts › Panels alone); before [the single controls](../../../../workspace/execution/agent-guides/drafts/controls.md). -->

## 1. General first

Built (viewer › Hosts › Panels alone, A record):

- **One record a panel** (`panels/`), a file each so the lanes do not meet: id, label, view; fills or scrolls; a landmark or not; `halfOf`; places, pieces, sections; needs;
  the spec's fields it reads; the models it shares. The viewer's tab is made from the same record.
- **One resolver**, the viewer's (`composePlaces(plugin, spec, panels?)`), with no import of `views.js` or the default spec. Overrides and added parts go to any of the page's
  panels, mounted yet or not. `panelParts` is gone; only the layout stayed for ONE HOST.
- **The context**: a panel's (`PanelContext`) has `shell` (what its `SectionList` reads, made of the places: no shell), `focus`, `around`. The parts a panel draws get
  `StructPanelContext`, without `badge`, `controls`, `xr`. Scene's take a panel's with `editors`, `stateTree`, `animation` (`SceneContext`).
- **`mountRoot`** (root, theme behind, keys, focus, dispose) and **`answerLine`** are apart, for a control to use.
- `SceneAnimation`, `SceneStateTree` ask their host `isPanel(id)`, not the tabs.

```ts
const ui = createStructUi(plugin, { add, overrides, extensions, scene: { … }, selection: { … }, open });
ui.mount('core.tab.scene', 'contents');
ui.mount('core.scene.inspector', 'details');   // optional: the lower half, here instead
ui.mount('core.tab.selection', 'pick');  ui.mount('core.frame.selection-bar', 'under-the-picture');
```

A panel whose feature the plugin lacks is refused with the line to add (`features: [...features, Selection]`).

## 2. Scene alone

Built (viewer › Hosts › Panels alone, Scene in two), as drafted but for five points the code decided:

- **An edit in mid-drag.** A field that is taken away cancels its edit, so sharing the inspector's model is not enough: the lower half stays under the rows until no
  edit is open, then moves.
- **The models are kept by `shared` in the viewer too** (State tree, Animation, the editors); only the rows' and the inspector's are a view's there ("two Scenes pick apart").
  The Unit cell row, a part with no view, comes with the record.
- **The inspector's code** is a chunk at its mount, not at the first pick: something is to be said before one.
- **Heights.** Rows alone are as tall as they are, to 420 px, with an element's own height winning; a `max-height` alone would leave a list of three in a tall box.
- **An empty Scene** says "Nothing loaded yet." and, with the page's `open`, has a button. "Load from your page" was said to the page's reader, who cannot.

## 3. Selection alone

Built (viewer › Selection › In a page), with `struct-mutants`; Queries is left out alone, since the field reads the same words.

- **The panel**: the summary and its sections as they are. At its top what the viewer has elsewhere: **the mode** (Interact, Select and its level: the toolbar's
  menu) and Queries (the menu's Select group). `core.selection.mode` is also a part of its own, for beside a picture.
- **The bar** (`core.frame.selection-bar`): its model and view have no stage in them but the row it shows in. Color and Show as lead to the panel, not drawn without it.
- **The text field** (`core.selection.field`, new; alone only, the viewer's Selection stays as it is): what `selection.set { target }` takes ("A:10-20", PyMOL's words), Replace, Add or Subtract, Enter; the refusal
  under it with its place in the text. No list of suggestions: Queries is that.
- **Of the canvas**: nothing for text, rows and the band. To pick on it: a canvas on that plugin and `Selection`, with `Focus` for a click on Interact; the clicks are
  the plugin's, not the viewer's. With `Selection` only the panel, Measure and
  the bar work (mended in PANELS: no tool reads as none, Clipping is there with its feature).
  `createStructCanvas`'s minimal spec has none of them: the page names them in `spec`.
- **The canvas's menus** are there alone: `mountCanvasMenus(plugin, element)`, of the same entry. **Not in this stage**: the tool chip and the hover label with no viewer.

## 4. Shared on `ui`

In the plugin already: the selection, its mode, focus, tool, undo. On `ui`, by id in `shared`: Scene's tree model (made by its view today), the State tree, Animation, the open
section of Selection, the bar's Restore, the line, the menu. A model with no view on screen follows nothing (`activity`) and keeps its pick. In the viewer "two Scenes pick
apart" stays true; here a part is mounted once.

## 5. One control is one row of an inspector

| | Panel's row | `ui.control` |
|---|---|---|
| value, waiting, undo, refusal | `transactions.field` on the cell's key | the same key, found by name (`plugin.value`) |
| label, limits | the param's definition | the same, `label` over it |
| drawn | ui's `Row` with `Slider`, `ColorButton` | the same, no form |
| root, theme, keys, dispose, line | `mountRoot`, `Line` | the same |

Built as `ui.control(plugin.value('density', 'isovalue'), element, { label?, compact? })`: it takes the value, so names and their messages are said once.
New is only the way from a name to the key, in the plugin. **The key is always the whole `colorTheme`**: a form's row at a child path (`colorTheme:uniform/value`, the
inspector's and a row's mark while the theme is uniform) reads and writes through the parent. Tests both ways: drag one, read the other (VALUE).

## 6. Two pages someone would build

- **`struct-notebook`** (Scene): a lab notebook's entry on a ligand complex: the text, the figure, "In this figure" in the margin with the rows, and what is picked opened
  beneath the figure. It shows Scene apart. The reader hides water, recolors the ligand; the page saves the figure with the entry and restores it when the entry is
  opened again (the session).
- **`struct-mutants`** (Selection): choosing residues for an alanine scan: click or type them, the page's own table of variants follows (`models.selection`), each with a note, copied as the
  order for the lab; the field and the bar around the picture, the panel in the side.

## 7. Bytes (gzipped, over a panel's entry; measured today by a bundle of the sources)

| | kB | When |
|---|---|---|
| Scene | 132 | a chunk at its mount |
| Selection | 67; 15 more after Scene | a chunk at its mount |
| the bar alone | 15 | at its mount |
| the command menu | 65; 26 after Scene | at the first press |
| a slider and a color, no form | 11 (a params form: 32) | at `ui.control` |
| `Selection`, `Tools`, the query languages | 48 (with `Focus`, `Hover`, `Measurement`: 65) | the start, in the page's `spec` |
| the default spec instead | 849 (both backends, every canvas part) | the start: the examples do not use it |

The entry itself stays within its bound: every panel's record imports its view lazily.

## 8. Order and lanes

1. **PANELS** (core): section 1. Built, reviewed, mended.
2. **SCENE-ALONE** (core; built, to be reviewed) and **SELECTION-ALONE** (normal; built, to be reviewed); each with its example, its `Embedding` page and the README's map of needs.
3. **VALUE** (core) and **CONTROL** (normal). Done (plugin › Values, viewer › Controls alone).
4. **ONE HOST** (core). Done (viewer › Hosts › One host): one host object, two layouts over it. Why last: Scene and Selection prove the record first.

## 9. Decided

A wide place is two elements of the page. Preset and Styles alone open the command menu at their group. The text field is alone only for now. The ids are API for 6.x:
`core.scene.inspector`, `core.selection.mode`, `core.selection.field`, `core.frame.selection-bar` as a mount. `mountCanvasMenus` is exported by `ui.tsx` already.
