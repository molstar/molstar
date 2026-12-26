# EMBED lane: Struct* in someone else's product, whole or in part

Method: the ten scenarios written against the public API and typechecked (`embed/src`), bundled from source with esbuild, and most of them run in a
headless Chromium with the local 1CBS file (`embed/run`; software GL, no network). `seen` = run or measured here; `read` = from the code; `guess` = neither.
Paths: `P/` = `packages/struct/plugin/src`, `V/` = `packages/struct/viewer/src`.

## The answer

- **Whole embedding works well.** `createStructViewerHost(el)` is one call. Two viewers on a page, a shadow root, CSS tokens, a React tab and dispose all worked, with nothing left in the page.
- **The headless plugin with your own UI works well too.** A React panel with eyes and colors is about 50 lines, no internals.
- **The middle is missing.** Between "a whole tab" and "write it all yourself" there is almost nothing: no view but the sequence band mounts alone, and inside a view an extension can only append.
- **The first hour is where people will give up**: a file from the page's own server is refused, the container rules are unwritten, the public docs show one snippet, and nothing covers React, Vite, theming or parts.

## 1. Findings

| id | What an integrator meets | Cause | Evidence | Severity | Size, owner |
|---|---|---|---|---|---|
| EMBED-1 | A file from the page's own server does not load. `/1cbs.bcif`: "relative locations are not read". `http://localhost:…/1cbs.bcif`: "the scheme http: is not allowed". Every Vite dev server meets this at the first try, also through `<struct-viewer url="/x.cif">`. The message names no option (a refused host does name one) | `security.base` is never set by anyone (`P/security/config.ts:36,74`; no `base` in the viewer or the app); schemes are `https:`, `blob:`, `data:`. The spec promises "relative under the page" (`plugin/_spec/security.md`, Defaults table) | seen; `security: { base: location.href }` makes the relative one load, the absolute `http:` one stays refused | failure | small, struct-plugin |
| EMBED-2 | A composed extension's `loadActions` never reach Home, nor its `presets` the catalog. The same part listed under `features` works | `P/plugin.ts:424` leaves extensions out of `ctx.composed`, which `P/features/data-loads/index.ts:346` reads. `security.md:226` and the comment at `P/spec.ts:252` say they are read at creation. The presets (`features/look/index.ts:112`), the menu's keywords (`commands/menu-selection.ts:100`) and settings areas (`features/settings/index.ts:110`) read the same list, which `P/spec.ts:158` says is the built-ins' on purpose: these readers need the other one | seen for `loadActions` and `presets`; read for the other two | failure | small, struct-plugin |
| EMBED-3 | No small part can be removed or replaced: a menu row, a block of an inspector, a section of Home, the empty mark, the hover label's look, "Pick a row to see it here." | Built-ins of these places are code, not entries of the list: menu rows (`V/views/scene/scene-tree.ts:755` appends), the inspector (`scene-inspector-view.tsx:276`, `:340`), the mark on or off only (`V/stage.tsx:266`) | seen (`core.node-menu.rename`: "names no part"), read | failure (the author's item 3) | core, struct-viewer |
| EMBED-4 | Scene, an inspector, Selection, Export cannot be mounted in my own layout | They take `StructViewContext`: the whole viewer and shell. The view modules are also closed in the exports (`viewer/package.json:90` `"./views/scene/scene-view": null`). Only `mountSequenceBand(plugin, el)` stands alone | seen (TS2307), read | failure | core, struct-viewer |
| EMBED-5 | A wrong field in an override is accepted and does nothing (`{ lable: 'Mine' }`); a wrong id compiles and fails only at run time, with no suggestion | `V/spec.ts:449` `Record<string, null \| object>`; the plugin's `overrides` are typed, the viewer's are not | seen | confusing | small, struct-viewer |
| EMBED-6 | A partial viewer spec crashes: `viewerSpec: { overrides: … }` gives "Cannot read properties of undefined (reading 'map')" | `places` is required and unchecked. Leaving out one tab needs `{ ...DefaultStructViewerSpec(), overrides }` | seen (TypeScript catches it, plain JS does not) | confusing | small, struct-viewer |
| EMBED-7 | A tab without `label` (JS): "Cannot read properties of undefined (reading 'listen')", from the DOM runtime | parts are not checked at creation | seen | confusing | small, struct-viewer |
| EMBED-8 | The viewer takes the page's keyboard focus when it starts: the PDB field is focused while the person types elsewhere on the host page. With two viewers the last wins | Home focuses its first field when empty (`V/views/home/home-view.tsx:75-79`). `embedded: true` does not | seen | failure for a page | small, struct-viewer |
| EMBED-9 | A container without `position` (canvas alone): the canvas leaves its box and lies at the page's corner. A container with no height: nothing drawn, nothing said | `V/dom-canvas-host.ts:51` `position: absolute; inset: 0`; no check | seen (box at x 50, canvas at 0,0) | failure | small, struct-viewer |
| EMBED-10 | My own format loads "ok" and shows nothing, if the reader's `category` is not one of six exact words ("Structure" instead of "Trajectory") | `P/load/registry.ts:19` maps the engine's words; an unknown one falls to the reader's `visuals`, absent here. The `category: 'structure'` declared in the extension's own `formats` is ignored | seen | failure | small, struct-plugin |
| EMBED-11 | My own format needs three engine concepts (`DataFormatProvider`, `StateObjectRef`, builders) and the id written twice, in `formats` and in the provider | `formats` only describes; the reader goes through `engineHook` | seen | confusing | normal, struct-plugin |
| EMBED-12 | `core.rail.theme` cannot be removed or replaced: "names no part" | registered past the places (`V/viewer.tsx:423`) | seen | confusing | small, struct-viewer |
| EMBED-13 | With History left out, a failure's status line still offers "Show", which opens nothing | `V/viewer.tsx:224,527,528` name `core.tab.history` unguarded | seen | confusing | small, struct-viewer |
| EMBED-14 | A second viewer in the same element is accepted: two roots on top of each other. The same plugin twice is refused with a clear message | no mark on the element | seen | polish | small, struct-viewer |
| EMBED-15 | Two lines for a canvas pull the viewer: importing `domCanvasHost` from the root costs 1,245 kB gzipped against 1,038 kB by the deep path (+207 kB) | `struct-viewer` has no `sideEffects` field; the plugin, Seq* and ui have. Marking it pure gives 1,123 kB; the rest comes through the root's own imports | seen (esbuild, from source) | polish | small, struct-viewer |
| EMBED-16 | `plugin.api.focus` typechecks on a minimal plugin when any file of the program imports `/default`; at run time "No command 'focus.set'" | declaration merging is global | seen | confusing | known (`struct/TODO.md:73` names the probe), accept and document |
| EMBED-17 | On a minimal plugin `click` gives an empty `label` (the target is there) | labels come with Hover | seen | confusing | small: say it in the event's type |
| EMBED-18 | My own theme name is refused; only tokens can change the look | `ThemeNames` is closed | seen (TS2322); tokens on `[data-struct-viewer]` work (accent, font, background) | confusing (undocumented) | small, docs; normal for named themes |
| EMBED-19 | No script tag for a page without a build. The app's single file is 21 MB (dev build) and private; the `molstar` distribution has no Struct* | – | read | failure for that user | normal, distributions |
| EMBED-20 | `./*` publishes every `.ts` internal as API while 60 or so view modules are closed one by one | `viewer/package.json:21` | read | risk at 6.0 | normal, struct-viewer |
| EMBED-21 | No `<StructViewer>` for React. A correct wrapper is 12 lines, but its author must know that creation is async and can end after unmount. A React *tab* works: `reactView(Panel, { createRoot })` | – | seen (StrictMode: one viewer left, nothing after unmount) | polish | small |

Shadow root: works (one style sheet in the root, none in the document). One thing to fix: `V/viewer.tsx:579` asks `document.activeElement`, which inside a
shadow root is the host element, so Shift works there only while hovered (`read`).

## 2. The scenarios

Lines = my file without comments. "Concepts" = names to learn before the first picture.

| | Lines | Possible? | What stops or misleads | Docs today |
|---|---|---|---|---|
| a. canvas, load, click | 9 | yes | EMBED-1, 9, 15, 17; `domPorts()` must be known (without it the clock is manual) | one sentence ("A host can also skip the viewer") |
| b. canvas + sequence | 13 | yes, runs | the band has no height helper at the root | Storybook only |
| c. canvas + React panel, eyes, colors | 50 | yes | no internals; the target string `@<ref>` must be known | none; no example uses React with Struct* |
| d. viewer minus three tabs, plus mine | 14 | yes, runs | EMBED-5, 6, 7, 13 | Storybook, no snippet |
| e. reset button | 1 override | yes: `{ label, run }`; add `menu: undefined` to drop its menu | `run`'s argument needs a hand-written type | none |
| e. hover label | – | its place and its lines, not its look | EMBED-3 | none |
| e. inspector entry, empty mark, menu row | – | **no**: append only, or off | EMBED-3 | – |
| f. one view alone | – | **no** (band excepted) | EMBED-4 | – |
| g. tokens, two viewers, shadow root, dispose | 3 | yes, runs | EMBED-8, 14, 18 | none in the site; `--msui-*` only in ui's README and specs |
| h. own source | 1 config entry (`data.entries`) | yes, runs (with `base`) | `providers.pdb` takes a server's id; a URL there compiles | none |
| h. own format | 27 | yes | EMBED-10, 11 | Storybook, by reading an extension |
| i. script tag | – | **no** | EMBED-19 | classic viewer only |
| j. React, Vite | 12 / – | yes / not run in Vite | EMBED-1, 21 | none |

Concepts before the first picture: host call **2** (`createStructViewerHost`, a sized element); element **2**; canvas alone **6** (spec, plugin, ports, canvas host,
positioned container, `api.data`). Target: 2 for all three.

Size at start (gzip, all static chunks, esbuild): host entry 142 kB, the rest loaded after; canvas alone 1,038 kB; canvas + band 1,763 kB.

## 3. Every UI part

L leave out, A add beside, R replace, M mount alone, S restyle by token. "–" no.

| Part | L | A | R | M | S |
|---|---|---|---|---|---|
| Tabs (10), Story card, pages, panes | yes | yes | whole view | – | yes |
| A tab's header, actions | – | – | field of the part | – | yes |
| Toolbar buttons (15) | yes | yes | yes (`run`, `menu`, icon) | – | yes |
| Toolbar "More" | – | – | – | – | yes |
| Rail: command menu / theme | yes / – | yes | yes / – | – | yes |
| Sequence band | yes | tracks | whole | **yes** | yes |
| Home, Selection, Settings, Export, Canvas: built-in sections | – | at the end | – | – | yes |
| Home's wells | – | EMBED-2 | – | – | yes |
| Scene tree rows | – | row parts, other rows | – | – | yes |
| Node, atom, summary menus | – | at the end | – | – | yes |
| Inspector: header, quick block, form | – | at the end | editors by param | – | yes |
| Empty mark | yes (`splash`) | – | – (ui's stage can: `emptyMark`) | – | yes |
| Hover label | yes | lines | – (ui's stage can: `hoverOver`) | – | yes |
| Status line, selection bar, playback bar, legends, hosts prompt | partly | – | – | – | yes |

**Where replacement stops today: the whole tab, or one toolbar button.** Nothing between.

## 4. The pattern: every drawn thing is a named part

### 4.1 Built-ins become entries of the one list

Today `DefaultParts()` holds tabs and buttons. Continue the same list downward, with the same ids, overrides, order and `'...'`:

- **Sections**: `core.home.download`, `core.settings.<area>`, `core.export.image` … become `SectionPart`s in the places that exist.
- **Inspector blocks**: `core.inspector.{header,actions,quick,form}` in `inspector-section`. SCENE §2.1's action bar is `core.inspector.actions`.
- **Actions**: `core.node.{focus,select,rename,remove,…}`, `core.atom.*`. SCENE's one list per row is what the overrides are applied to, so
  one override changes the menu and the inspector's bar together.
- **Singletons**, one new closed place:

```ts
/** A single piece of the frame: exactly one view, replaced or left out, never added. */
interface FramePart { place: 'frame'; id: FramePartId; view: ViewRenderer<StructViewContext> }
type FramePartId = 'core.frame.empty-mark' | 'core.frame.hover-label' | 'core.frame.status' | 'core.frame.selection-bar'
  | 'core.frame.playback' | 'core.frame.legends' | 'core.frame.nothing-picked' | 'core.frame.hosts-prompt';
```

Reuses `ordered`/`overridden` (`@molstar/ui/contribution-order`), `PlacesModel`, `SectionList`, `ViewRenderer`. No open slots: the set of places and ids stays closed,
in the types, and one test draws the default UI from the list and one checks that every id can be left out without an error.

### 4.2 Editing a spec

```ts
const spec = editViewerSpec()                                  // DefaultStructViewerSpec() by default
  .without('core.tab.export', 'core.tab.snapshots', 'core.tab.home')
  .patch('core.toolbar.camera', { label: 'Fit', run: (viewer) => … })   // the patch typed by the id's part
  .replace('core.frame.empty-mark', reactView(MyLogo, { createRoot }))
  .add(MyTab)
  .spec;                                                       // the plain data as now
```

Ids are a union generated from `DefaultParts()`; an extension's ids widen it by `(string & {})`. `overrides` stays as the data underneath.
At creation: `places` defaults to the built-in ones, a part without `label` or `view` and a field no part has are refused by name, and an unknown id says the nearest one.
The plugin's spec gets the same `without` and `add`.

### 4.3 A view without the viewer

```ts
const scene = mountStructView(plugin, element, 'core.tab.scene', { spec?, theme? }); scene.dispose();
```

`mountSequenceBand` made general. What stands in the way is the context: Scene uses `viewer.places.model`, `status`, `run` and `shell.sections`. Split
`StructViewContext` into `StructUiHost` (plugin, places, run, status, sections, theme: no layout) and the viewer, which extends it. Views take the first;
the few that move the layout ("open History") ask `host.open?.(id)` and hide the control when it is absent. Order: Scene, the inspector alone, Selection, Export.
Two mounted views of one plugin share its models, so picks and undo agree without wiring.

### 4.4 One call for the canvas

`createStructCanvas(element | id, { spec?, loads?, onClick? })` → `{ plugin, loaded, dispose }`: ports, a positioned and size-checked container, the minimal spec. Same `loads` as the host.
From an entry of its own (`@molstar/struct-viewer/canvas`), so the viewer is not pulled.

### 4.5 What a newcomer sees

Four entries, in this order in the docs: `/host` (whole), `/element` (HTML), `/canvas` (new), the plugin root (own UI). Then `/react` (`StructViewer`, `useStructPlugin`), if wanted.

### 4.6 Docs and examples missing

On the docs site, not only in Storybook: "Which way to embed" (the table above, short); leave out, add, replace; canvas alone; your own React panel; theming (the token list and `[data-struct-viewer]`);
your own source and format; React and Vite; sizes. Examples to add: `struct-canvas`, `struct-react-panel`, `struct-parts`. The files in `embed/src` are drafts of all three.
Only `examples/bond-providers` uses Struct* now. The install line should name the packages imported directly (pnpm refuses the others).

### 4.7 Order

1. **Small, first**: EMBED-1, 2, 5 to 10, 12 to 15. All independent.
2. `editViewerSpec`, checks at creation, the docs page and two examples.
3. Built-ins as parts, together with SCENE §2.1 (the same code).
4. `createStructCanvas`; then the context split and `mountStructView`, one view at a time.

### 4.8 Additive or breaking

Additive: everything in 4.2 to 4.5, new ids, `frame`, `base` defaulting to the page.
Breaking, so before 6.0 (`@molstar/struct-viewer` is not on npm yet, `seen`): typed `overrides` (wrong fields stop compiling), menu row ids getting an owner (`rename` → `core.node.rename`), closing `./*`,
a `ViewRenderer`'s context typed without `viewer.shell`.

## 5. Rules and designs this changes

- `.scaffolds/struct/design/composition.md`, Rejected alternatives: "**Open slots** (an extension places a view anywhere by a selector): the default UI could not be laid out or tested." Kept: no selectors. But its neighbour "a new place is a change of the viewer's spec" is used once, for `frame`.
- `ui/shell/section-list.tsx:18`: "extensions add sections to a view, not views". Extended: the view's own sections are in the same list.
- `plugin/_spec/security.md`, Defaults: the text is right ("relative under the page"), the code is not. Proposal goes one step further: a page's own origin counts as listed for `person` and `host`, `http:` included.
- `security.md:226` ("read once at creation"): the code must follow it.
- `viewer/_spec/panels.md` (Home): the first field's focus only where the viewer owns the page (the app), or after a press in the viewer.
- Agrees with composition.md:595, "the default UI has no place a custom one lacks", and slicing.md:27, "our views are not privileged". Today neither holds for sections, menus and the frame.

## 6. Questions for the author

1. **How fine should parts be?** Recommend: down to a section, a menu action and the eight singletons; not single fields (editors by param cover those). Each id is API for the whole of 6.x.
2. **Close `./*` before 6.0?** Recommend yes: name the entries, open more on request. Opening later is additive, closing later is a break.
3. **May a page read its own origin over `http:`?** Recommend yes for `person` and `host`; `url`, `file` and `link` keep the private-network rule.
4. **A script-tag build?** Recommend a Struct* folder in the `molstar` distribution, ESM with chunks (142 kB at start), not the 21 MB single file.
5. **React**: a `/react` entry in struct-viewer, or a recipe? Recommend the entry: two exports, React as an optional peer as in ui.
6. **Named custom themes**, or tokens only? Recommend tokens only for 6.0, documented; a theme registry later is additive.

## 7. Not verified

- Loading by PDB id over the network, and the deployed app (everything ran on local bytes).
- A real Vite app and a packed install: bundled with esbuild from source, so the published `exports` were only typechecked, through the source condition.
- Memory after dispose: only the DOM and the style sheets were checked, not the heap or GL contexts.
- Keywords and settings areas of extensions (EMBED-2): read, not run.
- Which of two viewers gets a key when neither is hovered; Shift inside a shadow root.
- The size of the context split (4.3) is an estimate from Scene's code; Selection and Export were not read to the end.
