# SCENE lane: the tree's rows, their marks and menus, the inspector, the State tree

Paths: `V` = packages/struct/viewer/src, `P` = packages/struct/plugin/src, `U` = packages/ui/core/src, `X` = packages/extensions.
Marks: `seen` = observed in a headless run (jsdom, no canvas) of the app's own composition (`composeApp`, apps/struct-viewer)
over 1cbs, 1tup, a .kin, an .sdf of 1,000 models, a Dynamo table, a recorded density server. Not a browser: nothing about looks,
timing or layout was seen. `read` = from the code. `guess` = said so.
Scratch: `audit/scene/{table,second,third}.test.ts`, their dumps `table.txt`, `table2.txt`, `table3.txt` (each row's buttons, menu, inspector text, controls).

## The answer

- The inspector was built for things with a *form*. A kind without one shows only its header: component, shape, measurement, entity,
  chain, residue. Its actions exist, but only in the menu. The Focus row already does it right: one `actions()` list feeds its menu, its row
  buttons and its inspector. Make that the rule for every row.
- A color tile is a button when it has `onClick`, else a mark. The tree passes none.
- A density channel can be edited in place with what `DensityModel` has now. Its inspector today is not only poor, it is broken: its eye always fails.
- "Click it twice" is reproduced: the first click on Membrane loads its code; a second click on the picked row *unpicks* it, which is
  "Pick a row to see it here."; a third shows the Show button.
- The State tree can be a mode of Scene. The view is already one embeddable body; the work is in ids, the failed mark and "Open where it lives".

## 0. Every row kind

"Lacks" = in the row's menu, not in the inspector. Eye: the row's, unless said. All `seen` unless marked (r) = read.

| Row | A click shows | The inspector lacks | Marks on the row | Edited | Lazy; the first click |
| --- | --- | --- | --- | --- | --- |
| Structure | facts, Source (preset, type, model, properties), extensions' sections (Charges, r) | everything: Preset ›, Focus, Select, Add a component of the selection, Move…, Stream density, Reset transform, Remove | eye acts | in place | – |
| Trajectory frames | playback, mode, timing | – (no menu) | the timeline in the row acts | in place | chunk, blank until in (r) |
| Entities group | **nothing**: the last inspector stays | – (no menu) | none | – | children load on opening, "Loading…" row (r) |
| Entity | **header only** | Focus, Select (Add to the focus, r) | eye acts | – | – |
| Chain, residue (r) | **header only** | Focus, Select, Add to the focus | eye acts; a sugar's symbol is a tooltip | – | "Show all (N)" pages |
| Sequence | style, chains, tracks | Style's "None"; Everything (r) | eye = the band | in place | chunk, blank until in |
| Components group | **nothing** | – (no menu) | eye acts (all of them) | – | – |
| Component | **header only** (Rename, eye) | Focus, Select, Add representation ›, Set coloring ›, Include / Subtract / Intersect the selection, Clip this…, Slab through this…, Remove | eye acts; "some hidden" is text | name only | – |
| Representation | type, color, opacity, size, full form | Select, Clip, Slab, Show legend, Remove | eye acts; own-look palette and loading are passive (r); **no color mark**, though volume's and particles' have one | in place | – |
| Extras group | **nothing** | – (no menu) | none | – | – |
| Density | off: "Streaming is off." + button; on: view, radius, detail, levels, a form per channel | nothing (Stream, Stop, Retry = the eye) | eye acts | in place | chunk, blank until in; the button shows no pending (ASYNC-1) |
| **Density channel** | "Streamed from …" + **Edit streaming in Density** | – (no menu) | row eye acts; **swatch dead**; level is text; **the inspector's eye fails** | **sends to the parent** | – |
| Unit cell, off | "Not shown / Show it (its eye) to set its properties.", **no button** | – | eye acts | – | chunk |
| Unit cell, on | its form | Remove (only by "…": **a right-click does nothing**) | eye acts | in place | – |
| Membrane, stub | "Loads when opened" / "Its extension is not loaded yet." | – | **no eye** | – | **click 1 loads code only** |
| Membrane, off / on | "Show computes it here" + Show / planes, rims, opacity, Fit…, Select embedded residues | – (no menu while off or on) | eye acts | in place | a press on Show computes; the row shows no pending |
| Assembly symmetry | the same stub, then "Show fetches from RCSB PDB" + Show; phases once fetching (r) | Hide when unavailable (r) | no eye as a stub | in place (r) | as Membrane |
| PAE (r) | stub, then text + footer "Fetch PAE (AlphaFold DB)" | Hide when unavailable | an Open button | a pane | as Membrane; Open loads too |
| Extension nodes `ext:*` (membrane, symmetry axes, tunnels) | the generic form, kind "Extension" | – (**no menu at all**: no Remove, no Focus) | eye acts | in place | – |
| Volumes, Particles, Shapes, Measurements, Focus (sections) | **nothing** | – (no menu, no eye) | count only | – | – |
| Volume | one line of facts | Add representation ›, Move…, Clip, Slab, Remove | eye acts | – | chunk |
| Volume representation | show as, color, opacity, level / slice / curve, form | Remove | eye acts; **swatch dead**; level is text | in place | chunk |
| Particle list | facts, targets, tomos, sizes | Add representation ›, Focus, Move…, Remove | eye acts; warning is a tooltip only (r) | in place | chunk, blank at *each* pick (r) |
| Particle frames (r) | its list's inspector | – | timeline acts | in place | – |
| Particle representation | type, color, opacity, size, form | Remove | eye acts; **swatch dead** when uniform (r) | in place | – |
| Particle cell (r) | color, opacity | – (no menu) | eye acts | in place | – |
| Shape | **header only** | Move… (and **no Remove anywhere**, though `shape.remove` exists) | eye acts | – | – |
| Measurement | **header only** | Remove | eye acts; double-click does nothing (r) | "Selection's", but no link there | – |
| Focus, current (r) | radius, surroundings, all actions | nothing: one `actions()` | buttons act | in place | chunk, blank until in |
| Focus, recent (r) | facts, Focus again | nothing | – | – | same |
| Recent (fold), Show all / fewer, Loading (r) | act on the tree, no inspector | – | – | – | – |

## 1. Findings

| Id | What a person meets | Cause | Mark | Severity | Size | Owner |
| --- | --- | --- | --- | --- | --- | --- |
| SCENE-1 | A component's inspector is empty; so are a shape's, a measurement's, an entity's, a chain's, a residue's | `V/views/scene/scene-inspector-view.tsx` `NodeView` draws facts, a quick section and a form; these kinds have no update command (`scene-inspector.ts:78-82`, `:195`) and nothing is drawn instead. No kind but Focus shows its menu | seen (chain, residue read) | confusing | normal | struct viewer, ui |
| SCENE-2 | **The eye in a density channel's inspector never works** | `headerEye` (`scene-inspector-view.tsx:75-90`) → `toggleVisible` runs `scene.set-visibility`; that command does not know the kind (`P/features/scene/index.ts:51-62`) and answers `No scene node '…'`. The row's eye runs `volume.set-streaming` and works | seen | failure | small | struct viewer |
| SCENE-3 | A right-click (or Shift+F10) on Unit cell does nothing while its "…" opens Remove. The same for every extension row (Remove, Hide) | `scene-tree.ts:748-756` `menu()` has no branch for `place` rows; "…" reads `scene-other-rows.tsx:217` by another way (`:410`) | seen (unit cell); read (others) | failure | small | struct viewer |
| SCENE-4 | Membrane, Assembly symmetry: click, nothing useful; click again: "Pick a row to see it here."; again: a Show button | Click 1 only loads the part (`scene-other-rows.tsx:280`); a second click on the picked row unpicks (`scene-tree.ts:431-434`, `scene-view.tsx:196-206`). The stub has no eye. The row stayed picked through the load in every run | seen; that this is what the author did: guess | confusing | normal | struct viewer, anvil, assembly-symmetry |
| SCENE-5 | The swatch in the tree looks like the inspector's, which is a button, and is dead | `RowColor` (`scene-density-view.tsx:47-54`) draws `ColorTile` without `onClick`; `PickedColor` (`volume-view.tsx:61-89`) is the same tile with a picker, private to that file | seen | confusing | small | ui (lift), struct viewer |
| SCENE-6 | A channel sends you to its parent, though the parent has a form per channel | `ChannelFacts` (`volume-view.tsx:282-298`), by the spec's own words (§3). `DensityModel.channelForm`, `levelsOf`, `histogramOf`, `levelText` are per channel already (`volume-inspector.ts:728`) | seen | confusing | normal | struct viewer |
| SCENE-7 | Density's inspector sets each level twice (marker and field, then slider and field) and each color twice | `DensityOn` draws `DensityLevels`, then a `ChannelForm` with Level and Color again | seen | polish | small | struct viewer |
| SCENE-8 | With Cartoon picked, the inspector's eye says "Visibility of Polymer" and hides only the cartoon | The header is titled by the parent and gives the eye that title. The same for particle representations | seen | confusing (wrong for a screen reader) | small | struct viewer |
| SCENE-9 | A shown membrane is in Extras twice: "Membrane" and "Membrane Orientation"; its computation is a third time in the structure's Source | The extension's node kind is not `owned`, as the unit cell's is (`X/anvil/src/struct/plugin.ts`). Assembly symmetry the same | seen (membrane); read (symmetry) | confusing | small | anvil, assembly-symmetry |
| SCENE-10 | A shape cannot be removed from Scene | `scene-menus.ts` gives a shape Move… only; `shape.remove` exists (`P/features/shape/index.ts:158`) | seen | failure | small | struct viewer |
| SCENE-11 | An extension's node has no "…", and rows an extension adds to `node-menu` would show on a right-click only | `rowHasMenu` (`scene-menus.ts:234-263`) lists kinds by hand and defaults to false, apart from the menu it describes | seen (no "…"); read (`node-menu`) | failure for integrators | small | struct viewer |
| SCENE-12 | A click on a group or a section does nothing; the inspector goes on showing the row picked before | `pickedOf` (`scene-pick.ts:32-43`) knows no groups | seen | confusing | normal | struct viewer |
| SCENE-13 | Nothing can be done to several rows. The spec says Shift+Enter adds to the pick | `pick(row, add)` never reads `add`; the tree is given `selectionOfOne` (`scene-view.tsx:189`) | read | confusing | normal | struct viewer |
| SCENE-14 | A picked row's inspector is blank until its chunk is in, some at each pick, and for ever if it fails | `LazyFocusView`, `GroupInspectorOr`, `LazyParticles`: a new empty `State` at each mount, no failure state. ASYNC-7 owns the loader | blank seen; failure read | polish / failure | with ASYNC-7 | struct viewer |
| SCENE-15 | Internal words: "Density-channel", "Extension", "Its extension is not loaded yet." | `kindWord` (`scene-inspector.ts:60-76`) falls back to the id; `scene-other-rows.tsx:485-490` | seen | polish | small | struct viewer |
| SCENE-16 | "Has its own look" and the particle warning say something is there and lead nowhere | `scene-view.tsx:81-82`, tooltips only | read | polish | small | struct viewer |
| SCENE-17 | Unit cell off says "Show it (its eye)" instead of having the button that Density and Membrane have | `scene-unit-cell-view` | seen | polish | small | struct viewer |
| SCENE-18 | State tree opened with a Density or Focus row picked gets an id that is no cell | `scenePickedCell` (`scene-picked.ts`) cuts at `/`; `density:<ref>` and `focus:current` pass through | read; the effect: guess | polish | small | struct viewer |

First, whatever the design: SCENE-2, 3, 8, 10 and 11 are small fixes of things that are wrong today.

## 2. The patterns

### 2.1 One list of actions per row

```ts
/** A row's actions, the one source. A MenuItem as now, plus: */
interface RowAction extends MenuItem {
  /** Drawn as a button in the inspector, in this list's order. */
  readonly common?: boolean;
}
tree.actions(row: SceneRow): readonly RowAction[];          // was nodeMenu, sequenceMenu, volumes.menu, other.menu, focus.actions
tree.actionsOf(rows: readonly SceneRow[]): readonly RowAction[]; // several: 2.2
```

What an inspector always has, for every kind, from its chrome and never from its body:

1. **Header**: icon, name, kind, Rename and Reset where they apply, the eye (the row's own `toggle`), and **"…"**, the row's whole menu.
   The State tree's cell header has this already.
2. **An action bar**: the `common` actions, at most four, with words. Short of room they drop their words, then go into "…". An item
   that holds a submenu opens it at the button. Remove and other `danger` items are never in the bar.
3. The body: facts, quick section, form, contributed sections. With no body, the header and the bar are the whole inspector, which is right.

Who writes what: a built-in kind marks its items; an extension's `node-menu` rows join the list by themselves and may be `common`;
a kind registered by an extension gets Focus and Remove for nothing where its node allows them. `rowHasMenu` goes: the "…" is there
unless the list is known empty (kept cheap: a per-kind `hasActions`, tested against the list for every kind).

| Kind | In the bar | Only in "…" |
| --- | --- | --- |
| Structure | Preset ›, Focus, Select | Add a component…, Move…, Stream density, Reset transform, Remove |
| Component | Focus, Select, Add representation ›, Color › | the selection's three, Clip, Slab, Remove |
| Representation | Focus, Select, Legend | Clip, Slab, Remove |
| Entity, chain, residue | Focus, Select, Add to the focus | – |
| Volume, particle list | Add representation ›, Focus (particles), Clip (volume) | Move…, Slab, Remove |
| Shape | Move… | Remove (new) |
| Measurement | Focus, Edit in Selection | Remove |
| Extension node | what it marks | Remove |

Reuse: `Button action={…}` (ui action §4), `RowMore`, `openMenu`, `U/status/fit-compact.ts` (the selection bar's "drop the words
first"). New in ui: **`ActionBar`** (`actions`, `max`, `source`), knowing no app concept. Precedent: `SceneFocus.actions()`.
Replaces: `nodeMenu`, `rowHasMenu`, the separate path of `place` rows (SCENE-3), Focus's own drawing of buttons.

### 2.2 Several rows

ui's `Tree` takes a set already (`ListSelection`); Scene passes `selectionOfOne`. The pick becomes a set: Shift ranges, Mod toggles, a
click replaces. The inspector says "3 components", with an eye (hide all, or show all) and the actions every picked row has, matched by id.
An action runs as one gesture, so one undo step, as `SceneCascade.run` does. Color and opacity for several representations is a second step
(the form's `several` state exists in ui). Models that take one pick read the last one.

### 2.3 A mark acts, or does not look as if it does

- **`ColorTile` in a row is always a button.** It opens the color where it is. Lift `PickedColor` into ui as `ColorButton`
  (tile + `Popover` + `ColorPicker` + gesture). Used by density channels, volume and particle representations; replaces the copy in `volume-view.tsx`.
- A press does not pick the row, as the eye's does not. The edit is the inspector's transaction (`models.density.edit`,
  `models.scene.editParam`), so a drag is live and one undo step.
- A color that comes from a theme gets the same popover with the theme's swatches (`Swatches`) and "More…", which picks the row.
  Structure representations then get a mark too, for one rule in the whole tree (question 3).
- Own look: a press opens Reset its look. Warning: a press picks the row and scrolls to Targets. Loading and counts stay plain text or icons.

### 2.4 A child is edited where it is

A density channel's inspector: header with the *row's* eye; one level histogram with its marker and field; color, opacity, wireframe. Then one
line, "Density: Auto, 5 Å ›", that picks the parent for View, Radius and Detail. Built from `DensityModel` as it is. The parent then keeps the shared
settings and the levels, and loses the forms per channel, which also ends SCENE-7.
The rule: **a row's inspector edits what the row names; what it shares is one line that leads to its owner. Never only a link.**
Applies next to: a measurement (link to its editor in Selection), extension nodes whose place row holds the form (SCENE-9: one row).

### 2.5 What a click on a lazy or switched-off row does

Agrees with ASYNC §2.5 ("off features are switches"), which owns the pending state and the loader. The row's part:

- **A click only picks.** It never computes or fetches. The code may load quietly behind it.
- **The first click shows the final thing**: name, one sentence on what turning it on costs, and one button. The stub therefore
  declares `eye: { command }` and `about: 'Computed here with ANVIL'`. Both are data, so no code is needed to draw them.
- **The eye and the button are one action** (`rows.toggle`): load, compute, show, with the row busy throughout. One press from off to shown.
- The off state is drawn once by the chrome from `eye` and `about`. It replaces four hand-written ones: Density, Unit cell, Membrane, Assembly symmetry.
- **A second click on a picked row does not unpick** (question 2). Escape does.
- "Loads when opened" and "Its extension is not loaded yet." go. The line says "Off", as Density's does.
- One thing, one row: an extension's node that its row owns is `owned`.

### 2.6 The State tree inside Scene

What it has that Scene does not: every cell, plumbing included; a filter by transformer and ref; the count of failed cells and a jump to them;
folds saved with the session; parameters as a draft with Update; the engine's own actions and every transformer that applies; Retry; Remove on any
cell; details (transformer, ref, tags). None of it fits a Scene row, so it stays a view of its own, reached by a toggle.

Recommended:

- A `list-tree` button at the end of Scene's toolbar, pressed while on ("State tree"). Drawn when the plugin has `state.get`.
- `SceneViewModel.mode: State<'scene' | 'cells'>`, headless. The body swaps to `StateTreeBody` (`V/views/state-tree/state-tree-page.tsx:509`), which
  is exported and takes its model and split. Its chunk loads at the first press.
- One split (`splits.scene`) and one search place. Preset, Styles and Component options hide in cells mode; the failed count shows.
- The pick goes both ways: into cells at the picked node's cell (with SCENE-18 fixed), back to the nearest scene node above the picked cell.
- A failed cell marks the Scene tab *and* the toggle. A failed load may have no Scene row, so the toggle's mark is the way to it.
- `view.state-tree { node? }` stays, with its words in the command menu: it opens Scene in cells mode.
- `StateTreeBody` stays exported for hosts. The tab leaves `DefaultParts`.

What depends on the tab:

| Where | What |
| --- | --- |
| `V/commands.ts:117`, `:180-197` | `StateTreePageId`; the command's `when` and target |
| `V/places.ts:330-343` | `RetiredParts` maps an id to an id. `core.tab.state-tree`, `core.page.state-tree` and `view.open {view:'state-tree', context:{node, path}}` need id → Scene **with a mode**: the one change of mechanism |
| `V/views.tsx:225`, `V/spec.ts:519` | the part, the order of tabs |
| `V/changed-marks.ts:20` | a newly failed cell marks the State tree's tab |
| `V/views/scene/scene-inspector-view.tsx:286-291` | "Open where it lives" |
| `V/views/scene/scene-picked.ts` | shares the pick between two views; not needed in one |
| layout store | `splits.stateTree`, a kept active tab with the retired id; kept-layouts.json in the tests |
| tests | state-tree-view, state-tree-model, viewer.test.ts:132, changed-marks, scene-view-actions.test.tsx:561, animation-view.test.tsx:238 |
| stories, docs | StateTree.stories.tsx (viewer, design/mocks); docs pages 3-features, 4-concepts, 7-performance |
| specs | panels.md › State tree, frame.md:72, 145, 162-164, 270; struct design views.md › State tree |

### 2.7 Order

1. The five small fixes (SCENE-2, 3, 8, 10, 11), with SCENE-9 and 15.
2. `tree.actions` and ui's `ActionBar`; header "…" (SCENE-1).
3. `ColorButton`; the channel's inspector (SCENE-5, 6, 7).
4. Stubs with an eye, one off state (SCENE-4, 17), after ASYNC's primitive.
5. The State tree toggle (independent of the rest).
6. Several rows (SCENE-13), last: it touches the pick everywhere.

## 3. Rules this changes

- `packages/struct/viewer/_spec/scene.md`
  - Volume › A map's inspector: "A channel's: where it streams from, and 'Edit streaming in Density'." → 2.4.
  - Inspector › Header: its list has no "…" and no actions → 2.1. "One `NodeInspector` per picked node" → 2.2.
  - Tree › Picking: "a second click on the picked row unpicks it" → question 2. "Shift+Enter adds to the pick" is not built.
  - Other rows: a stub's line "Loads when opened", "picked or opened, it loads (its first use)" → 2.5.
  - "'…' is decided by the kind, without making the menu": the reason (long lists) holds; the hand-kept list goes.
  - Volume › Density: "A channel's eye is the stream's": right, and SCENE-2 breaks it.
- `packages/struct/viewer/_spec/panels.md` › State tree: "a docked rail tab …, split as Scene (the author, 2026-11-30)". Its why, "a wide page over the
  canvas hid what it is about, and had no rail icon", is still met. `frame.md`: the tabs' list, the State tree's mark.
- `.scaffolds/struct/design/views.md` › State tree still calls it "a page": out of date already.
- `.scaffolds/struct/design/ux-principles.md:248`, no implementation words "except the state tree panel, which is for experts": holds, as a mode.
- ui swatches: `ColorTile` "Without it the tile is a mark, not a button": stays true in ui; Scene stops using the mark.
- `struct/TODO.md` knows none of SCENE-1 to 13 as far as I found.

## 4. Questions for the author

1. **How many actions as buttons?** Recommend four at most, with words, the rest and Remove in "…". Eleven buttons on a component would be the menu again.
2. **Should a second click on a picked row still unpick it?** Recommend no: it is half of the Membrane confusion, and Escape does it. A Mod+click
   toggles once several rows can be picked.
3. **Should structure representations get a color mark in the tree too?** Recommend yes, painted as their theme's swatch: otherwise only some rows have one. It adds a mark to most rows.
4. **State tree: remember the mode, or always open Scene as the scene?** Recommend always the scene: it is an expert's detour, and `view.state-tree` is one step.
5. **What should a click on a group or a section show?** Recommend the group's own: a count, its eye, its actions (Components: Add; Measurements:
   Remove all). The smallest step is to pick the row and show its header.
6. **Several rows: now or later?** Recommend later, after `tree.actions`, which it needs.

## 5. Not verified

- Nothing in a browser: how it looks, how long a chunk is blank, whether four buttons fit at the panel's width.
- That the author's "Pick a row" came from a second click. It is the one way I reproduced; the pick survived the load in every run. If a single
  click does it in the browser, the row dropped out for a moment during the load, and `scene-tree.ts:346-348` unpicks it (guess).
- PAE, Charges, tunnels, chains, residues, particle cells and frames, the Focus rows and the failure states are from the code.
- Density ran against recorded data, not the server.
