# WALK: the Struct\* viewer in use

Walked in the Browser pane (Apple M4, WebGPU by default), local dev build, at 1440x900 light and dark, 1024x768 light,
mobile 375x812 light and dark, High contrast briefly. Structures: 1CBS, 1TQN, 9ZZZ (31k atoms), 4V6X (238k atoms),
`xxxx` (wrong id). `seen` = observed; `read` = cause read in code; `guess` = not proven. Paths are from `packages/`.
The pane was often hidden, which throttles frames: no time below is a measurement of the first load.

Not walked: opening a file (file dialog), the load-by-URL card with a real URL, Download density, Download file, Load
trajectory, Zenodo, Tunnels; Export's Camera, Session & state, Geometry and Models cards; Blue theme; snapshot restore
and playback; a screen reader; a real touch device; any other GPU or browser; the deployed site.

## 1. Findings, ranked

### A. Failures

| id | What a person meets | Cause | Mark | Size | Owner |
| --- | --- | --- | --- | --- | --- |
| WALK-1 | Preset **Molecular Surface** draws huge false black, red and green triangles through the model (1CBS twice, 1TQN once); **Coarse Surface** the same on 1CBS. With `?graphics-backend=webgl2` 1CBS's Molecular Surface is right. On WebGPU, Molecular Surface of the Polymer alone (type tile, 1TQN) is right. No console error. | WebGPU only. The failing case has several units (polymer, ligand, water) in one surface; the working one a single unit. So the batched path is suspect (`graphics/src/gl/compute/molecular-surface.ts:695` ff., "a unit of a batch's field") | seen; cause guess | normal, unknown | graphics |
| WALK-2 | **All keys die when the focused element is removed.** Pick a tree row, ⌘Z (the load is undone, the row goes), then ⌘⇧Z: nothing. ⌘K: nothing. Until the next click. Seen twice; `document.activeElement` is `body`. The toast's Redo button works while it lasts. | `ui/core/src/commands/root-keys.ts:122-142`: a key on the body is the root's only after a press on nothing (`pressed`) or a closed menu (`orphaned`); a focused element that is removed sets neither, and the `focusin` it had cleared both | seen + read | small | ui/core |
| WALK-3 | **Wrong id**: "The load failed: nothing was read", at the bottom left, far from the form. No id, no "404", no field marked. The log repeats the sentence with codes. The console knows "Download failed with status code 404". Retry is offered for an entry that does not exist. | `struct/plugin/src/load/pipeline.ts:155-167`: `checked` reads the selected cell's `errorText`; when a parent (the download) failed it is empty, hence the fallback | seen + read (which cell: guess) | small | struct/plugin |
| WALK-4 | **Stream density says nothing while it works.** With responses delayed 6 s, the panel said "Streaming is off." with a live button and the row "Density off" for over 9 s; only a corner toast said it waits. | `struct/viewer/src/views/volume/volume-view.tsx:382, 412`: the button and the header's eye have no `busy`. The `waiting` state (`plugin/src/features/volume/run.ts:769`) exists only once the info cell does, not while it is fetched | seen + read | small | struct/viewer |

### B. Empty or dead panels (author's 1; more instances)

| id | Instance | Cause | Mark | Size |
| --- | --- | --- | --- | --- |
| WALK-5 | **Component** (Polymer, Ligand, Water): title, pencil, eye, then nothing. Everything (Focus, Select, Add representation, Set coloring, Clip, Slab, Rename, Remove...) is behind "…": 2 clicks and a search for what should be 1 | `views/scene/scene-inspector-view.tsx:135` ff.: a component gets the header only; its actions are in `scene-menus.ts` | seen + read | normal |
| WALK-6 | **Measurement** "Distance": no value, no atoms, no color. The row says only "Distance", the toast "Added a distance" | same | seen | small |
| WALK-7 | **Density channel** (2Fo-Fc): a source URL and "Edit streaming in Density"; the caption is the raw kind "Density-channel"; no right-click menu; the swatch only selects the row (author's 6) | `scene-density-view.tsx:47-54` (`RowColor` draws a plain `ColorTile`), `:70-75` (`ChannelFacts`) | seen + read | normal |
| WALK-8 | **Group rows** Entities, Components, Extras: hover as other rows, a click does nothing; only the chevron opens. The inspector keeps the previous row | `scene-tree.ts:431-442`: `pick` does nothing for a row with no picked key, except the Recent fold, which does open | seen + read | small |
| WALK-9 | **"Pick a row to see it here."** holds half the Scene panel always, also with nothing loaded; State tree the same. On the phone it takes about 45 % of the sheet while the tree shows 5 rows | `scene-inspector-view.tsx:340`; the fixed ratio is a rule (`scene.md`, Inspector) | seen + read | small |
| WALK-10 | Animation and Selection with nothing loaded: full live-looking forms (Play, swatches, Expand, Around). Preset and Styles open a list where each of about 12 rows says "Nothing is loaded." | views | seen | small |

### C. The first click does nothing, or it takes two

| id | What | Clicks | Cause / mark |
| --- | --- | --- | --- |
| WALK-11 | Clicking the row already picked **unpicks** it and empties the inspector; still under the pointer it looks picked. A second click made to be sure loses the panel | 1 lost | a rule: `scene-tree.ts:434`, `scene.md` Picking. seen + read |
| WALK-12 | **Membrane**: "Loads when opened", no eye; click, then "Show computes it here" and a paragraph; Show; no busy in the panel, and the toast "Showed..." comes before the canvas draws it. Assembly symmetry's stub on 9ZZZ and 4V6X reads the same (not opened) | 2 against 1 | `scene-other-rows.tsx:134-142`. seen + read |
| WALK-13 | **Unit cell**: "Not shown: Show it (its eye) to set its properties.", a sentence in place of a button | 2 | `scene-unit-cell-view.tsx:90`. seen + read |
| WALK-14 | Selection bar **Color** with the Color card already open: nothing visible. From Scene it switches the tab. Coloring one residue: Color, swatch, Apply | 3 against 2 | seen |
| WALK-15 | Selection bar **Show as**: Show as, Type, pick, Add; then "A representation is removed from its row in Scene." The result is named "Component" | 4 against 2 | seen |
| WALK-16 | The sequence band's fold chevron exists only on hover, so a click where it will be only reveals it; no tip seen | 2 | seen (touch: guess) |

So one idea, "an optional thing that is off", has three forms: Density "off" with an eye and a button; Unit cell with an
eye and a sentence; Membrane and Assembly symmetry with no eye and "Loads when opened". The last leaks bundling to a
biologist.

### D. State shown that is not true

- WALK-17 Scene says "Nothing loaded" with an Open Home button **while a download runs** (`scene-view.tsx:265-275` tests
  the scene, not the loads). seen; the condition: guess
- WALK-18 "Loaded 9ZZZ" and the full tree about 1 s before the stage and the band draw. seen
- WALK-19 A preset shows its inner step: toast **"Removed 'Water'"** with Undo, then "Preset: Molecular Surface". seen
- WALK-20 A warning for developers in the person's log: `"scene.read-node" is a read command but changed the document`,
  after undo with a node picked (seen on 2 undos). A false report: `plugin/src/commands/runner.ts:637-646` excuses only
  a *lane* run made meanwhile, and an undo seems not to count. Config calls it a development check: whether the deployed
  build has it is not verified. seen; cause guess
- WALK-21 The membrane, off and already computed ("Off · 23 Å thick"), still says "it may take a moment". seen

### E. Layout moves under the pointer

- WALK-22 Showing the membrane inserts a second row, "Membrane Orientation" (kind "Extension", own opacity 1.00 against
  the Membrane's 0.50), at the **top** of Extras: the next click hits another row, and one thing has two rows. seen
- WALK-23 Home after a load: a "9ZZZ · 31,265 atoms / Clear" line pushes the form down and the id returns to `1tqn`, also
  after `?pdb=4v6x`. The next click on the id opens Source. seen
- WALK-24 Unit cell, then density, moved the camera unasked. seen
- WALK-25 New rows (Measurements, Focus) land below the fold of the half-height tree, not scrolled to. seen

### F. Sequence (author's 9 and 10)

- WALK-26 **Clearing the focus leaves the band zoomed**: `plugin/src/features/sequence/structure-side.ts:146-148`, the
  link's `onFocus` returns on an empty focus, so nothing tells Seq\* it ended (`seq/viewer/src/link-host.ts:46` types
  the target as never `null`, while hover and select take `null`). seen + read. Small in code, needs a rule: go back to
  the view before the focus, unless the person moved it since.
- WALK-27 Reset is only a double-click on the rail; the band has no menu, no reset button; a plain wheel does nothing (a
  rule, `scene.md` ~505). A modified wheel also did nothing here, but the tool may not have sent the modifier. seen
- WALK-28 The focused residue has no mark in the band. seen
- WALK-29 4V6X: the whole sequence is a grey bar with one ~4 px box at the pointer: the case for the lens. The label then
  says "Chain CK label NA". seen
- WALK-30 "3 chains" for 1TQN and 1CBS counts ligand and water; the band shows one chain, A. seen

### G. Ugly, crowded, unreadable

- WALK-31 **Density inspector** (author's 5): levels twice (histograms, then sliders); three identical unlabelled groups
  Shown / Level / Color / Opacity / Wireframe, no channel named; the end label hits the scrollbar; content ghosts under
  the sticky header; "3 [ 128³ cells ]" (`run.ts`, `details`). seen
- WALK-32 **Representation inspector**: Type and Color twice each (tiles, then selects); two nearly identical surface
  icons, icon only; titled "Polymer" for the row "Cartoon". seen
- WALK-33 **Focus inspector**: "Surroundings" three times, a wall of parameters, the main action cut at the bottom. seen
- WALK-34 **Measurement label** about 6 px, pale green on white; the first picked atom is not marked. seen
- WALK-35 Colors as "255, 255, 255" (Settings; an orphan row under Light), "#e15759" in overrides, "Colored 43 atoms
  #ff0000." for `color red`. seen
- WALK-36 Main actions (Download, Apply, Load, Play) are colored words, not buttons; Open Home is a filled button in Scene
  and grey in State tree. seen
- WALK-37 Four unlabelled icon buttons in Selection; the eye's column differs between inspectors (x 1202, 1223). seen
- WALK-38 Phone: no theme in More; the Home sheet shows "Ctrl+K". seen

### H. Hidden, or offered in the wrong place

- WALK-39 The canvas menu has Select all and "Clear selection (Nothing is selected)" in Interact and no way into Select
  mode (author's 8): `views/selection/selection-bar.ts:415-441`. seen + read
- WALK-40 Measure lives in "View options" (a screen with a gear) or key M. seen
- WALK-41 The empty first screen is a logo: no example, no "drop a file"; that hint is only in Scene. seen
- WALK-42 Delete on a picked component row: nothing, not even a refusal. ⌘Z once more than intended unloads the structure
  (Redo is offered, but see WALK-2). seen
- WALK-43 A load from the form goes to Scene; one from the URL stays on Home. seen
- WALK-44 First load: an opaque page covers everything until the viewer is composed (`apps/struct-viewer/src/index.html`,
  `src/index.ts`: `struct-viewer:ready` after `composeApp`), then two frames and a fade; several reloads showed the
  finished scene under it. Its cost on the deployed site is the LOAD lane's. seen + read; times not measurable here

### I. Words

One table for the author to settle once: "Download structure / density / file / data", with buttons "Download", "Load",
"Download data", "Load Record", all meaning *load into the scene*, while the rail's download icon is Export, whose button
is "Download" too; "Preset" against "Styles"; "Showed the membrane of", "Shown the unit cell of", "'1TQN': density on",
"Hid", "Shown as"; "LYS 86 A (9 atoms)", "LYS 86 | A", "1CBS A:86"; "Reset", "Reset camera", "Reset the camera"; "Undid
Update representation" for a change of type; "Zenodo Import"; "PDB Id(s)"; "Is Binary: No" as a select beside toggles;
"v5's Default"; "Wiggle"; "Hierarchy preset"; "Asm Id"; "Copy address"; "Fo-Fc(+ve)". seen

### Good, keep

Undo in toasts with the ring; ⌘Z of a whole preset; the row's spinner in its eye; tree hover lighting canvas and band;
the console (errors in place, what you typed kept); Export's crop; arrows and Enter in the tree; dark and High contrast
following everywhere looked; a 238k-atom ribosome drawn within 10 s of the reload.

## 2. The general patterns

**P1. An inspector is never only a header.** For every node kind the inspector draws, in order: header, facts, quick
controls, **common actions**, form. The common actions are *the same items as the row's "…" menu*, not a second list: a
kind marks which of its menu items are `primary`, the inspector draws those as buttons and the rest under "…". No picked
row: the split gives the tree all the height. Exists: `scene-menus.ts`, `ActionFooter`, commands as an `ActionSource`
(`ui/core/src/commands/_spec` §7), extension rows' `opens`. Applies to WALK-5, 6, 7, 9 and any extension's row.

**P2. One row for "a thing that can be on".** `off | working | on | failed`, always an eye; the eye (or the inspector's
one filled button) turns it on, loading the part, fetching and computing in *one* press. "Loads when opened" goes; the
line says what it is ("ANVIL, computed here"). Exists: `eye.first` (`scene.md`, "An eye that needs a fetch") does fetch,
then show; a lazy stub needs to declare its `eye` so the press can load the part. Settings stay visible while off,
disabled. The row owns its shape node, as `owned` shapes are already unlisted for the unit cell. Applies to Density,
Unit cell, Membrane, Assembly symmetry and other lazy parts; WALK-4, 12, 13, 21, 22.

**P3. Busy belongs to the operation, not to the button.** The primitive exists: `Pending` (`ui/core/src/components/
button/pending.ts`), used by rows' eyes and state tree cells; Home, Animation and the state tree's forms have their own
`busy`. The gap: a second control for the same work does not read the same key. Sketch: a busy state keyed by command and
target, derived from the runner's runs, that `Button`, `ActionFooter`, menu rows and `ViewEmpty`'s action read when given
an action rather than an `onClick`; and one `loading` for "nothing loaded" (WALK-17). Then no view does it by hand.

**P4. What a focus opened, ending it closes.** An empty focus is passed on, and whatever moved for it (camera, band)
returns to where it was unless the person moved it since. `onFocus(target | null)` in Seq\*'s link; the band gets Reset
in a menu of its own and a small button while zoomed.

**P5. The keyboard always has an owner.** The focused element removed from a root leaves that root the owner (a third way
into `orphaned`, for all keys), or the tree gives the focus to a neighbour. WALK-2.

## 3. Rules these change

- `struct/viewer/_spec/scene.md`, Picking: "a click picks, a second click on the picked row unpicks it" → a click only
  picks; Escape or a click on empty space unpicks (WALK-11).
- `scene.md`, Inspector: "the picked node's, else 'Pick a row to see it here.'" and "the tree and the inspector keep one
  ratio" → no inspector part while nothing is picked. Its reason (folding rows never moves the divider) still holds while
  something is picked (WALK-9).
- `scene.md`, "A lazy part's stub: its label, 'Loads when opened'"; the Unit cell row, "not shown, how to show it" (P2).
- `struct/viewer/_spec/selection.md` ~297: the canvas menu's fixed list → by mode: Interact offers "Switch to Select";
  Clear selection only with a selection (WALK-39).
- `ui/core/src/commands/_spec` §6.7, "The focus on nothing": names the closed menu's case, not removal (WALK-2). Two apps
  on a page must still not both answer.
- Dropping the **State tree tab** (author's 4) touches `whereItLives` (`scene-inspector-view.tsx:287`, `view.open
  { view: 'state-tree' }`), `frame.md:162` (the tab marked when a cell fails) and `panels.md` "State tree": each needs
  the toggle as its new target. The two trees already share the split and nearly the same row look, so the merge looks
  natural in use.
- I did not find WALK-1 to 4 in `struct/TODO.md` or WALK-1 in `graphics/TODO.md` (searched by word, not read whole).

## 4. Questions, with recommendations

1. Does WALK-1 show in your own browser (preset Molecular Surface on 1CBS)? If so it is a release blocker; until fixed,
   recommend these surfaces not take the batched WebGPU path.
2. Second click on a picked row: keep the pick? Recommend yes.
3. An off extra: may one press on the eye load code, call a server and compute? Recommend yes, with cancel, and the line
   naming the server before the press.
4. Clearing a focus: return the band always, or only if untouched since? Recommend only if untouched.
5. "Load" for everything that enters the scene, "Export" for what leaves? Recommend yes.

## The ten fixes with the best effect for their size

1. Keys after the focused element is removed (WALK-2): one file.
2. `busy` on Stream density and its header eye, shared with the row's key (WALK-4).
3. Load failure says the id and the reason (WALK-3).
4. Component inspector draws its menu's main items (WALK-5), measurement its value (WALK-6).
5. A click on a picked row keeps it (WALK-11); on a group row, opens it (WALK-8).
6. No empty inspector half (WALK-9).
7. The band returns when the focus is cleared, and has a Reset (WALK-26, 27).
8. "Switch to Select" in the canvas menu; Clear only with a selection (WALK-39).
9. Channel names on Density's three groups; the histogram or the slider, not both (WALK-31).
10. "Loads when opened" replaced by an eye that does it all (WALK-12, 13): the largest of the ten.

WALK-1 comes before all of them if it reproduces elsewhere.
