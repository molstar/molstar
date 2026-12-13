# Kinemage: the Struct\* entry

`@molstar/kinemage-extension`'s Struct\* entry: the kinemage format (`.kin`), read as v5 reads it. The engine part
(`kin.ts`, `model.ts`, `prop.ts`, `reader/`) is v5's and stays as it is, but for the shape getters reading the
visibility from their data (Viewer part). This spec is for the Struct\* code (`src/struct-plugin.ts`, `src/struct/`);
code comments cite its sections.

## Plugin part

- **Lazy** (plugin › Extensions › Lazy): the stub declares the commands (Commands) and the format (`KIN`, the engine
  reader's name; text, category `other`: its reader's visuals, not the structure presets); a `.kin` file opened through
  Home's Open files or a drop loads the part (EC-54), then is read. The loaded part is `src/struct/plugin.ts`.
- **A file with no kinemage fails the load** (its message "The file holds no kinemage"): v5's parser makes a kinemage of
  any text and its reader succeeds with nothing; the part's reader counts the lists and fails without one.
- **Sessions**: its transformers (`sb-kinemage.*`) are its session kinds (`sb-kinemage:*`), declared by the stub: a
  session holding a kinemage loads the part first (EC-140). The shapes' representation is the engine's
  `shape-representation-3d`, the shape feature's open kind: a fresh plugin draws them again.
- **The engine hook** registers v5's reader (`KINFormatProvider`: the parse, a visibility controller per kinemage, a
  shape per list kind: dots, vectors, ribbons, balls), undone with the part. Each shape is a root of the scene, with its
  eye.
- **Its model** (`plugin.models.ext.kinemage.kinemages`): the loaded kinemages (each visibility controller), read again
  at each change of the engine's tree: title (`@pdbfile`, else the caption's first line), views, frame sequences
  (`animate`, `2animate`: their groups, the frame shown), masters (`listed`: used by a list, a point or a group, v5's
  panel's rule), groups (`listed`: not `nobutton`; a frame's sequence) with their subgroups (`listed`: not `nobutton`,
  not a dominant group's) and the subgroups of no group, each shown or not.
- **Read once, kept**: a kinemage's listing is kept while its controller's params and place stay (a change elsewhere in
  the tree reads none: the list the same objects); the masters something uses are scanned once a kinemage (its data
  never changes). The commands' `when` looks for any controller, no listing. Why: the model follows every change of the
  tree, and the scan walks every point.

## Commands

`kinemage.*`, declared by the stub (title, category, effect, icon, aliases: `KinemageCommandListing`, the loaded
commands' own), typed in `StructCommandTable` (`struct/types.ts`; probes in `src/_test/api-types.ts`, in the package's
`tsconfig` `files`). A `kinemage` arg names one by ref, number (from 1) or title; absent, the first. Blocked while none
is loaded (`when`).

- **`list`** (read): the model's list.
- **`go-to-view`** (commit): the camera at the view's snapshot (the parse's: orthographic, at its center, span and
  orientation) through `camera.set`, so its check, transition and history are the camera's: no step. A view whose center
  is off the scene's raises the clipping's radius factor first, as v5's `applyViewSnapshot` did (the scene's radius plus
  the offset, over the radius: `clipRadiusFactor`; never lowered), through `canvas.set` in a group with the camera: one
  step. Why: v5's views are made for a scene that is not clipped. Not v5's black background: the look is the person's
  (Looks).
- **`next-frame`**, **`previous-frame`** (wrapping), **`set-frame`** (by group name or number): the frame's group shown,
  the sequence's others hidden, the frame kept (`activeAnimateGroup`, `2`); a step.
- **`set-master`** (`on`), **`set-group`** (a group by name, a subgroup by `Group:Subgroup` or its own name when one has
  it): a step.
- **One write a step**: each is one checked update of the kinemage's visibility controller's params
  (`updateCellParamsChecked`: a cell that fails fails the run); its shape providers read the controller's data and are
  made again under the same nodes (v5's `setKinemageVisibility` and `animateKinemage` deleted and rebuilt the shapes:
  new nodes, and the scene's rows, at every toggle). Already so: `changed: false`, no step.
- **Failures**: an unknown kinemage, view, frame, master or group, or a sequence it has none of, is
  `struct.scene.not-found` (`data.what`: `kinemage`, `view`, `frame`, `frames`, `master`, `group`), its message naming
  what there is.

## Viewer part

`src/struct-viewer.tsx` (`./struct-viewer`, `KinemageViews`), a separate entry: no v5 module imports it (lint).

- **Lazy** (viewer › Composition): the stub holds the conditional rail tab "Kinemage" (`kinemage.tab.kinemage`, viewer ›
  Layout): on the rail while a kinemage is loaded (`kinemageLoaded`: false until the plugin part is in, then its model's
  list followed; no extension code in the stub). Its view is a chunk (`struct/panel-view.tsx`, `chunkView`) loaded at
  the first open; the part's `load` brings no Scene other row. Composed by the app as ANVIL's.
- **The panel**: Next frame in its toolbar (one sequence: a press steps it; several, a 2animate or more kinemages: a
  menu of them), then one `Tree` a row per kinemage ("1crn.cif", "3 groups · 5 masters · 4 views"): Views ("4 saved"; a
  press goes to one), each sequence's Frames ("1crn · 1 of 2"; its groups, a press shows that frame), Masters ("5 of 5
  on"), then the other groups and the subgroups of no group. Groups open on their subgroups. v5's panel's rows: no
  `nobutton` group or subgroup (a `nobutton` group's subgroups are rows of their own, at its place), no dominant group's
  subgroups, only masters something uses, an `indent` master a level deeper.
- **Rows as Scene's**: the kind icon or the chevron, the label, the muted line, the eye where a row shows or hides
  something (a toggle of one name, "Visibility of <label>", a master's too, pressed while shown or on: ui's styles §10,
  an eye; a hidden row dimmed, its eye kept), busy while its command runs (ui's `Pending`), the "…" (the row's menu, a
  right-click's too: Go to the view; Previous and Next frame; Show this frame; Show, Hide, Turn on or off). Keys are the
  tree's: Space the eye, Enter the press. Every action is a `kinemage.*` command run as the person's: a step Undo takes
  back (a view: the camera's, no step).
- **Its model** (`struct/panel-model.ts`, `KinemagePanelModel`): DOM-free, over the plugin part's model; the rows
  flattened by what is open (`flattenTree`, kept by key and value), the open rows (open at start: the kinemages, Views,
  Frames, Masters), the picked row, the work per row, the menus and the steps. Tested headless.
- **The shapes follow** a step: the representation keeps the shape getter it was made with and is given new data on an
  update, so the getters (`kin.ts`) read the visibility from the data (`KinData.visibilityState`), not from the one they
  were made with.
