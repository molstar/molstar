# Struct\* viewer: names, layout, stage, home

Part of the specification indexed in [README.md](README.md).

## Names

Every name a host writes is exported from the root (`src/index.ts`): `createStructViewer`, `StructViewer`,
`StructViewerOptions`, `StructViewerSpec`, `DefaultStructViewerSpec`, the parts' types (`RailTabPart`, `CardPart`,
`StagePanePart`, `ToolbarPart`, `SectionPart`, `CanvasOverlayPart`, `MenuRowPart`, `PlaceContribution`, `PlaceOrder`,
`StructViewContext`), `domPorts`, the playback pieces, the theme's, the menu's (`CommandMenuModel`,
`StructViewerMenuSpec`, `MenuPlace`, `MenuRequest`). It imports the plugin's root, `/default` and `/commands/menu` (the
menu's model, apart so a host without a menu loads none) only (plugin › Names). Why: the viewer is a host of the plugin
like any other; what it needs that the root lacks is the plugin's to add.

- **Imports**: `@molstar/struct-plugin` (root, `/default`), `@molstar/ui` (any module), `@molstar/core`;
  `@molstar/graphics` only for the canvas host (Ports › Canvas host); never `@molstar/engine` (lint). Why: the engine is
  the plugin's; the page's canvas is the one thing the viewer makes of it.

## Composition

- **A spec is plain data** (`StructViewerSpec`): `places` (the one list of contributions: the built-ins' parts, then a
  host's or an extension's), `tabs`, `cards`, `toolbar` (`PlaceOrder`: ids, `'...'` every entry not named, in the
  places' order, at most one; a list without it keeps only the parts it names, where the shell's `ordered` puts the
  others last; an id named twice counts once), `overrides` by part id (`null` removes, an object patches; the shell's
  `ordered` and `overridden` under both, ui shell §2 Contributions, their refusals the codes below), `layout`, `theme`,
  `splash`, `badge`, `selection` and `restoreMs` (Selection), `playback`, `stagePane`, `overlay` (Places). The default
  is a fresh value.
- **Parts have ids** `<owner>.<kind>.<name>` (`core.tab.scene`). An id a list or an override names that no part has
  fails creation, `struct.viewer.unknown-part` / `unknown-override`, with `data.id` (EC-221), before anything is made;
  an id an override removes is skipped in a list; two parts with one id fail `struct.compose.duplicate-id` (the places
  model's, plugin › Extensions › Places).
- **Extensions' viewer parts** (`viewerSpec.extensions`, `StructViewerExtension`: `{ id, places }`): their places after
  the spec's, owned by the part's id; a part whose plugin part is neither composed (`plugin.spec.extensions`) nor
  mounted fails creation, `struct.viewer.unknown-extension` (EC-221). A lazy one (`LazyStructViewerExtension`:
  `{ id, stub: { places }, load }`) declares its Scene other rows (`place`, `id`, `label`, `icon`, `when`), drawn as
  placeholders; its chunk loads as its plugin part starts loading, and its rows replace the stubs (same id) once both
  are in: until then the owner reads `loading`, so a picked stub stays. Its other places are given whole in the stub (a
  stage pane, a toolbar button, a menu row) and composed at creation as an eager part's, owned by its id: their views
  are the part's own chunks (`chunkView`, the shell's `lazyView`), so the start carries their ids, labels and `when`s
  only. A chunk that fails, or rows the model refuses (an id taken), leave the owner `failed` with the error: the stub
  says so with Retry, which asks the chunk again; said once (`struct.place.view-threw`). A mounted extension removed
  from the plugin takes its viewer part's entries with it.
- **A part's view** is a `ViewRenderer<StructViewContext>`: the shell's context with `plugin` and `viewer`. Every view
  reads the plugin's models and runs its commands; none reaches the engine.
- **Creation** (`createStructViewer(plugin, element, spec?, options?)`, after the plugin is made): resolve the places;
  the shell, the stage and the status models; the kept layout read; the parts registered with the shell; the `view.*`
  commands mounted on the plugin; the stage bound to the plugin's models; the page rendered into `element` (its root
  `[data-struct-viewer]`, a UI root); Home at start when nothing is loaded and not embedded; the canvas attached when
  `options.canvasHost` is given and the plugin has no view. **Disposal** runs it backwards, writing the pending layout
  first. A creation that fails half way disposes what it made, then rejects (EC-241).
- **One viewer a plugin**: a second fails creation, `struct.viewer.plugin-taken` (its `view.*` and its layout store are
  the first's).
- **Over any plugin**: a toolbar part whose `command` is not composed is not made; the minimal plugin gets the shell
  with what it has.

## Configuration

`StructViewerSpec`'s items (`src/spec.ts`) and their defaults. A host passes a whole spec (`DefaultStructViewerSpec()`
when it passes none; spread it to change a part); an item its spec leaves out takes the default below. The plugin's own
are `config.<area>.<item>` (plugin › Configuration).

| Item                                                                 | Default                                                                                                                                 | Where                      |
| -------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------- | -------------------------- |
| `layout.mode`                                                        | `auto` (desktop, or compact below `compactBelowPx`); `desktop`, `compact`, `embedded`                                                   | Layout                     |
| `layout.compactBelowPx`, `cornerRowBelowPx`                          | 720; 560                                                                                                                                | Layout, Stage              |
| `layout.start`                                                       | none: Home when nothing is loaded                                                                                                       | Layout                     |
| `canvas.effects`, `passes`                                           | left out: the plugin's canvas parts (plugin › Canvas › Parts)                                                                           | Ports › Canvas host, Looks |
| `theme`                                                              | `auto` (the system's light or dark); `light`, `dark`, `blue`, `contrast`                                                                | Themes                     |
| `backgroundFollowsTheme`                                             | on                                                                                                                                      | Themes                     |
| `splash`                                                             | on: the glass empty mark                                                                                                                | Stage                      |
| `badge`                                                              | none; the app sets "Beta": a mark beside the name (Home's heading, Help's top)                                                          | Home, Help                 |
| `places`, `tabs`, `cards`, `toolbar`, `overrides`                    | the built-ins' parts; Home, Scene, Selection, State tree, Snapshots, Animation, Export, `'...'`, History, Settings, Help; `'...'`; none | Composition, Places        |
| `playback.place`, `keepClip`, `expanded`, `autoplayReducedMotion`    | `auto`; off; off; off                                                                                                                   | Stage › Playback, Story    |
| `menu.groupMin`, `placement`, `places`, `forms`                      | 3; `centred`; none; the built-in forms                                                                                                  | Command menu               |
| `selection.summary.namedStructures`, `oneOpen`, `superposeReference` | 3; on; `first`                                                                                                                          | Selection                  |
| `restoreMs`                                                          | 8,000                                                                                                                                   | Selection › Bar, Snapshots |
| `markdown.maxImageHeight`                                            | 320 px                                                                                                                                  | Markdown, Story            |
| `legends.show`, `max`                                                | off; 3                                                                                                                                  | Looks                      |
| `hoverLabel`                                                         | `bottom-right`; `top-right`, `cursor`, `auto`                                                                                           | Stage                      |
| `settings.behaviorsFirst`                                            | the focus's surroundings                                                                                                                | Settings                   |
| `export.frame.maxWaitMs`                                             | 2,000                                                                                                                                   | Export                     |
| `busy.showAfterMs`                                                   | 1,000                                                                                                                                   | Stage                      |
| `bottomRow.reservePx`                                                | 160                                                                                                                                     | Stage                      |
| `overlay.maxPerCorner`                                               | 2 (1 on a narrow stage)                                                                                                                 | Places                     |
| `stagePane.open`, `floating`                                         | `panel`; 420 × 480 px, 12 px in                                                                                                         | Layout                     |

## Layout

- **The shell is `@molstar/ui`'s** (`ShellModel`, `ShellView`): the right group docked beside the stage, the rail its
  strip (head: Home; strip: the work; foot: History, Settings, Help; the Theme item under the foot), compact below
  `layout.compactBelowPx` (720) of the viewer's own width, embedded by `layout.mode` only. A tab's `dock` is its part of
  the rail; its order the `tabs` list's, an extension's after the viewer's own in its part (the PyMOL / VMD console: the
  strip, after Export). The foot is the viewer's (History, Settings, Help); a tool to work with is in the strip. The
  compact bar holds a tab with `compactBar` (default: not at the foot), the rest under its More (the console:
  `compactBar: false`). The button that brings a hidden rail back wears the icon of the view at the rail's head (Home's,
  the `molstar` mark), and the same mark where the spec's tabs have none there.
- **Every side panel docks as Scene does** (the author, 2026-11-30): the `card` parts (Story, an extension's) and the
  docked stage panes are the shell's on-demand views (ui shell §2, hidden views): in the panel, hidden until opened, on
  the rail (after the tabs) while open, resizable with the panel, one at a time; another panel shown over one leaves it
  open (Settings never closes the PAE pane); its ✕ hides it, the panel it was opened over shown again (none: the panel
  folds). A saved layout leaves them out (they open when asked). The shell's card layer is unused: a layer over the
  panel could not be resized and hid the panel under it. A `card` part's `persistent` and `widthPx` are ignored.
- **Who moves what** (ui shell §2, chosen views): the viewer's own views stay where it puts them (the shell's default
  `moves: 'chosen'`); the `card` parts (an extension's panels) opt in (`moves: true`): the person moves them by the
  shell's layout rows. The viewer's own calls (a pane's Pop out and Dock: the shell's `move` and `dock`) move any view.
  Why: the viewer's frame is its design; the panels an extension brings have no better place than the one a person
  picks.
- **Moving between views is a command** (`view.open`, `view.show-section`, `view.back`, `view.close`, `view.pop-out`,
  `view.dock`, `view.expand`, `view.fullscreen`, `view.reset-layout`, `view.show-tabs`, `view.set-layout`, `view.xr`,
  `view.next-theme`, `view.legends` (show, hide, toggle; kept in the settings' `layout.legends` over
  `viewerSpec.legends.show`); effect `view`, never a step). `view.back`, `view.reset-layout` and `view.undo-layout`
  (mod+alt+Z, no other command's key) are the shell's own (`shellCommands`, ui shell §3.9: their titles, icons and
  rules; a person's reset one step of the shell's layout undo, where each view was left forgotten with it, back with its
  undo); `view.expand` and `view.fullscreen` stay the viewer's while the shell's take no `on`. They are the page's: the
  viewer mounts them on its plugin as the `viewer` extension and removes them with itself, so a headless plugin has
  none. A view is named by its part id or its last segment (`scene`); an unknown one fails `struct.viewer.unknown-view`,
  one several parts end in `struct.viewer.ambiguous-view` naming them. Why: a host's rail, a key and ours do the same. A
  run by the person (`origin`) is said to the shell as theirs, under the viewer's rules (no undo step).
- **Stage panes** (`stage-pane` parts, `panes.ts`, F-SHELL-17): docked in the panel (on-demand, above) or a window over
  the canvas, kept inside the stage when moved, resized or the stage shrinks (the shell's windows, EC-359); the bottom
  sheet when compact (never a third column). Their chrome (the title bar's buttons, the strip of names) is a chunk
  loaded at the first open (`pane-view.tsx`, `loadPaneChrome`): the start carries the list and the commands only. A
  pane's `when(viewer)` (optional) closes it when it turns false; `view.open` of one whose `when` is false fails
  `struct.viewer.view-unavailable`. A pane's toolbar button names it (`ToolbarPart.pane`): pressed while the pane is
  open and on screen (a docked pane covered by another panel of its group is open on the rail, not pressed), a press
  shows it (its `command`, else `view.open`) or, shown, closes it. The open list follows the shell's changes, one an act
  (ui shell §2, Who did it), so a move's steps are no close; a pane a hold hides is still open. A pane's marks are
  `highlight.mark`s owned by its id: cleared (`highlight.unmark { owner }`) when it leaves the open list (closed, its
  `when` false, none showing), kept while another pane's tab shows (EC-226). `viewer.panes` is the open list (a pane's
  toolbar button is pressed while its id is in it). `view.open` opens one where the person left it (the shell's: ui
  shell §2, A place kept; floating stays floating), else at `stagePane.open` (its `home`: the panel or a window);
  `view.pop-out` floats it at its last box, else in the canvas's first free corner below the bands over it, one the
  legends or another window show in taken (the shell's `windowCorners`; all taken: cascaded below the bands),
  `stagePane.floating` (420 × 480, 12 px in), drawn over every stage chrome (the shell's windows are over its region's
  dividers: a band's never crosses a pane, ui shell §3.4); `view.dock` puts it back; `view.close` closes it. The title
  bar: Pop out (docked; its ✕ goes back to the panel it was opened over), Dock (floating). One open pane shows its title
  only; two or more their names over the body as a `Segmented` while they fit, else a Plot select (ui's styles §5,
  `segmentedFits`; never a second tab strip), switching keeps the others open, the list emptied when none shows. Not a
  pane: `struct.viewer.not-a-pane`. `view.reset-layout` forgets every kept place.
- **A conditional tab** (`rail-tab` with `when`): on the rail while it holds; when it turns false while open, the tab
  shown before it opens (the shell's giving way, ui shell §2 Visible flags; EC-209); its place in a kept layout stays
  (EC-202).
- **Pages** (`page` parts): the full main area, opaque, over the stage (the shell's page layer), off the rail; opened by
  a command (`view.open` names one, its `context` the shell's subject); a page whose `command` the plugin lacks is not
  made. The default viewer has none (the state tree is a docked panel: State tree).
- **The rail's corner** (`rail-item` parts): an item with `corner` is the rail's last button in the shell's bottom-right
  corner, kept when the rail runs short: the command menu's place (`core.rail.commands`, Command menu); other items sit
  under the foot (the Theme item's place).
- **The kept layout** (`layoutStore`): the shell's keeper (`keepLayout`, ui shell §2 Persistence) over a port on the
  plugin's `layout` store: the shell's `save()`, where each pane and band was left in it (`places`), written by
  `settings.set` the keeper's 150 ms after the last layout change, on `StructViewerOptions.timers`; read back at
  creation (restored before the parts register, so they land where the person left them). A store that has the panes'
  places and the bands' sizes beside the shell's layout (`panes`, `bands`) reads them into its `places`; the next write
  leaves them out. Embedded keeps nothing (F-SHELL-10). Never in a session or a snapshot. `viewer.settle()` (after the
  plugin's) and `dispose()` write what waits: no write runs later from its timer, inside another test or after the
  viewer. Why: the debounce's timer outliving a settle put a `settings.set` into other tests' recorded runs on a slow
  machine.
- **Changed marks** (`changed-marks.ts`, `followChangedViews`; ui shell §3.2): three tabs change out of sight and say so
  on their button with the shell's mark (`markChanged`): **History** when the Log gets a warning or an error (or one
  written again: its count), **Snapshots** when a step appears that was not there (a command, a load; not while the
  history restores (an undo, a redo, a rolled-back run: the person's own); a step is told by its engine id, so a retake
  is another), **State tree** when a cell fails that had not (a ref newly failed). What is there when the viewer starts
  is no change; info, success and debug lines mark nothing. The shell marks a view not shown only and clears the mark
  when it shows, so a change the person makes in a view is never marked. A tab the viewer does not have (the State tree
  without `state.get`) is not marked. A cell's failure is read off the engine's cells each write
  (`stateTree.failedAmong`, a pass over the cells), never the node list: the tree derives nothing while its tab is
  unopened. Stopping the viewer stops the marks. Why: the three change from elsewhere (a load's warning, a story's step,
  a rebuild's failure) with nothing on the rail to say so.

## Places

The viewer's places (`spec.ts`' parts; the design's list, plugin › Extensions › Places): a part's `place` names one, its
`id` reaches it in the order lists and the overrides (`null` removes; a patch keeps the part's `id` and `place`). A
host's or an extension's viewer part is entries in `viewerSpec.places`, after the built-ins. `viewer.places` is the
resolution. Built: `rail-tab` (Layout; its `heading` a view for its header, its `actions` what goes in its header after
the title, ui shell's `actions`: Selection's Queries), `card`, `stage-pane` (Layout), `stage-top` (Stage),
`canvas-toolbar` (Stage), `rail-item`, `canvas-overlay`, the menu rows, `scene-row-part`, `editor`, and the sections
(`home-import`, `selection-section`, `settings-section`, `export-section`, `export-output`, `canvas-section`,
`inspector-section`: a view's `SectionList`). The plugin's own places are its parts' (palette prefixes: `menu.prefixes`,
a lazy part's `stub.prefixes` before it loads; label lines: `labels`; load options: `formats`; tool modes: `tools`;
sequence tracks: `sequenceTracks`, plugin › Sequence), and `scene-other-row` (Scene › Other rows).

- **Extensions are trusted** (plugin › Extensions › Trust): their views run in the page as the person, no sandbox; the
  places only keep a failing one from taking the shell down. A `when` factory (a tab's, a pane's, an overlay's) that
  throws leaves its entry out (`placeState`); a view whose mount throws draws nothing (`mountPlace`,
  `struct.place.view-threw`); a menu row whose `args` throw runs nothing (`struct.place.args-threw`); each said once a
  plugin, a warning. A lazy chunk that fails to load leaves one line in its place with Retry (the shell's `lazyView`, ui
  shell §2 Lazy views; `chunkView` for an extension's part).
- **One places model** (`viewer.places.model`, the plugin's `PlacesModel`, plugin › Extensions › Places): every entry,
  the spec's first (owner `viewer`), then each extension's, one id each. A per-context place (the menu rows, a scene row
  part, a Scene other row) is read from it (`placeEntries`, `shown`): its `when` asked there, again each time the place
  is drawn (a menu at its opening), and a `when` that returns a state is followed by the view (EC-40, EC-222); one that
  throws is left out, said once a viewer in the log (`struct.place.when-threw`, a warning). Why one: two resolutions of
  one contract drift, and the extensions get one. The `when` factories (a tab's, a pane's, an overlay's) stay the
  viewer's (`placeState`), and the order lists and overrides `resolvePlaces`'.
- **Canvas overlay** (`canvas-overlay`, `overlays.tsx`): a view in a corner (`top-left`, `top-right`, `bottom-left`,
  `bottom-right`) while its `when(viewer)` holds, after the corner's own chrome (the story's and the frames' bar, the
  legends, the status line, the toolbar), in ui's corner stack (corner-stack §1); the first
  `viewerSpec.overlay.maxPerCorner` (2) shown, one on a narrow stage (`StageModel.compact`), the rest behind the stack's
  "N more". Never in the image export: the export draws the engine's overlays (axes, scale, legend); an extension's
  overlay into the image is open (TODO). Why a cap: a corner never covers the structure.
- **A view that takes Escape** (a stage pane, a card, an overlay of an extension's) calls `preventDefault` on the key it
  handled: Escape's one order (Command menu) skips a prevented key, so the viewer's later rungs (the tool, the menu, the
  focus and the selection) never run on the same press. Why: one press, one rung.
- **Scene row part** (`scene-row-part`, `views/scene/scene-places.tsx`): a view on each node row its `when(node)` holds
  for, before the row's eye (a badge, a value, an eye of its own); its context the view's with `node`. A `when` that
  returns a state is followed: the row's parts are asked again when it changes (EC-40); a menu row's is read at each
  opening.
- **Editor** (`editor`): a `ParamEditor` by key (`{ provider }`: `representation:<name>`, `color-theme:<name>`, …;
  `{ format }`; `{ type }`) in the viewer's one registry, `viewer.editors`, which every form of the viewer draws with
  (Scene's inspector, the state tree's cell form). One that throws gives the row back to its own control (EC-250), said
  once (`struct.place.view-threw`).
- **Sequence track** (the plugin part's `sequenceTracks`, plugin › Sequence): the Sequence row's Add track and the
  inspector's track list read `plugin.models.sequence.tracks` (the built-ins, then the extensions').
- **Menu rows** (`atom-menu`, `summary-menu`, `node-menu`; `menuRows`): a label, an icon, a `command` run with
  `args(on)` as the person's, `when(on)` on the target (`{ target }`: the atom's, the selection) or the node
  (`{ node }`), with `plugin` (the viewer's: a `when` reads its models); left out when its command is not composed. The
  atom menu's after its own rows (Copy address; past nine, under More…: Selection › Menus), the selection summary's
  before More in Selection, a node's after its own; the first separated.

## Stage

- **The stage is `@molstar/ui`'s** (`Stage`, `StageModel`): the canvas (`[data-struct-canvas]`, the canvas host's) and
  the chrome over it in the canvas's ink. `bindStage`: empty while the scene has no root, busy while a task runs, the
  background (the shown one over the look's), the hover's lines; the same hover again writes nothing (the hover path
  allocates nothing new).
- **Hover label** (F-FOCUS-6; `viewerSpec.hoverLabel`): the stage's label of the hover's lines, placed by the spec:
  `bottom-right` (default: v5's place, above the toolbar's pill, never covering it), `top-right` (below the band),
  `cursor` (beside the pointer, never under it, kept inside the stage), `auto` (the bottom right, beside the pointer on
  a small stage). `hoverPlacement` maps it to the stage's (`@molstar/ui`'s `corner` is the bottom right). Why: the
  author's choice, the bottom right by default, the pointer optional.
- **The toolbar** (`canvas-toolbar` parts): blocks by `group` in the parts' order, `more` (or `where: 'more'`) under one
  More button; shown once something is loaded; folded to one button below `layout.cornerRowBelowPx` (560) of the stage's
  width. The default pill, minimal (the author, 2026-11-26: "maybe we just need the interact / select mode, reset camera
  and then rest under the 'more' menu"): Clear focus while something is focused (Escape's own command, `focus.escape`,
  so its key is the button's; `locate-off`; leftmost, so the pill grows away from the corner), Interact | Select, a
  switch (each sets its mode, the one on pressed; Select's level as a badge and menu: Atom to Structure, then the
  heading All instances with Atom, Residue, Chain, each its own icon; then a group per other kind in the scene, one
  level kept per kind (`selection.set-granularity { kind, level }`): Volume (Cell, Segment, Whole volume), Shape (Group,
  Instance, Whole shape), Particles (Particle, Whole list), the structure's levels then headed Structure; the badge is
  the structure's), Reset camera (Orient, Reset axes: v5's), Expand (pressed while expanded; one click, no menu: the
  author, 2026-11-30), then More. Why Clear focus there: a click focuses, and its visuals had no way off on the canvas
  (the selection bar shows only with a selection); the bar has no Unfocus of its own since. Why Expand on the pill: the
  author's ask (2026-11-27). **More** is named for what it holds, "View options" (`MoreLabel`, icon `monitor-cog`; no
  heading: the button names it; a divider between groups only): the view (Spin, pressed while it spins; Measure, a
  submenu of its kinds: Distance, Angle, Dihedral, Label, each the tool on in that kind, pressed while on, Selection ›
  Tools; Illumination, checked while the look's illumination is on, a `canvas.set`; XR, shown while the browser offers
  an immersive session for the canvas (the device's `xr`: `auto`; `always` shows it greyed with why, `never` hides it),
  checked while presenting, `view.xr`), the panels it opens (Canvas settings, Export, Sequence: Scene with the Sequence
  row picked, its inspector below), then the layout (Layout modes, below). A More row keeps its toggle's check and its
  menu as a submenu; the rows follow their parts' states (`ToolbarPart.visible`, a state `menu`) and their commands: a
  row appears, greys or ungreys as its state changes, so nothing is decided before the shell is mounted (Fullscreen was
  greyed for good by the reason the shell held before it knew). A row's run closes the menu.
- **A part names a command** (`command`, `values`; ui's action §1), under the part's `label` and `icon`: its key as the
  person has it, its state, its reason; a press is the person's. Absent from the plugin, the part is not shown. A part
  that does one of two things by what is on (`run`, `on`: Measure's switch, Illumination, a pane's button) or only holds
  a menu is its own, says its key by `keys` (`commandKey`) and what it needs by `needs`. The status line's Undo and
  Redo, the rail's command menu and the canvas menu's rows name theirs the same way. Why: a key edited in Help is right
  in every tip.
- **Layout modes** (v5's layout, from the view menu's Layout group; Expand is the pill's): Fullscreen (the viewer's root
  in the browser's fullscreen, `view.fullscreen`; greyed only where the page does not allow it, with why; with Expand
  on, the canvas alone: v5's `expandToFullscreen`), Show controls or Hide controls (the rail and the panel,
  `view.show-tabs`: v5's `showControls`; the row says what it does now, no check: a part's `labelOf`), Controls › Panel:
  Full, Collapsed, Hidden (`view.set-layout { panel }`: the panel open, folded to the rail, gone with the rail: v5's
  `regionState` of the controls) and Display: By the width, Beside the canvas, Bottom sheet
  (`view.set-layout { controls }`, the shell's `setModeOption`: `auto`, `desktop`, `compact`; v5's `controlsDisplay`
  `reactive`, `outside` and `landscape`, `portrait`; not offered embedded, and refused there,
  `struct.viewer.embedded-layout`: embedded is the host's, and leaving it would be for good). v5's other regions: the
  top (the sequence) is the Sequence row's style (None hides the band), the left (the state tree) and the bottom (the
  log) are the State tree and History tabs. Not saved: the layout is (Layout).
- **The empty canvas's mark** is the Mol\* wordmark as glass (`parts/splash/`: `GlassEmptyMark`, given to ui's `Stage`):
  `GlassSplash`, the wordmark large (`parts/logo/glass.ts`, travel 1, the splash's gathering; `data-msui-splash`): one
  canvas sized for its pieces; it assembles each time it shows (its scope becomes active), leans under the pointer,
  shatters on a press and gathers again. It asks for frames only while something moves, never at rest, never while
  hidden (scope paused) or off screen (`IntersectionObserver`: what was to come is asked for when it is back). Reduced
  motion (followed as it changes: on, the word whole and still at once) or no 2D canvas: one still frame. Glass only:
  other fields come with their own spec.
- **The glass reads the page only at changes**: its colors (tokens, ui styles §1.1) and pixel ratio as it shows and
  again on a theme switch (`onThemeChange`) or a ratio change (a `resolution` query for the ratio now), one frame drawn
  then; the pointer's box as numbers, read as the pointer comes in and again after a scroll or a resize. A move or a
  frame allocates nothing. Its name is `labels.mark` (`WordmarkLabels`: the word it draws).
- The logo's colors are tokens (`--struct-logo-1` … `-4`, `parts/logo/logo.css`; lighter on a dark scheme by
  `light-dark()`): the wordmark's gradient and its glass read them, and a host may set them.
- **The bottom row** (`StageModel.row`): the selection bar's (`selection`), the tool's hint (`tool`, Selection) and the
  playing frames' chip (`trajectory`, Trajectory), the newest nearest the toolbar. The status line is one, unscoped: the
  stage is one pane (a pane's status scope comes with split stages).
- **Status** (`statusBridge`, F-SHELL-11): a finished commit or output with a message (Undo on a commit), an undo
  (Redo), a redo (Undo), a failure (Retry when it failed, Show: the Log at its problems), a refusal (a warning), a
  cancelled run ("Cancelled … · nothing changed"); a load's or a removal's message stays longer (`costly`, ui's status
  §1); the viewer's own `view.*` succeed silently, their failures show; a quiet run (`e.quiet`, plugin › Reporting ›
  Tasks: the Export preview's, a session's thumbnail) says nothing; a drag says nothing until it ends: its last run's
  words, once, when its step is made (`e.gestureOpen`, then `history`'s `committed`), none when it is cancelled, a
  failure at once; a gesture whose runs are steps of their own says the same words once. Its messages go into
  `plugin.models.log` as Messages (no source), once: a run that threw is the runner's entry already, a cancel is not
  logged (`post(…, { log: false })`). A click on the message opens History, its Log under the steps, the message's entry
  read whole; a click on a task's pill opens History, the focus on its row at the head; Escape in either gives the focus
  back. Running root tasks past `config.reporting.tasks.showAfterMs`, each with its children as its parts, progress and
  Cancel (`plugin.models.tasks.cancel`: a part's Cancel aborts its root). **A root's pill shows its lead part's
  progress** (`taskLead`: its own when it reports one, else the latest-started download's bytes: a parse part never
  takes the bar over, and a second download leads once it starts; else the latest download of files, "3 of 12 files";
  else the latest part with a total): the bar, and words beside the label: "1.2 of 3.4 MB" (decimal; kB under a
  megabyte) for bytes, else the share ("42 %"). The engine's words are read in one place (`messageKind`:
  "Downloading..." bytes, "Downloading files..." files, pinned by a test); a download with no total says its line ("1.20
  MB", the size alone: the label already says it downloads; a compressed body's length is unknown, so only its bytes so
  far are, in the engine task's `message`); one that says nothing is a spinner. Why: the engine's download is a part of
  the load, and its root reports no total (the pill had no bar). The busy overlay: Busy, below. The pill is the run's
  label and its words; an engine part is `listOnly` (the list's, never a part in the pill), never the engine's own step
  names: the tasks list names an engine part by its line (`partLabel`: "Downloading", "Parsing"; one with no line is not
  listed, "Update Tree" never shows). The bottom row keeps `viewerSpec.bottomRow.reservePx` (160) clear at its middle
  (ui stage `reserve`), where the canvas draws the camera helper's scale line, so a long pill is cut (its label first,
  its words whole) before it runs under it. A person's run refused before it started (it cannot run now, its values do
  not fit) is said too, from the commands' `outcomes` (ui's commands §4.10), unless where it was asked says it (the
  menu's row); it is no log entry. A view does not post what its own run returned: the line would say it twice. In a
  drag a refusal or a failure is said at once, and once.
- **The scale bar**: the camera helper's scale line is the engine's drawing inside the canvas, at the middle of its
  bottom edge by default, the axes in its left corner. The bottom row keeps `reserve` clear for the line (above), the
  status starts past the axes, and where something of the row still lies over either (a selection's bar, a notice at a
  narrow stage), the helper is drawn above it (ui stage §2, What the canvas draws at the bottom; `helperAtBottom`,
  `canvas.setHelperRaise`: no setting, nothing saved, an image's on its own edge). The row stays down. Why: neither is
  read under the other, and the authors: a corner toolbar that jumped up as a bar or a toast came was not fine.
- **Busy** (F-SHELL-12; `viewerSpec.busy.showAfterMs`, 1,000 ms): the overlay holds the app for a running root task that
  holds it (`StructTask.holds`, the task's choice: plugin › Reporting › Tasks; an export, a structural alignment), only
  once it has run the wait: a short one never flashes it, and a quiet run (the preview) is no task. Until then it is the
  status line's pill, past that line's shorter wait; on the overlay it leaves the pill (`StatusTask.overlay`). Its label
  is the task's progress line ("Rendering 3 of 8 tiles"), else its title, then the lead's words (`taskLead`: "· 1.0 of
  4.0 MB"); its progress and Cancel the task's. Why the wait: the overlay is modal, a flash of it reads as a fault; 1 s
  is past the status line's task wait (`config.reporting.tasks.showAfterMs`, 500), so the pill comes first. **Every
  other task is the pill's**: a load never holds the app (its progress and Cancel the pill's; nothing dims or is inert).
  Scene opening after a load (Home) replaces Home in place at once: the shell gives a swap no fade (ui shell §3.8), as a
  fade from transparent stayed part-way while the load's first draw held the frames, the panels read as dimmed for a
  second or more.
- **Hosts** (`hosts-prompt.tsx`, plugin › Security › Files): while an open waits on `plugin.models.hostsPrompt`'s
  pending request, the bottom row's `hosts` slot asks: Allow once, naming each host and what it serves ("rcsb.org: 2
  structures"), or Cancel (nothing opens). It stays until answered (the open waits), never a toast another message
  replaces. Allow once's caption is kept whole (the toolbar's `captionWhole`: never cut, wrapping in the room the bottom
  row gives it on a narrow stage), every other caption cut at 240 px. Why: the hosts are what the person allows, read
  before the press, and a cut caption's tip shows only on hover, never on a touch screen. None without the prompt's
  model (headless and embedded refuse per read).
- **Playback** (`viewerSpec.playback`): `StoryPlaybackBar` in the stage's top-left corner while the place is `stage`
  (`auto` with the Story card closed) and the story has two steps or an animation; the fold kept in the `layout` store
  (`playback.expanded`); under reduced motion a step's animation waits for its play unless `autoplayReducedMotion`. Its
  position ("3 / 48", here and in the Story card) opens the steps' titles in a popover, to go straight to one (ui
  playback, the position). The corner holds the story's bar first, else the playing frames' bar (Trajectory).
- **Bands above the canvas** (`stage-top` parts, `StageTopPart`): each a view with `home: 'band'` at the top
  (`placements.edges: ['top']`), `band.mode: 'push'` and `canvas` (ui shell §2.1, Bands: no header, resizable by its
  inner edge): it takes its own room and the canvas ends below it, so the camera's framing never goes under it (the
  author: "before it took normal space ... in this case it should be taking space"; `over` lay on the canvas and a
  structure's default zoom went behind it); the stage keeps its chrome below it (the content pane's insets), and a
  folded band's button heads the stage's top-right column (`band.foldTo: 'app'`, `FoldedBands`); its fold sits under its
  right end, the part's `endInset` in (the sequence band's 8 px, in line with the tracks: Seq*'s frame inset); shown
  while its `shown(viewer)` holds and closed otherwise (out of the layout: on demand, so a kept layout never brings back
  a band that should not show, and its view unmounts with its brush); its size the shell's band's (ui shell §2.1,
  Bands): what its content wants (`contentHeight`, told as the band's content, `bands.setContent`, as it changes, as the
  band comes back and over any other measure told to the shell, its own observer's: the part's wins), at most
  `band.maxShare` of the main area (the least its parts' `maxShare`, the shell's one for every band, default 0.4: past
  it the band scrolls), else `heightPx` (its `region.size`); a size the person keeps (a drag on its inner edge)
  remembered by the shell (`places`) and shown again at it (a band hidden and shown again, a reload). A double-click on
  its resize bar fits it again (the shell's `bands.fit`), the kept size forgotten. Why its content's height: a fixed one
  cut the band's tracks (the orchestrator's look at 1TQN: the ruler and a sliver of the residues); why a share: many
  tracks never take the canvas.

## Command menu

`views/menu/`: `@molstar/ui`'s `CommandMenu` (commands §5) over `plugin.commands`. `CommandMenuModel` holds everything,
with no DOM; `CommandMenuLayer` draws it in the stage's overlays, the menu's view a chunk loaded at the first open
(`loadCommandMenu`, in ui's `LazyMenu`, which keeps what is typed meanwhile: commands §5.8). Why: the app's start
carries the model only (the view measured 42 kB minified).

- **Centred over the stage wherever it is opened from** (F-CMD-1, `viewerSpec.menu.placement`: `centred`; `anchored`
  opens it under its button, locked to its group): the rail's corner item (`core.rail.commands`, named "Search
  commands", its key its shortcut and a hint as caption: ui's styles §10), mod+K (`view.open-commands`, effect `view`: a
  key, the rail and a host open it the same way; no args toggles it), a family's button at its group
  (`view.open-commands { group, values }`: Preset, Styles; `values`, the family's target, are offered to every command
  picked in that menu), a row's menu on one command (`open({ command, values })`: its sentence is the menu, Esc closes
  it, EC-7). Why the stage: the canvas stays live for previews, and a menu anchored to its button ends up too small.
- **Its icon is `command`** wherever the menu is drawn or named: the rail's corner item, `view.open-commands`' own row
  (the `?` keys' list, the menu's rows) and Home's footer; the console keeps `terminal`, a search field (the menu's own,
  Scene's) keeps `search`. Why: one menu, one icon (the authors: the corner drew `search`, Home's footer `command`);
  `search` is a field's.
- **The plugin's menu model** (`createStructMenu`, plugin › Commands › Menu), made with the viewer and released with it:
  the formats port (`target`), the groups shown from `viewerSpec.menu.groupMin` (3: a group of fewer lists under its
  area; a group the plugin does not show opens the menu at the top), the parts' prefixes, the commands' own forms
  (`viewerSpec.menu.forms`, by command id).
- **Open where it lives** (F-CMD-6, ⌥↵): `viewerSpec.menu.places` by command id (`{ view, section?, title }`; default
  `export.image` → the Export tab), given to the menu as `openIn`; it runs `view.open`. Why the spec's: a Struct\*
  command's definition holds no view (plugin › Commands).
- **Its rules are ui's and the plugin's**: Recent, groups, search, the sentence with the target's completions (a
  `TargetInput` param reads as the `target` format, plugin › Commands), the own form or the Options fold, Run, prefixes,
  the Select group's shared mode. Nothing loaded: the commands that need a loaded structure greyed "Nothing is loaded."
  (EC-6, `struct.command.nothing-loaded`); a failed run keeps the sentence with its error, the caret at the field it
  names (EC-8); a target in two structures, run as typed, fails on its field naming them (`struct.target.ambiguous`).
- **The focus as it closes**: back to what opened it; when that went (a run removed it), the viewer's root (focusable by
  script, no Tab stop), so its keys reach it; a menu key on the page's body right after such a close is still this
  viewer's. Why: mod+K died until a click.
- **Own forms** (`views/menu/forms.tsx`, `viewerSpec.menu.forms`' default, `@molstar/ui` commands §5.4): Show as
  (`representation.set`) with its type strip (`Choices` two columns narrow and four from 360 px); Color by
  (`representation.color-by`) and the palette (`representation.set-palette`) as painted tiles (Looks); each draws its
  field's choices and writes through the invocation. What they replace of v5's controls stays whole: the type's and the
  theme's every param are the commands' `params` groups, in the Options fold (EC-2).
- **The family's target is the viewer's**: opened at a group with `values`, the menu offers them to every command picked
  in it (ui's commands §5.1). No view writes a plugin model (navigation is the app's).
- **Opened while open**: the menu goes first, then opens where asked (the view closes the invocation it showed).
- **Keys**: ui's `rootKeys` over the viewer's root (ui commands §6.7: the focus in it, in a text field, in the open
  menu, on nothing), its content the canvas, which keeps its own path (the engine's), so a key runs once. It runs
  `plugin.commands.handleKey` (the plugin's key input); a key it took is prevented (mod+S, mod+O, mod+K never reach the
  browser). A text field keeps its editing chords, never run on the scene (GATE 2, question 3). While the menu is open
  its keys are its own, but the menu's key (mod+K) closes it. Only the viewer in use reacts (EC-240), after a press on
  its chrome too. Why: the author (2026-12-02), "Cmd + K only works when the canvas has focus". The rail's corner item
  runs `view.open-commands`, as the key does.
- **Closed however the focus moved** (the author, 2026-11-26: "it's very hard to close the command menu if it doesn't
  have focus"): its scrim lets the pointer through (ui's `passThrough`), so the canvas behind stays usable. **Escape's
  one order** wherever the focus is in the viewer, or on nothing (a press on the canvas leaves it on the page's body):
  what has the focus first (a text field's, an open popover's or the menu's own Escape: they prevent it; ui's overlays,
  a popover, a menu, a select's list, a toolbar's menu, a card, take it wherever the focus is: ui shell §4, the
  dismissal rule), then the shell's rungs (its own ladder on its root, inside the viewer's: a view over the content,
  Expand, a maximized pane; ui shell §4), then the viewer's **Escape ladder** (ui's `rootKeys`' on its root, ui shell
  §4): `tool`, the tool's drag and the tool (`tool.escape`, the selection chrome's, EC-345; CLIPPING's drag first), then
  `command-menu`, the topmost overlay; none active, the keymap, whose Escape is the last rung: the focus cleared, else
  the selection (`focus.escape`, plugin › Focus › Escape). On the page's body too, one press one rung: after a press on
  the viewer's chrome the same ladder then the keymap; with the menu open the ladder (the tool, then the menu), unless
  the last press was elsewhere on the page (another viewer, the host's); taken there, the engine's window listener, the
  canvas's keys, never sees it; with the menu closed and the pointer over the canvas, its keys run the same keymap. An
  Escape ending an IME composition, which the ladder leaves (unprevented mid-composition), runs the same rungs, as
  before the ladder. A field's own Escape is the field's (the ladder's rule, decided by the authors): a search with text
  clears it, a draft reverts (ui params §2, `data-msui-escape="own"`), and the tool stays; the next Escape, the field
  empty, ends it. Why: one Escape backs out one layer, and the text is the nearest. The shell's Expand is not the body's
  (its rung is not `unfocused`). Why a ladder of the viewer's own, beside the shell's: the shell's rungs act first
  wherever the focus is inside it, and the body's rules (a press on the chrome, the orphaned menu key) are the viewer's.
  Never in a text field (the key input's rule). Why the focus and the selection on two presses: one press is one rung
  everywhere in the order, and the focus (what a click made) goes before the selection (what the person built, which
  Escape should not lose with it); the cleared selection's Restore stays in the bar's place. **A press outside it**
  closes it and does nothing else: on the page's chrome (a panel, the toolbar, the rail, its own corner item) the press
  and its click are held; on the canvas a click is taken by the plugin's `canvasClicks` port (the viewer extension's),
  no binding run; a drag is no click: it turns the camera and leaves the menu. **Not modal** (no `aria-modal`, no Tab
  trap): with the focus on the page's body, Tab or the menu's key goes back into its input; closing gives the focus back
  to what opened it.
- **Centred on the stage's own rect** (`within`: the scrim, which fills the stage's overlays; ui's `placeWhenLaid`:
  placed once laid out, never from a zero rect, again at each resize), not the viewport's nor the shell's; below the
  stage's narrow width (`layout.cornerRowBelowPx`, 560) it takes the stage's whole width.

## Home

`views/home/` (the `core.tab.home` part): the rail's head. `HomeModel` holds everything, with no DOM (tested in Node);
the view draws it.

- **The session line** (F-HOME-1): `models.session.summary`'s `text` (plugin › Session, Summary), read as it is: "1CBS ·
  1,213 atoms", "2 structures · N atoms · 1 more"; none when empty (the wells are the empty state), none in a
  composition without the session feature. **Clear** beside it runs `session.clear { confirm: true }` as the person's:
  no dialog, the status line's Undo brings it back. Why the plugin's: a host's own panel shows the same line.
- **The wells** (F-LOAD-9): one per `models.loadActions` entry, in its order, the first open, each titled by its action
  with its description muted. MolViewSpec and SeqViewSpec are formats of the file wells, not wells. A well's form is a
  `ParamsFormModel` drawn by `ParamsForm`. The seven built-ins' forms are `home-forms.ts`: each its command's own params
  (plugin › Loading › Params: the one definition, read, never copied) arranged in v5's action's shape, so a person who
  knew v5's finds every field where it was. Download structure is `DownloadStructure`'s: `source` mapped to each
  source's group, the id the `provider` group's pivot (its example id the default), the server mapped to its variant or
  encoding (PDBe's Updated (bcif), …; RCSB's encoding; PDBj), the source's encoding where it has no servers (never again
  in Options), and `options` folded (v5's `type`, `representation`, `asTrajectory`, then the plugin's label, hierarchy,
  assembly, models, visuals). Download density is `DownloadDensity`'s (`source` mapped by v5's ids, PDB X-ray maps
  first; `provider` with the id; the map's type, the detail; Large maps in Options); Download file `DownloadFile`'s
  (URL, format with Zip and Gzip, Is Binary, visuals, by v5's names; then Options); Load trajectory `LoadTrajectory`'s
  (`source`: files, its default, or URLs: a model's URL, format and binary, the coordinates' URL and format; each the
  command's own part params, a format v5's first of its kind with Auto an added option; a file the part's kind's;
  nothing beside the source: the periodic box is Open files', an `.xsc` opened after the trajectory, as in v5); Download
  data the root's `Download` transformer's (URL with its example, Label, Is Binary while As Response is off, As
  Response, Decompress: `data.download`, the data node only); Paste data `data.load-data` (data, format, Options), named
  for what it takes. An option goes into the args only when changed. Why: the author's look (fidelity to v5's actions);
  a test compares each well with v5's action over the same engine, field by field (`home-fidelity.test.ts`; a model's
  bond providers are v5's too), and source by source: what a well adds beside v5's is only the plugin's own options,
  never a field of another source. An extension's action takes its command's own params. A well is made again only when
  the formats it lists change, keeping what was typed. Extensions' own sections go in the `home-import` slot, under the
  wells.
- **Running** a well: the check on what is typed first (`check`): a failure stays at its field (`form.setError`, one
  line under it, `aria-invalid`), nothing runs and nothing is posted, typing clears it (visual-language B9); then the
  command as the person's (`origin: 'person'`), the well's button busy. A failed or cancelled load is the status line's
  (Retry, the hint), the form keeps its values (EC-51). A failed one is also said at the field that names what was asked
  for (`WellSpec.source`: the ids, the URL, the data), until it is typed in, run again or a load of the person's makes
  something (Retry). Why: the status line goes away, and a person corrects the id where they typed it.
- **An entry loaded already** (EC-50): the load skips it and the status line says so with **Load a copy**, which runs
  the same command with `copy: true` (`statusBridge`: any load result whose `skipped` says "loaded already").
- **Open files**: the form's `PD.FileList` is the picker and a drop target (`dropTarget`, `@molstar/ui/dom`): choosing
  or dropping files runs `data.load-files` at once, all of them one call and one step (F-LOAD-4), with the well's
  Options (format, label, assembly); the field is empty again. A drop on the well takes the files and prevents its
  default, so the shell's whole-area drop does not load them twice. A file that is not read is the status line's, with
  the known formats (EC-52). Why at once: choosing is the action; a second Open press is a step for nothing.
- **Scene after a load** (F-HOME-3): a `loaded` event of origin `person` that made something, while Home is the active
  tab of its group, opens Scene (`view.open scene`). Not for a no-op, another origin, or when the person went elsewhere.
- **Home at start** (F-HOME-2): the viewer opens it when nothing is loaded and the layout is not embedded (Composition).
  The first well's first field takes the focus then, so opening an entry is two steps.
- **The footer** "Search every command ⌘K" runs the `core.rail.commands` rail item; none composed, no footer.
- **Look**: every well shows its action's title whole (`Expandable` `fixedTitle`), the description after it muted and
  ending in an ellipsis when room is short; Clear is a row state (visible whenever it exists, not on hover); the heading
  is the glass wordmark (`RailTabPart.heading`); Open files' title carries the readable formats as its tooltip. A well
  the person folded or opened stays so when a well is made again; a well's id includes its action's occurrence.
- **Load a copy** also when other ids committed: beside Undo, loading only the skipped ids.
- **The annotation offer** (F-LOAD-12) is not drawn: it waits for slice-3's annotation extensions behind
  `config.annotations.offer`; no line until then.
- **Narrow**: the shell's sheet; Home keeps its parts.

### Fidelity

Home's wells are v5's load actions, proven by running them, not by a table (the author's look: a map is not the proof).

- **What a well holds** (`home-fidelity.test.ts`): the live form's values before anything is typed, each case switched
  as the view switches it, against v5's params through the same form model: every source, server, variant, encoding, map
  type, detail and example id (PDB `1tqn`, the density's `1tqn` and `emd-8004`). Why the live form: a param's default
  the form never holds (an optional id) is an empty field.
- **The URLs** are v5's builders' (the plugin's `load/_test/v5-urls.test.ts`: v5's actions run over the engine).
- **End to end** (`home-runs.test.ts`): each well run through its command over a recording fetch port (`testing`'s
  `recordingAssets`), each URL answered with a fixture of its kind: the URL asked, the format read, the scene made (a
  structure with its preset, a volume at 1.5 σ). Not headless: the EMDB header's contour level (XML, no `DOMParser` in
  Node) and the picker and drop target themselves.
