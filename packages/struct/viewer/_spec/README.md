# Struct\* viewer: the specification

`@molstar/struct-viewer` (`packages/struct/viewer`): the default UI over a `StructPlugin`, composed from `@molstar/ui`'s
shell and stage. This spec is the behaviour and its reasons; code comments cite its sections (`viewer › Layout`). The
code is the truth for how. Its views' sections land with their lanes (Home, Scene, Selection, …).

| File                | What                                                                                                                                                                                                                    |
| ------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `spec.ts`           | `StructViewerSpec`, the parts' kinds, `DefaultStructViewerSpec` (Composition)                                                                                                                                           |
| `places.ts`         | `resolvePlaces`: overrides, the three order lists, EC-221 (Composition); `composePlaces`: the plugin's places model, lazy viewer parts; `placeEntries`, `menuRows` (Places)                                             |
| `panes.ts`          | `StagePanes`: the stage panes' open list, `when`, marks; their chrome the chunk `pane-view.tsx` (Layout)                                                                                                                |
| `overlays.tsx`      | the canvas overlays, a corner's stack and its "N more" (Places)                                                                                                                                                         |
| `viewer.tsx`        | `createStructViewer`, `StructViewer`: creation and disposal (Composition)                                                                                                                                               |
| `commands.ts`       | the `view.*` commands, mounted as the `viewer` extension (Layout)                                                                                                                                                       |
| `changed-marks.ts`  | `followChangedViews`: the tabs changed out of sight, marked on the shell (Layout, Changed marks)                                                                                                                        |
| `layout.ts`         | `PanePlaces`: the panes' places and the kept layout, the shell's `keepLayout` over `layoutStore` (Layout)                                                                                                               |
| `views.tsx`         | the default parts: the rail's tabs, the cards, the toolbar's buttons (Layout, Stage)                                                                                                                                    |
| `views/home/`       | Home: `home-model.ts`, `home-forms.ts`, `home-view.tsx` (Home)                                                                                                                                                          |
| `views/scene/`      | Scene: `scene-tree.ts`, its node menus `scene-menus.ts`, `scene-inspector.ts`, `scene-focus.ts`, `scene-view.tsx` (Scene), `scene-inspector-view.tsx` (its inspector), `scene-shared.tsx` (what they share)             |
| `views/menu/`       | the command menu: `menu-model.ts`, `menu-view.tsx` (Command menu)                                                                                                                                                       |
| `views/selection/`  | Selection: `selection-model.ts`, `selection-view.tsx`; the bar and menus: `selection-bar.ts`, `selection-bar-view.tsx` (Selection)                                                                                      |
| `views/volume/`     | Volume: `volume-rows.ts` (Scene's rows), the chunk's `volume-inspector.ts` and `volume-view.tsx` (Volume)                                                                                                               |
| `views/help/`       | Help: `help-model.ts`, `help-view.tsx`, the chunk's `help-tab.ts` (Help)                                                                                                                                                |
| `views/sequence/`   | the band (`sequence-band.ts`, its chunk `band-view.ts`), the Sequence node's words and menu (`sequence-menu.ts`), its inspector (`sequence-inspector*`, `group-inspector.tsx`) (Sequence)                               |
| `views/state-tree/` | the state tree page: `state-tree-model.ts` (headless), the chunk's `state-tree-page.tsx`, its loader `state-tree-view.ts` (State tree)                                                                                  |
| `views/trajectory/` | the frames' timeline (`frames.ts`), the picked group rows and framed structures (`frame-rows.ts`), the frame row (`frame-row.tsx`), its inspector, the chip and bar (`frames-bar.tsx`, `frames-views.tsx`) (Trajectory) |
| `stage.tsx`         | `StructStage`, `bindStage`, `toolbarGroups` (Stage)                                                                                                                                                                     |
| `bands.ts`          | the bands over the canvas on the shell's bands: when they show, their content's height told, their kept size in the store (Stage)                                                                                       |
| `status.ts`         | `statusBridge`: the plugin's runs and tasks on the status column, the busy overlay (Stage)                                                                                                                              |
| `playback.tsx`      | the playback bar's host pieces (Stage › Playback)                                                                                                                                                                       |
| `ports.ts`          | `domPorts`, `frameClock`, `domMediaPort` (Ports)                                                                                                                                                                        |
| `theme.ts`          | the UI theme, the viewer's CSS (Themes)                                                                                                                                                                                 |
| `_lint/`            | the visual language's lint-able subset (Visual language › Lint)                                                                                                                                                         |
| `host-params.ts`    | `@molstar/struct-viewer/host-params`: `readHostParams`, v5's URL parameters by name into the hosts' options and loads (Hosts › Parameters)                                                                              |
| `element.ts`        | `@molstar/struct-viewer/element`: `<struct-viewer>`, `defineStructViewerElement` (Hosts › The custom element)                                                                                                           |
| `host.ts`           | `@molstar/struct-viewer/host`: `StructHostOptions` (v5's options), `StructHostLoad` (v5's loading calls), `createStructViewerHost` (Hosts)                                                                              |

## Names

Every name a host writes is exported from the root (`src/index.ts`): `createStructViewer`, `StructViewer`,
`StructViewerOptions`, `StructViewerSpec`, `DefaultStructViewerSpec`, the parts' types (`RailTabPart`, `CardPart`,
`StagePanePart`, `ToolbarPart`, `SectionPart`, `CanvasOverlayPart`, `MenuRowPart`, `PlaceContribution`, `PlaceOrder`,
`StructViewContext`), `domPorts`, the playback pieces, the theme's, the menu's (`CommandMenuModel`,
`StructViewerMenuSpec`, `MenuPlace`, `MenuRequest`). It imports the plugin's root, `/default` and `/commands/menu` (the
menu's model, apart so a host without a menu loads none) only (plugin › Names). Why: the viewer is a host of the plugin
like any other; what it needs that the root lacks is the plugin's to add.

- **Imports**: `@molstar/struct-plugin` (root, `/default`), `@molstar/ui` (any module), `@molstar/core`;
  `@molstar/graphics` only for the canvas host (Ports › Canvas host); never `@molstar/plugin` (lint). Why: the engine is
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
| `canvas.effects`, `passes`                                           | left out: the built-in sets, composed by the canvas host (`DefaultCanvasEffects`, `DefaultPasses`)                                      | Ports › Canvas host, Looks |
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
  `compactBar: false`).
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
  rules; a person's reset one step of the shell's layout undo, the panes' kept places forgotten with it once it ran,
  back with its undo); `view.expand` and `view.fullscreen` stay the viewer's while the shell's take no `on`. They are
  the page's: the viewer mounts them on its plugin as the `viewer` extension and removes them with itself, so a headless
  plugin has none. A view is named by its part id or its last segment (`scene`); an unknown one fails
  `struct.viewer.unknown-view`, one several parts end in `struct.viewer.ambiguous-view` naming them. Why: a host's rail,
  a key and ours do the same.
- **Stage panes** (`stage-pane` parts, `panes.ts`, F-SHELL-17): docked in the panel (on-demand, above) or a window over
  the canvas, kept inside the stage when moved, resized or the stage shrinks (the shell's windows, EC-359); the bottom
  sheet when compact (never a third column). Their chrome (the title bar's buttons, the strip of names) is a chunk
  loaded at the first open (`pane-view.tsx`, `loadPaneChrome`): the start carries the list and the commands only. A
  pane's `when(viewer)` (optional) closes it when it turns false; `view.open` of one whose `when` is false fails
  `struct.viewer.view-unavailable`. A pane's toolbar button names it (`ToolbarPart.pane`): pressed while the pane is
  open and on screen (a docked pane covered by another panel of its group is open on the rail, not pressed), a press
  shows it (its `command`, else `view.open`) or, shown, closes it. A pane's marks are `highlight.mark`s owned by its id:
  cleared (`highlight.unmark { owner }`) when it leaves the open list (closed, its `when` false, none showing), kept
  while another pane's tab shows (EC-226). `viewer.panes` is the open list (a pane's toolbar button is pressed while its
  id is in it). `view.open` opens one where the person left it (the kept place: floating stays floating), else at
  `stagePane.open`; `view.pop-out` floats it at its kept box, else in the stage's first free top corner below the bands
  over the canvas (`stage-top`, their heights now: `PanePlaces`' `top`), `stagePane.floating` (420 × 480, 12 px in),
  drawn over every stage chrome (the shell's windows are over its region's dividers: a band's never crosses a pane, ui
  shell §3.4); `view.dock` puts it back; `view.close` closes it. The title bar: Pop out (docked; its ✕ goes back to the
  panel it was opened over), Dock (floating). One open pane shows its title only; two or more their names over the body
  as a `Segmented` while they fit, else a Plot select (ui's styles §5, `segmentedFits`; never a second tab strip),
  switching keeps the others open, the list emptied when none shows. Not a pane: `struct.viewer.not-a-pane`.
  `view.reset-layout` forgets every kept place.
- **A conditional tab** (`rail-tab` with `when`): on the rail while it holds; when it turns false while open, the tab
  shown before it opens (the shell's giving way, ui shell §2 Visible flags; EC-209); its place in a kept layout stays
  (EC-202).
- **Pages** (`page` parts): the full main area, opaque, over the stage (the shell's page layer), off the rail; opened by
  a command (`view.open` names one, its `context` the shell's subject); a page whose `command` the plugin lacks is not
  made. The default viewer has none (the state tree is a docked panel: State tree).
- **The rail's corner** (`rail-item` parts): an item with `corner` is the rail's last button in the shell's bottom-right
  corner, kept when the rail runs short: the command menu's place (`core.rail.commands`, Command menu); other items sit
  under the foot (the Theme item's place).
- **The kept layout** (`PanePlaces`): the shell's keeper (`keepLayout`, ui shell §2 Persistence) over a port on the
  plugin's `layout` store (`layoutStore`): the shell's `save()` and each pane's place (docked or floating, its box),
  written by `settings.set` the keeper's 150 ms after the last layout write, on `StructViewerOptions.timers`; read back
  at creation (restored before the parts register, so they land where the person left them). Embedded keeps nothing
  (F-SHELL-10). Never in a session or a snapshot. `viewer.settle()` (after the plugin's) and `dispose()` write what
  waits: no write runs later from its timer, inside another test or after the viewer. Why: the debounce's timer
  outliving a settle put a `settings.set` into other tests' recorded runs on a slow machine. A new floating pane's
  corner is the shell's `freeCorner` (ui shell §2, Window geometry), what shows in a corner taking it.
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
  legends, the status line, the toolbar), stacked; the first `viewerSpec.overlay.maxPerCorner` (2) shown, one on a
  narrow stage (`StageModel.compact`), the rest behind the corner's "N more" (pressed: all, "Fewer"). Never in the image
  export: the export draws the engine's overlays (axes, scale, legend); an extension's overlay into the image is open
  (TODO). Why a cap: a corner never covers the structure.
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
  and then rest under the 'more' menu"): Clear focus while something is focused (`focus.clear`, `locate-off`, "Clear
  focus (Esc)"; leftmost, so the pill grows away from the corner), Interact | Select, a switch (each sets its mode, the
  one on pressed; Select's level as a badge and menu: Atom to Structure, then the heading All instances with Atom,
  Residue, Chain, each its own icon; then a group per other kind in the scene, one level kept per kind
  (`selection.set-granularity { kind, level }`): Volume (Cell, Segment, Whole volume), Shape (Group, Instance, Whole
  shape), Particles (Particle, Whole list), the structure's levels then headed Structure; the badge is the structure's),
  Reset camera (Orient, Reset axes: v5's), Expand (pressed while expanded; one click, no menu: the author, 2026-11-30),
  then More. Why Clear focus there: a click focuses, and its visuals had no way off on the canvas (the selection bar
  shows only with a selection); the bar has no Unfocus of its own since. Why Expand on the pill: the author's ask
  (2026-11-27). **More** is named for what it holds, "View options" (`MoreLabel`, icon `monitor-cog`; no heading: the
  button names it; a divider between groups only): the view (Spin, pressed while it spins; Measure, a submenu of its
  kinds: Distance, Angle, Dihedral, Label, each the tool on in that kind, pressed while on, Selection › Tools;
  Illumination, checked while the look's illumination is on, a `canvas.set`; XR, shown while the browser offers an
  immersive session for the canvas (the device's `xr`: `auto`; `always` shows it greyed with why, `never` hides it),
  checked while presenting, `view.xr`), the panels it opens (Canvas settings, Export, Sequence: Scene with the Sequence
  row picked, its inspector below), then the layout (Layout modes, below). A More row keeps its toggle's check and its
  menu as a submenu; the rows follow their parts' states (`ToolbarPart.visible`, `disabled`, a state `menu`): a row
  appears, greys or ungreys as its state changes, so nothing is decided before the shell is mounted (Fullscreen was
  greyed for good by the reason the shell held before it knew). A row's run closes the menu.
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
- **The bottom row** (`StageModel.row`): the selection bar's (`selection`), the tool's hint (`tool`, Selection) and the
  playing frames' chip (`trajectory`, Trajectory), the newest nearest the toolbar. `@molstar/ui`'s `StatusChips` are not
  used: the stage's chips are these slots. The status line is one, unscoped: the stage is one pane (a pane's status
  scope comes with split stages).
- **Status** (`statusBridge`, F-SHELL-11): a finished commit or output with a message (Undo on a commit), an undo
  (Redo), a redo (Undo), a failure (Retry when it failed, Show: the Log at its problems), a refusal (a warning), a
  cancelled run ("Cancelled … · nothing changed"); a load's or a removal's message stays longer (`costly`, ui's status
  §1); the viewer's own `view.*` succeed silently, their failures show; a quiet run (`e.quiet`, plugin › Reporting ›
  Tasks: the Export preview's, a session's thumbnail) says nothing; a gesture's runs (`e.gesture`, a drag's sends) say
  the same words once. Its messages go into `plugin.models.log` as Messages (no source), once: a run that threw is the
  runner's entry already, a cancel is not logged (`post(…, { log: false })`). A click on the message opens History, its
  Log under the steps. Running root tasks past `config.reporting.tasks.showAfterMs`, each with its children as its
  parts, progress and Cancel (`plugin.models.tasks.cancel`: a part's Cancel aborts its root). **A root's pill shows its
  lead part's progress** (`taskLead`: its own when it reports one, else the latest-started download's bytes: a parse
  part never takes the bar over, and a second download leads once it starts; else the latest download of files, "3 of 12
  files"; else the latest part with a total): the bar, and words beside the label: "1.2 of 3.4 MB" (decimal; kB under a
  megabyte) for bytes, else the share ("42 %"). The engine's words are read in one place (`messageKind`:
  "Downloading..." bytes, "Downloading files..." files, pinned by a test); a download with no total says its line ("1.20
  MB", the size alone: the label already says it downloads; a compressed body's length is unknown, so only its bytes so
  far are, in the engine task's `message`); one that says nothing is a spinner. Why: the engine's download is a part of
  the load, and its root reports no total (the pill had no bar). The busy overlay: Busy, below. The pill is the run's
  label and its words; an engine part is `listOnly` (the list's, never a part in the pill), never the engine's own step
  names: the tasks list names an engine part by its line (`partLabel`: "Downloading", "Parsing"; one with no line is not
  listed, "Update Tree" never shows). The bottom row keeps `viewerSpec.bottomRow.reservePx` (160) clear at its middle
  (ui stage `reserve`), where the canvas draws the camera helper's scale line, so a long pill is cut (its label first,
  its words whole) before it runs under it.
- **The scale bar**: the camera helper's scale line is the engine's drawing inside the canvas, at the middle of its
  bottom edge by default; the bottom row keeps `reserve` clear for it (above) and otherwise stays down (ui stage §2, The
  bottom row stays down): at a narrow stage a notice, a row's bar or the toolbar may cover it. Why: the authors:
  "covering the scale bar sometimes is fine"; a corner toolbar that jumped up as a bar or a toast came was not.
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
  folded band's button heads the stage's top-right column (`band.foldTo: 'app'`, `FoldedBands`); its fold sits at the
  part's `endInset` (the sequence band's in the ruler's well, 8 px in: Seq*'s frame inset); shown while its
  `shown(viewer)` holds and closed otherwise (out of the layout; `remember: false`, so a kept layout never brings back a
  band that should not show, and its view unmounts with its brush); its size the shell's band's (ui shell §2.1, Bands):
  what its content wants (`contentHeight`, told as the band's content, `bands.setContent`, as it changes, as the band
  comes back and over any other measure told to the shell, its own observer's: the part's wins), at most `band.maxShare`
  of the main area (the least its parts' `maxShare`, the shell's one for every band, default 0.4: past it the band
  scrolls), else `heightPx` (its `region.size`); a size the person keeps (a drag on its inner edge) kept in the plugin's
  `layout` store (`bands.<id>`, written 400 ms after it changes: `bands.ts`) and shown again at it (a band hidden and
  shown again, a reload). A double-click on its resize bar fits it again (the shell's `bands.fit`), the kept size
  forgotten in the store too. Why its content's height: a fixed one cut the band's tracks (the orchestrator's look at
  1TQN: the ruler and a sliver of the residues); why a share: many tracks never take the canvas.

## Command menu

`views/menu/`: `@molstar/ui`'s `CommandMenu` (commands §5) over `plugin.commands`. `CommandMenuModel` holds everything,
with no DOM; `CommandMenuLayer` draws it in the stage's overlays, the menu's view a chunk loaded at the first open
(`loadCommandMenu`; a failed load closes the menu, the next open tries again). Why: the app's start carries the model
only (the view measured 42 kB minified). While it loads, a stand-in field takes the focus and what is typed, the menu
starts with that text, and the focus goes back to what had it before the menu draws (so closing returns it there). Why:
a press on a button that takes no focus (Safari) left it in the field that had it, and the line went there.

- **Centred over the stage wherever it is opened from** (F-CMD-1, `viewerSpec.menu.placement`: `centred`; `anchored`
  opens it under its button, locked to its group): the rail's corner item (`core.rail.commands`, named "Search
  commands", its key its shortcut and a hint as caption: ui's styles §10), mod+K (`view.open-commands`, effect `view`: a
  key, the rail and a host open it the same way; no args toggles it), a family's button at its group
  (`view.open-commands { group, values }`: Preset, Styles; `values` start every sentence opened from that menu where its
  params take them, the family's target), a row's menu on one command (`open({ command, values })`: its sentence is the
  menu, Esc closes it, EC-7). Why the stage: the canvas stays live for previews, and a menu anchored to its button ends
  up too small.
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
- **The family's target is the viewer's**: opened at a group with `values`, the menu model keeps them and gives them to
  the plugin's menu model (`StructMenu.setValues`): the Preset and Styles rows run without a sentence and read the
  target from them; closed, none. No view writes a plugin model (navigation is the app's).
- **Opened while open**: the menu goes first, then opens where asked (the view closes the invocation it showed).
- **Keys**: the viewer's root forwards a keydown to `plugin.commands.handleKey` (the plugin's key input); a key it took
  is prevented (mod+S, mod+O, mod+K never reach the browser); a chord a text field acts on itself (undo, redo, select
  all, the clipboard, paste as plain text) in a text field is the field's, never run on the scene (ui's shared rule,
  `fieldKeepsChord`, commands §6.1: the platform's Mod only, Mod+Z, Mod+Shift+Z, Mod+Y off macOS, Mod+A, Mod+C, Mod+X,
  Mod+V, Mod+Shift+V, no other modifier, the letter by `code` on a non-Latin layout; a text input, a textarea or an
  editable element; a `<select>` and an `image` input keep none; GATE 2, question 3). While the menu is open its keys
  are its own, but the menu's key (mod+K) closes it. Only the focused viewer reacts (EC-240). A press on the viewer's
  own chrome where nothing takes the focus (a panel's text) leaves it on the page's body: the viewer's keys are still
  its own there, run once (the canvas keeps its own path while the pointer is over it), until the focus goes elsewhere
  or a press lands outside. Why: the author (2026-12-02), "Cmd + K only works when the canvas has focus". The rail's
  corner item runs `view.open-commands`, as the key does.
- **Closed however the focus moved** (the author, 2026-11-26: "it's very hard to close the command menu if it doesn't
  have focus"): its scrim lets the pointer through (ui's `passThrough`), so the canvas behind stays usable. **Escape's
  one order** wherever the focus is in the viewer, or on nothing (a press on the canvas leaves it on the page's body):
  what has the focus first (a text field's, an open popover's or the menu's own Escape: they prevent it; ui's overlays,
  a popover, a menu, a select's list, a toolbar's menu, a card, take it wherever the focus is: ui shell §4, the
  dismissal rule), then the shell's rungs (its own ladder on its root, inside the viewer's: a view over the content,
  Expand, a maximized pane; ui shell §4), then the viewer's **Escape ladder** (ui's `escapeLadder` on its root, ui shell
  §4): `tool`, the tool's drag and the tool (`tool.escape`, the selection chrome's, EC-345; CLIPPING's drag first), then
  `command-menu`, the topmost overlay; none active, the keymap, whose Escape is the last rung: the focus cleared, else
  the selection (`focus.escape`, plugin › Focus › Escape). On the page's body too, one press one rung: after a press on
  the viewer's chrome the same ladder then the keymap; with the menu open the ladder (the tool, then the menu); taken
  there, the engine's window listener, the canvas's keys, never sees it; with the menu closed and the pointer over the
  canvas, its keys run the same keymap. An Escape ending an IME composition, which the ladder leaves (unprevented
  mid-composition), runs the same rungs, as before the ladder. A field's own Escape is the field's (the ladder's rule,
  decided by the authors): a search with text clears it, a draft reverts (ui params §2, `data-msui-escape="own"`), and
  the tool stays; the next Escape, the field empty, ends it. Why: one Escape backs out one layer, and the text is the
  nearest. The shell's Expand is not the body's (its rung is not `unfocused`). Why a ladder of the viewer's own, beside
  the shell's: the shell's rungs act first wherever the focus is inside it, and the body's rules (a press on the chrome,
  the orphaned menu key) are the viewer's. Never in a text field (the key input's rule). Why the focus and the selection
  on two presses: one press is one rung everywhere in the order, and the focus (what a click made) goes before the
  selection (what the person built, which Escape should not lose with it); the cleared selection's Restore stays in the
  bar's place. **A press outside it** closes it and does nothing else: on the page's chrome (a panel, the toolbar, the
  rail, its own corner item) the press and its click are held; on the canvas a click is taken by the plugin's
  `canvasClicks` port (the viewer extension's), no binding run; a drag is no click: it turns the camera and leaves the
  menu. **Not modal** (no `aria-modal`, no Tab trap): with the focus on the page's body, Tab or the menu's key goes back
  into its input; closing gives the focus back to what opened it.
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
  (Retry, the hint), the form keeps its values (EC-51). Why: one place for failures, and a field check is about the
  field.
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

## Scene

`views/scene/` (the `core.tab.scene` part, `fill`): the toolbar, the tree, the inspector of the picked row.
`SceneTreeModel` and `SceneInspectorModel` hold everything, with no DOM (tested in Node); the view draws them. Every
action is a command run as the person's (`viewer.run`); a view writes no model.

### Tree

- **The rows** (F-SCENE-1): each structure (its facts: "1,213 atoms · 2 chains" from `scene.facts`, nothing while
  pending) with, in order, the frame row (while it has frames: Trajectory), Entities (lazy: `children(id, 'entities')`
  read only when opened, a Loading row until its group is ready, EC-36; entity rows with their leaves: a polymer's or
  water's chains, a ligand's or a glycan's residues, one per instance, label and author ids both where they differ,
  `HEM 508 | B [auth A]`, plugin › Scene › Entities), Sequence (with the sequence feature, while the structure has a
  polymer: Sequence), Components (each component and its representations), Extras (when not empty); then the sections
  Volumes, Particles (each list with its frame row, representations and cell: Particles), Shapes, Measurements, each
  when not empty. Open until closed by the person: a structure, Components, Extras, each component, a section, a volume,
  a particle list; the rest closed. The tree is at least five rows tall, then as tall as its rows (a `fit` view part
  that shrinks to scroll; ui's tree §1: a short tree keeps its place, a step of padding under its last row), the
  inspector right under it.
- **Long lists** (EC-35): a list past `showAllAfter` (8) shows its first eight and "Show all (N)" (a link row: Other
  rows, the one exception), which stays open (a search too); shown in full, a "Show fewer" row after it folds it back
  (the author: "now ability to collapse subtree once show more was clicked"). The tree is `@molstar/ui`'s virtual
  `Tree`: 2,000 chains shown in full are 2,000 rows, drawn by window.
- **Following the plugin**: the model reads only what is open (the lists, the lazy group's state, the facts it shows)
  and makes the rows again once per burst of changes (a microtask), keeping a row whose shape is the same, so its
  element stays; what a pass did not read is let go.
- **Labels** are `sceneDisplayLabels` per list (EC-32: "1CBS", "1CBS (2)"), never stored.
- **A row**: its kind icon, label, facts on the label's line (B6), a Loading mark once pending past the wait (the busy
  overlay's, `viewerSpec.busy.showAfterMs`, 1,000 ms; `delayed`: a hide, a show or a quick update never flash it), the
  own-look dot (a representation with its own values of the look's defaults, `looks.overrides`), the eye
  (`scene.set-visibility`; the Components group's `<structure>/components`; an Entities row's `contents.set-visibility`;
  Density's and a channel's the stream's; **a toggle of one name**, "Visibility of <name>", pressed while shown
  (`aria-pressed` alone the state; ui's `data-eye` look), as a legend's eye (ui's legend §1), its name the row's label
  and, for a node under a node other than a structure, its parent's after it ("Ball & Stick, Ligand"), and the
  structure's display label while there are several ("Polymer, 1CBS (2)"): no two eyes share a name,
  `SceneTreeModel.eyeName`), "…" (a node with a menu). **A row's async state** (ui's `Pending`, styles §8.5): from the
  eye's press until its run settles, a spinner in the eye's place, the eye disabled, the row `aria-busy` (the model's
  `pending`, by row key); the extensions' rows and the state tree's cells the same. Why: Density's eye starts a load
  that may take a while, and the row said nothing (the author: "maybe some "async/active" state for the rows?"). A
  saccharide's row (a branched entity's leaf) draws its SNFG symbol for its icon (`SnfgGlyph`, `views/scene/snfg.ts`,
  from the node's `saccharide`: the plugin maps the residue to its symbol), its name in the icon's tooltip
  (`β-D-mannopyranose (BMA)`). Why (the author): "the glycan community would appreciate that". **SNFG symbols**
  (`SnfgGlyph`): a saccharide's symbol from a shape and colors (a divided shape in two, SNFG's halves), outlined in
  `currentColor`, drawn through ui's `Icon` as a glyph of the viewer's (its fills its own colors, escaped), so sized as
  an icon (ui's styles §4.1); a tree row, a band and a hover label share it. Why the viewer's: its one caller; ui names
  no domain. A hidden node's row dims. **A parent's eye** (the Components group, a component, a volume, a particle list;
  `scene-cascade.ts`) is ui's cascading eye (ui tree §2, `cascadeShown`): it reads shown only while it and everything
  under it is shown (hidden otherwise: the tree spec has no mixed state; a parent that draws with something under it
  hidden says "some hidden" after its facts on its line, `rowLine`), and a press shows all of them when any is hidden,
  else hides all, as one gesture of `scene.set-visibility` runs, asked at once, through the viewer's `run` (one undo
  step while the command is a commit, none with `scene.visibilityUndoable` off, as a leaf's; only the nodes that differ
  run); the status line says the row pressed, once ("Shown the components of '1CBS'", "Hidden 'Ligand'":
  `gesture-words.ts`, the words of the gesture the status bridge puts over each run's own), a leaf's press its own
  words, Undo as for a leaf; the row dims by its own eye only. A child shown alone under a hidden parent reads shown,
  its parent hidden. A particle list's press leaves its cell box as it is (a helper, not content); a volume's reaches
  its representations as a component's. The cascade follows every pass of the tree, a search's too, from the lists and
  nodes the pass watches (a change anywhere makes it again: about 1 ms a change at 150 components). A Components group
  with no component has no eye. Why: an eye that hid only its own row left its children drawn, and the parent read open
  beside its hidden child. The group's command keeps no memory of what it hid (plugin › Scene). A structure's and a
  leaf's eye are their own cell's. The pointer over a row runs `hover.set { target: '@<node>', surface: 'scene' }` (a
  representation: its component's), leaving it `hover.clear`: one pointer listener for the tree, the row found by the
  key its trailing part carries (no listener a row). Its kind icon follows the node (a representation's type). "…" is
  decided by the kind, without making the menu. The actions show on hover for a fine pointer, always on a coarse one and
  on the picked row (`@molstar/ui`'s row, styles §8.5).
- **Picking** is the view's state (`SceneTreeModel.picked`, per Scene view): a click picks, a second click on the picked
  row unpicks it once no second click follows (`DoubleClickMs`: a double-click on it activates and keeps it picked, its
  inspector kept; Space shows or hides a row with an eye, toggles the pick of one without; Enter picks only, as a click
  (the author, 2026-12-01: "pick only"), Shift+Enter adds to the pick; arrow keys move focus, never unpick; a
  right-click opens the row's "…" menu), Escape unpicks, a node that goes is unpicked (EC-37). Why not the plugin's: two
  panes pick apart, and a host's or an agent's run never replaces a person's pick. A double-click (or the row's Focus
  action; never Enter) runs `focus.set` on the row's target (`@<node>`; a representation: its component; an Entities
  row's focus named by its words, Focus); a row with none, its node's `opens`. F2 renames the picked component.
- **Menus** (`menu(row)`, the context menu's items; each acts by ref, EC-33; what the earlier viewer offered for these
  nodes stays reachable): a structure: Preset › (the representation presets, by group: `structure.apply-preset`), Focus,
  Select (`selection.set` of its atoms), Add a component of the selection (`component.add`), Move… (the move tool on it,
  `tool.set { tool: 'move', args: { ref } }`, and Selection's Move asked for: `view.show-section`), Reset transform,
  Remove; a component: Focus, Select, Add representation › (the types a representation's definition lists, read once:
  `representation.set`), Set coloring › (the themes that apply: `representation.color-by`), Include, Subtract, Intersect
  the selection (`component.modify`), Rename (a field over its row, Enter runs `component.rename`), Remove; a
  representation: Select, Clip this…, Slab through this…, Show legend (an on-off row, ui's `toggle`: checked while its
  legend is not hidden; `representation.set-legend`, the view's, no undo step; shown again while the person hid every
  legend, `view.legends` shows the corner too), Remove (its params: the inspector's full form); an entity, chain or
  residue: Focus, Add to the focus (while something is focused: `focus.set` with `add`, v5's shift-click), Select; a
  volume: Add representation ›, Move…, Clip this…, Slab through this… (a map loaded alone is cut too), Remove; a volume
  representation: Remove; a structure's Density: Stream density, Stop streaming or Retry (Volume); a particle list: Add
  representation ›, Focus, Move…, Remove; a particle representation: Remove (Particles); a shape: Move…; a measurement:
  Remove. A structure's and a component's Focus focuses the selection (`focus.set` of `selection`) where the node holds
  part of it (`holdsSelection`, read when it runs), else the node, as the canvas's selection menu; a click or a
  double-click stays on the row's own target (the authors). Assembly, Crystal symmetry, the model index and the
  hierarchy presets are the structure and trajectory lanes'; a preset's preview, the mode, thumbnails and Save look as
  preset are the menu's Preset group (Looks); Undo is History's.
- **Lazy rows** (an entity, a chain, a residue) are no scene model nodes: the tree reads them from their lists
  (`node(id)`).
- **Search** (F-SCENE-4) takes the toolbar's place: the matches by label in tree order, flat, over every node and the
  rows a lazy group computed; none: "Nothing matches 'xyz'." with Clear. Escape on an empty field or ✕ closes it.
- **Empty**: "Nothing loaded. Open Home or drop a file here." with Open Home.

### Toolbar

Preset and Styles run `view.open-commands { group, values: { target? } }` (`preset`, `styles`, the look's groups): the
command menu at its group (Command menu), each sentence opened from it on the picked node's structure (`@<structure>`),
or all when none is picked. Component options (F-LOOK-1) is the look's params (`LookParams`) as the one form in a
popover under the toolbar, read by `look.get` and again after any other run while open (an undo), each change one
`look.set` with its key. Why `LookParams` is exported rather than `look.set` taking a group: a group param fills the
keys left out with their defaults (the manager's `mergeArgs`), and `look.set` changes only the keys it is given.

### Focus

The Focus group (`scene-focus.ts`, with the focus feature), the last root group, beside Measurements:

- **Present** while something is focused, nothing else (the author, 2026-11-26: "the focus menu is prolly too
  overcomplicated"); open by itself. It goes with the focus (Esc, Clear focus, Unfocus): an empty group would offer
  nothing. Its facts: what is focused. Nothing is offered there: what is focused is picked in Entities (a row's Focus or
  a double-click; Add to the focus) or on the canvas. Why: v5's entries and the chains repeated Entities, and three
  recent rows two of which read "1 residue" said nothing.
- **The focused row** first: named once as it is focused, by the words of the row that focused it (an Entities row's: a
  residue's or an entity's label, a chain's with its entity's) or a recent one's, else as v5's focus named it
  (`REA 200 | A`, the model's `label`), never the keyword it was asked by; a refocus of the same target (its options)
  keeps the name, the same atoms focused anew from elsewhere name themselves. Its facts the surroundings' radius. A
  click picks it only (its options in the inspector; the camera stays: a tree row is data, Other rows); Frame again
  (`camera.frame` of the live focus) is its menu's, a double-click's and the inspector's footer's. Keep this view
  (`focus.keep`) and Unfocus (`focus.clear`) trail it and are its menu with Frame again and, with a view, Unfocus and
  reset the camera (v5's Reset: `focus.clear`, `camera.reset`). Nothing focused any more unpicks it.
- **Recent**: a fold, closed until opened, its facts the count: the focus history but the current one
  (`plugin.models.focus.history`), newest first, each target its own row (never one hidden behind another of the same
  name), same names told apart as Scene tells copies apart (`sceneDisplayLabels`: `heme`, `heme (2)`, the focused one
  counted first; the names kept from when each was focused), at most `RecentLimit` (5); a click picks it only (its key
  `focus:recent:<target>`, the target's identity; its inspector: its name as it reads now, the target printed, its
  residues and atoms), Focus again its menu's, a double-click's and its inspector's footer's, by that key: its place in
  the history (`focus.again { index }`) and its name asked when it runs. Why: a focus between shifts the history, and an
  index read earlier focused another entry under the first one's name. Focused again, the focused row is picked in its
  place, and a keyboard's press in the inspector leaves the focus on that inspector's first action (dom §7); gone from
  Recent otherwise, unpicked (EC-37). One in a structure now gone, or selecting nothing now, is not shown. Keys as every
  row's (Enter picks).
- **Its inspector**: the focused part, Keep this view and Unfocus in the pinned header, Frame again its footer
  (`ActionFooter`, in a block of its own: Enter in the options' fields refocuses with them and never moves the camera);
  the focus's options as the one form, from `focus.set`'s own params (surroundings in Å, showInteractions, frame), each
  change a `focus.set` of the same target with the other options kept; the camera stays (plugin › Focus), Frame again
  frames. Below it the surroundings' drawing (`focus.behavior.surroundings`, plugin › Focus › Surroundings) through the
  generic behavior commands Settings uses: its switch the first row, on or off (drawn or off, Turn off or Turn on:
  `behavior.set-enabled`), then, on, v5's params as a form over `behavior.params`, each change a `behavior.update`. Why
  generic: Settings lists the same toggle by its category, and one path keeps the two in step.
- **Its inspectors are a chunk** (`scene-focus-view.tsx`, `loadFocusView`), loaded when a Focus row is first picked.
  Why: the app's start carries none of it (−1.9 kB, room for the places model).
- The Selection panel has no Focus card (decided, 2026-11-30): the selection header's Focus is the way in, Scene's Focus
  row the place to keep it.

### Other rows

A structure's Extras group (its `other` group in the tree; v5's "Other" renamed: "features" are the sequence's) holds
its other nodes, its Density, then the extensions' rows (`scene-other-row`, `SceneOtherRowPart`; `scene-other.ts`, drawn
by the chunk `scene-other-rows.tsx`, loaded at the first such row: an app with none never loads it). The extension owns
the row's content; the viewer draws its chrome. Why: the extensions get one look, and a row's buttons are where every
row has them.

- **The Unit cell row** (`UnitCellRow`, `scene-unit-cell.ts`: a part like an extension's, one of `DefaultParts`): a
  structure with a crystal cell (`SceneFacts.spaceGroup`) gets it, its line the space group, its eye off until pressed
  (`structure.show-unit-cell`; the eye's state is the visible `owned` shape node of the structure's model, however it
  was made). Why per model: one cell a model, found tagged or not. An `owned` shape (a row's own) is not listed again
  under Shapes. Its inspector body (`scene-unit-cell-view.tsx`, a chunk): v5's properties of the shown cell as a params
  form (Opacity, Quality, Ref, Attachment, then Advanced), read by `scene.read-node` as the cell is and again at each of
  its versions; each edit a transaction (`models.scene.editParam` on the cell's node through
  `structure.update-unit-cell`: a drag one gesture and one step, shown live, its row never loaded over while held); not
  shown, how to show it.
- **An eye that needs a fetch** (`eye.first`): a press that shows runs its `first` command, then the eye's only once it
  succeeded and `ready(on)` holds: one action, as the row's body's Show (Assembly symmetry: an answer of C1 only is the
  row's `unavailable`, said once, never a refused show).
- **Which**: each entry whose `when({ plugin, structure })` holds, asked in the places model; a `when` that returns a
  state is followed, so outside state that changes (a fetched file) shows or hides it (EC-40, EC-222).
- **Unavailable** (`unavailable(on)`, a state of a reason or none; ui tree §4): an answer found only by running leaves
  the row, muted, its description "Not available: <reason>", Open and the eye disabled with it (`refused`, `Eye`'s
  `disabled`), its inspector body replaced by the reason; the status line says it once, as soon as it is known
  (`SceneOtherHost.say`: the row drawn with the answer, or the answer arriving while it is drawn, as Assembly symmetry's
  after its eye's fetch); its ⋯ › Hide dismisses it (`SceneOther.dismiss`; forgotten with its structure, so a later load
  asks again). What is cheaply known stays in `when` (`SceneFacts.pdbEntry`: the symmetry row is not offered for a Model
  Archive entry). Assembly symmetry and the PAE are the two consumers: their loaded rows keep the stub's `when`.
- **The row**: its icon (`shapes` without one), its label (cut by the tree's ellipsis before its buttons), its `line`
  muted on the same line, then while its eye's command, its `opens` (an async one until it settles) or its load runs the
  row busy (ui's `Pending`: the eye's spinner, or a mark for a row without an eye; a spinner in Open's place), Open
  (`panel-right`, the `opens.title` its name; disabled while `opens.refused(on)` gives a reason, the reason its tip) and
  the eye (`eye.shown`; a press runs `eye.command` with `{ structure, visible }` or its `args`; the row dims while
  hidden). A double-click runs `opens` (Enter picks the row). Open and the eye are drawn only while their command is
  composed (as a menu row's); a run that throws is said in the log (`struct.place.run-failed`, a warning). What a row
  keeps (its eye state, busy count) goes with the row; its eye state is asked again when a lazy part's loaded entry
  takes its stub's place (the placeholder has no eye). Its key `<structure>/place:<id>`.
- **Picked**: its inspector: the row in the pinned header, the extension's body right under it (`view`, its context the
  view's with `structure` and `edit`; no second fold titled with the row's label: the header is the row already, and a
  fold is the tree row's inline body's only), and the primary action (`ActionFooter`): `opens.label(on)` when given
  ("Fetch PAE (AlphaFold DB)" before a fetch), else `opens.title`, disabled with `opens.refused`'s reason. The body is
  mounted only while picked; `edit(command, args, ms = 300)` runs once after the last call, and a pending one is
  cancelled as the body unmounts: unpicked, the structure gone (EC-224). A row gone (`when` false, its structure
  removed) is unpicked. Why the body in the inspector: the tree is one row high a row (virtualized, ui tree §1); a body
  of its own height lives where the picked row's details do.
- **A tree row is data**: its name, its line, its eye, its trailing buttons (Open) and its "…" menu; nothing is drawn
  under it (no body, no action row) and a click on it picks it (no action). Its actions are those buttons, the menu, a
  double-click (`opens`), Enter (it picks: the inspector) and the inspector's footer (`ActionFooter`); an extension's
  body is the inspector's only (`view`). Why: an action drawn as a row under the row (PAE's "Open the PAE plot")
  repeated the row's Open and the inspector's, and read as data (the authors: "an action does not belong in the tree as
  a row"). The rule is every Scene row's (the Focus rows too: Focus). **The one exception**: "Show all (N)" and "Show
  fewer" (Long lists) stay rows, drawn as links (ui tree §2, `link`: the action's color, no eye, no menu), a click
  paging the list. Why: they page the tree and act on no data.
- **A lazy part's stub** (Composition): its label, "Loads when opened" (then "Loading…", or "Could not load: …" with
  Retry); picked or opened, it loads (its first use); its loaded row then takes its place.

### Inspector

- **One ratio with the tree** (ui's `ViewSplit`, styles §8.4, as the state tree's, Snapshots' and History's): the tree
  and the inspector keep one ratio of the pane below the toolbar (the tree's part 50 % by default), each scrolling
  inside its part, so folding or opening rows, or what the inspector shows, never moves the divider; the inspector's
  pinned header a step below it on the view's inset. The shared `ViewSplit` is resizable (a drag, ArrowUp and ArrowDown,
  Home and End), so Scene's is (the author asked for one only "if the shell has one"): the inspector's share kept
  (`keptSplit`, the `layout` store's `splits.scene`). Why: the tree hugged its rows, and the divider and the inspector
  moved up and down as rows folded and opened (the author: "i would like to ratio between the tree and inspect to stay
  the same so it the ui doesn't move").
- **The part under the tree**, one scroll for its body (ui's `PinnedHeader`); the picked node's, else "Pick a row to see
  it here."; a node that goes closes it (EC-37). One `NodeInspector` per picked node, made again for another node and
  for a new definition (its `formShape`: the params, each choice list, the choices not loaded; a type or theme that
  loaded), else loaded in place; the node's params and definition read by `scene.read-node` (plugin › Scene › Read a
  node), again each time its version moves; a read composed under an edit of the node (`scene.read-node`'s overlay: a
  type picked before it loaded reads with no params of its own) read again when the inspector's last open edit ends, or
  at once when none is open and the overlay went meanwhile (its update landed with the version read, the overlay went
  with no new one); the node gone (EC-37) drops a read in flight; never made again under an open edit
  (`NodeInspector.editing`: a drag's transaction, a picker's press), the node read again when the last one ends; a
  second pointer down while a press is open ends that press first (committed), and a press ends at its own pointer's
  release only (`beginGesture`'s gesture passed to `endGesture`); a press open when its inspector goes (another pick,
  the node removed: EC-37) or its view unmounts is cancelled, never committed. Why: a replaced or abandoned press
  orphaned its transactions (`editing` stuck, `transactions.idle()` never resolved). The full form's Type, Color theme
  and Size theme list the plugin's catalog (plugin › Themes › Catalog), a pick of one not loaded registering it first.
  Why: a form kept from the first inspection never offered what loaded after (§late-parts-read-now).
- **A pick replaces the inspector when the next one is read**: the one shown stays until the new read lands, then is
  replaced in one write; only an unpick or a node that goes (EC-37) empties it. The volume inspectors' chunk, once
  loaded, draws at once (`LazyVolume`). Why: an empty frame between two rows is a state that never existed (picking
  channel A then B flashed "Pick a row").
- **Header**: the node's title (a representation's is its component's, "Polymer"; its type is the caption below, B3),
  its kind muted, Rename (a component), Reset before the eye while a param differs from its default (the type, the color
  theme and what decides the drawing kept: a volume's isoValue, `What`: a look paints with its own palette; one gesture,
  one undo step; `inspector-reset.ts`), the eye (an entity's or chain's: `contents.set-visibility`). A structure shows
  its facts as plain rows. A volume's, a volume representation's and a Density's are Volume's; a measurement's is
  Selection's. The header (with Rename's field) stays while the body scrolls: ui's `PinnedHeader` (ui shell §3.1), never
  a sticky row of Scene's.
- **Source** (a structure's, v5's Source panel: `scene-source.ts`): its type, the structure cell's own definition's
  (`scene.read-node`: the model, its assemblies by id, symmetry mates, symmetry by indices or by assembly), the model of
  several (1-based, `trajectory.get`), and the custom properties that apply (`structure.list-properties`, its rows the
  plugin's `StructurePropertyRow`): each its state or its failure's message, its own params as a form, and Compute
  (Apply once computed) with them. A read overtaken by a newer one is dropped. A type runs `structure.set-assembly` (the
  model, an assembly: the first when none is given) or `structure.set-symmetry`; a model `structure.set-model`; Compute
  `structure.compute-properties`, all as the person's; the node read again follows. v5's hierarchy preset is a select of
  the engine's presets with Apply (`structure.apply-hierarchy`, one step): the structure is made again, so the inspector
  closes on the old one (EC-37).
- **The quick section** (F-REPR-1…3): the type strip (`Segmented`, the common types the node's definition has: cartoon,
  ball & stick, spacefill, molecular and gaussian surface, labelled by the definition, which lists the catalog; the
  surfaces are offered before they are registered, and `representation.update` / `.set` register them on first use: the
  plugin's `LazyRepresentations`) under "Type <current>"; the swatches (the common themes that apply to the structure,
  `themes.appliesNow`, each painted with what it applies to what the node draws, Looks › Swatches; Uniform a dot on its
  own color, `NodeInspector.uniform`: the node's while uniform, else the theme's default; picked, a press opens its
  picker, ui's `Swatches` `color`, the color run at `colorTheme.params.value`, a drag one gesture) under "Color
  <current>"; opacity (%) and size (×, where the type has a size factor that draws: a molecular surface's is its
  wireframe's line, so its Size is out while only the mesh draws, the full form keeping the factor) as a small form,
  made again for a new type and for a size factor that came or went, never under an open edit (made again when the last
  one ends; an undo back to a type reads the params it had: they and its rows as before the switch). A theme runs
  `representation.update` at `colorTheme.name`; opacity at `type.params.alpha` (÷ 100), size at
  `type.params.sizeFactor`. A type (the strip's or the form's) runs it at `type` with the new type's defaults and what
  carries over: the params both types have with one default (opacity, quality, …; EC-249); a param whose default differs
  is the type's own scale (`sizeFactor`: a cartoon's 0.2, a spacefill's 1) and takes the new type's default, so a
  switched type draws as Show as draws it (a spacefill from a cartoon drew dots); a scale changed on purpose carries as
  a ratio to the old type's default, within the new type's range (a cartoon's 0.4, twice its own, a spacefill's 2); the
  size theme follows the type where it was the old type's default (plugin › Scene › Commands: a spacefill's physical).
  Its message is a sentence in the person's terms ("Polymer shown as Ball & Stick", plugin › Commands › Results). No
  theme help here: a theme's description, its legend and its canvas toggle are under the full form's Color theme (Looks
  › Theme help). Why (the author, 2026-11-27): the legend under the swatches crowded the quick edits; it belongs where a
  theme's params are.
- **The full form**: a `ParamsFormModel` over the node's own params and definition (`scene.read-node`), drawn by
  `ParamsForm` with an editor registry (`ParamsEditors`; a choice's provider `representation:<type>`,
  `color-theme:<name>`, `size-theme:<name>`); Color theme's help is the viewer's (`help`, ui's param help over the
  engine's: `representationThemeHelp`). Representations have one, and a node whose kind names its update command
  (`SceneNode.update`, plugin › Scene › Kinds: Assembly symmetry's axes).
- **Every edit is a transaction** (ui commands §4.8, params §2–4): a row's edit is one on the node's param at its form
  path (`models.scene.editParam`, `cell:<ref>/<path>`, sent through the kind's update command naming only what changed:
  plugin › Scene › Read a node), a slider's drag live from press to release, one step. The quick section's Opacity
  (÷ 100) and Size are the full form's `type` (one key), so both show one value at once; a type from the strip, the
  Uniform tile's picker the same (the picker's drag, a press on what is no form row, one transaction kept until its
  release: a press begun on another theme keeps editing the whole theme, though Uniform shows after its first move; a
  `pointercancel` cancels it, and its rollback reads the node again, as `scene.read-node` composed the pending value).
  The header's eye reads its row's state and presses as the row's eye (`headerEye`; its busy state held, `Pending.hold`,
  while its row is folded away or filtered out; the header's line says "some hidden" as the row's does): a parent's (a
  component, a volume, a particle list) is the cascade's, hidden while anything under it is, its press the tree's one
  gesture; a leaf's is `models.scene.edit(ref, 'visible')`: the tree's row and the header flip in the flush it is
  pressed (the inspector takes the node at once and reads its params after). Why: a header reading its node alone said
  shown beside a row that said hidden.
- **Following**: a change from elsewhere loads into the forms at once, committed ⊕ pending, sharing what is equal
  (`keepSame`), so only the changed rows render (the representative: a representation's full form, over 100 controls
  open at three levels, renders in one frame; an edit typed into a field renders that one row, with at most two writes);
  a row held by its press keeps what is being edited (params §4), every other row follows. A refused edit rolls back
  with its reason. Why no whole-form hold (EC-42's): each row's transaction keeps its own value, so the rest of the form
  needs no wait.
- **The form's rows** are `@molstar/ui`'s: past two levels a group opens as a page with a way back (EC-251); a param no
  editor claims shows its value with "Open where it lives" (EC-248), which opens the state tree at the node and path
  (`view.open { view: 'state-tree', context: { node, path } }`), offered only with the state tree's commands.
- **Contributed sections**: the `inspector-section` slot, the picked node the context's `subject`. A section's
  `when(on)` (`SectionOn`: the plugin, the subject now) is asked as the subject changes; a state answer is followed (a
  fact computed off the frame), one a thing (cached: each state is followed while the viewer lives); one that throws
  leaves it out, said once (`struct.place.when-threw`). SB NCBR's Charges: a file that carries charges.

## Volume

`views/volume/`: Scene's volume rows (`volume-rows.ts`, a chunk loaded at the first volume) and Density rows
(`density-rows.ts`, a chunk loaded at the first structure, with streaming), their words and keys (`volume-words.ts`),
and the volume inspectors (`volume-inspector.ts`, `volume-view.tsx`, a chunk loaded at the first open of such a row).
Scene asks them through `scene/scene-density.ts` (`SceneVolumes`: the chunks, and the tree's questions of a row) and
draws them through `scene/scene-density-view.tsx`; every row is drawn anew when a chunk arrives. Why chunks: the app's
start carries none of it (its budget). Headless like Scene's models; every action a `volume.*` command run as the
person's.

### Rows

- A volume is a node under Volumes, open by default, its facts its grid and voxel size (`plugin.models.volumes`); each
  representation a node under it, named by its type (it has no name of its own), its type's icon, its level in the
  shared unit as its facts, its uniform color as a mark (ui's `ColorTile`), the eye (`scene.set-visibility`), "…" Remove
  (`volume.remove`). A volume's "…" adds a representation (`volume.add-representation`: Isosurface, Direct volume,
  Slice, Dots). Why named by type: the engine's label is its type and level, which the facts say.
- **The unit** (σ or map units) is one state, `VolumeRows.unit`, the rows' and the inspectors' (the histogram's switch
  sets it). Why one: a level read in two units at once is read wrong.
- **A structure's Density** is a row in its Other group while streaming is offered, on or failed
  (`volume.get-streaming`: EC-119), read again when the structure or its `density` node moves and after each run; open
  by default, its channels (`density-channel` nodes) under it with their level in σ and color mark. Picked by its key
  (`density:<structure>`: it has a node only while on), unpicked when the structure goes. Its eye streams and stops
  (`volume.set-streaming { on }`); a turn-on that fails leaves no node, so the failure is kept by the rows (its facts
  say why, the status line has it from the run) and the eye and the menu retry (`{ retry: true }`). Only then: a failed
  edit of a live stream is the run's failure, never the row's, as Retry makes the cells again (the person's levels,
  colors and view lost). Reads are numbered per structure: one overtaken by a later one is dropped. A channel's eye is
  the stream's (`channels: { [name]: { on } }`), so the form and the row agree. The structure's menu offers Stream
  density while it is offered and off. Why off keeps the row: the eye toggles streaming, and a row that vanished would
  leave nothing to toggle.

### Inspector

- **A representation's inspector** is Scene's `NodeInspector` (the update command `volume.set-representation` by path):
  the title its type; the quick section Show as (the volume types with icons, EC-38), the swatches (Uniform; Volume
  Value painted from its color list) and Opacity (no Size: a volume's size factor is a line's, in the form); the full
  form. Between them, from the chunk: a slice's **Axis** (X | Y | Z) and **Position** (a slider and a field, "of N"
  planes), grid mode only (frame and plane are placed by the form), another axis keeping the place as a fraction of the
  grid; the **level** over the histogram (ui's `IsoLevelControl`: this marker, the volume's other levels quiet) and its
  level row (the color tile opening the picker in place, the type, the level in the other unit, a field in this one that
  moves with the marker; the same row a streamed channel's, Density); or a direct volume's **transfer function** (ui's
  `TransferFunction`: its control points over the map, the engine's presets, `ColorLists` as palettes). A level in σ is
  written relative, in map units absolute (v5's two kinds); the field shows σ to three decimals and map units to six
  digits, and a typed value is kept as typed, so it reads back as typed. **Every edit is a transaction** (ui commands
  §4.8): a marker's drag is one on the node's level (`NodeInspector.begin('type:<type>/isoValue')`, the node's param
  key: Scene's full form and `scene.read-node` read the dragged value in its flush), begun at the first move, committed
  at the release (`onCommit`, one step), cancelled by a `pointercancel` (no step); the Position slider's press to
  release one on the node's `dimension`; a typed level, an axis one-shot. The map read again after each run hands the
  control a copy of the same statistics, which never redraws it (ui's `statsState`): a redrawn control drops the drag
  under the pointer. A curve is one transaction on its own key (`volume-curve:<ref>`), shown at once, not live (a direct
  volume is made again for a curve): sent once at its release, refused it rolls back with its reason; its points inline
  and its colors the Volume Value theme over the map's range (custom domain), so they color the volume.
- **A map's inspector**: its facts on one line (grid, voxel size, σ). A channel's: where it streams from, and "Edit
  streaming in Density".

### Density

- **Density's inspector** (`DensityModel`): its eye in the pinned header (Scene's `Eye`, "Visibility of Density",
  pressed while streaming); off, "Streaming is off." with Stream density; failed, why with Retry; waiting for its first
  data, "Waiting for density" in the histograms' place (EC-116); on, the form (View, Radius in Å for Auto and Around the
  focus only, Detail by the server's words), each channel group's levels over its values' axis (2Fo-Fc; Fo-Fc's two, the
  negative below the mean, EC-115; a drag one run at its release: one step) with the region's histogram in the well
  (`volume.get-streaming`'s, the region read now: the stream is read again when `plugin.models.densityRegions` moves, as
  no node does), then a level row per channel (the map's: its color tile, name, level in the other unit, a field in the
  unit shown that moves with its marker; a typed value one run, written in σ), and each channel's v5 params (Shown,
  Level in σ, Color, Opacity, Wireframe). Why a row per channel: a level is read by its number, not its marker's place.
  A level, color or eye edit asks the server nothing: the behavior's query cache answers the same box and detail and the
  visuals are made again locally (v5's); only a new view, box, radius or detail reads a region. Its defaults are the
  plugin's (`config.volume.streaming.*`: radius 5 Å, detail 3, 2Fo-Fc at 1.5 σ, Fo-Fc at ±3 σ).
- **Make the box permanent** (v5's Boxify, `volume.boxify-streaming`): a button under the form while the view is Around
  the focus; the box the focus made becomes the view, shown as "Fixed box" (a View choice that makes the focus's box
  permanent as the button does; any other view leaves it). A refusal (nothing focused yet) is said on the status line.
  v5's view params under View, each shown for its view: Auto's Selection detail, Around the camera's Radius (of the
  field of view, 0 to 1) and Dynamic detail, a Fixed box's corners (Bottom left, Top right: `set-streaming { box }`).
- **Every channel edit is a transaction** on `plugin.models.density` (`edit`, plugin › Volumes › Streaming): a marker's
  drag, a typed level, a color, each form row (a slider's press to release, ui params §2), one step each; the view reads
  the model, committed ⊕ pending, so the form, the markers and Scene's channel row ("2.10 σ") follow a drag in the same
  flush.
- **Rows are keyed by identity**: the channels by name, the groups by their channels' names, each channel's form made
  once and loaded in place, so the slider under a drag is the same element throughout and the inspector never scrolls
  away (ui params §4).

## Particles

`views/particles/`: Scene's particle rows (`particle-rows.ts`, a chunk loaded at the first list), their words, the types
a list can have and the warning's why (`particle-words.ts`), a list's frames as a timeline (`particle-frames.tsx`).
Scene asks them through `scene-particles.ts` (`SceneParticles`: the chunk, which lists have frames, and the tree's
questions of a row); every row is drawn anew when the chunk arrives. Why a chunk: the app's start carries none of it.
Headless like Scene's models; every action a `particles.*` command run as the person's. Its stories are
`Viewer/Particles` (a list with its target, a failed target, frames, a list read by tiles, narrow; the lists made in
code: `@molstar/struct-plugin/testing-picks`).

### Rows

- **A list** is a node under Particles, open by default: its icon (`grip-vertical`: the set has no particles icon), its
  label (the list's), its facts from `plugin.models.particles` ("200 particles · 1 target"; a list read by tiles "48,000
  drawn": the tile count is its inspector's), the eye (`scene.set-visibility`), "…": Add representation › (Spacefill,
  Orientation only for a list with orientations, Fibers greyed "No fibers in this list", Target greyed "No targets in
  this list": EC-375, `particles.add-representation`), Focus (`particles.focus`; a double-click too: a list addresses no
  atoms), Move… (the move tool), Remove (`particles.remove`). Renaming a list is not built: the engine's list cell has
  no label param to write (an open item).
- **A list's name** is its node's, less a format's "(frame N)" (Simularium names each frame's list so) while it has
  frames: its frame row under it says which frame shows (`listLabel`).
- **Under it**, in order: the frame row while it has frames (a `frames` group row keyed `<list>/frames`: the frames'
  `TimelineRow` in its text column, its frames called "Frame"; a pick picks the list, whose inspector holds the
  playback), each representation named by its type (its icon, its color theme in words as its facts, its uniform color
  as a mark, the eye, "…" Remove), the Unit cell (its eye).
- **A failed target** (EC-373): the list's row and its Target representation's carry the warning mark, why in its
  tooltip (the target's issue; several: "2 targets failed").
- **A list without a cell** has no Unit cell row: the load applies the engine's cell to any list, and a list without a
  box gets its `Null` object (plugin › Scene: `particles-cell` matches only a drawn cell).

### Frames

- A list's frames (`particle-frames.tsx`: `particleTimeline`, from `plugin.models.particles`; a seek
  `particles.set-frame`, one request in flight, the latest wins, EC-111; play and pause `particles.play`, `stop`) are a
  structure's (Trajectory): the frame row, the row in its inspector, the chip and the bar over the canvas (F-PART-4),
  its frames called "Frame". The frame is viewing, never a step.

### Inspector

- **A list's inspector** (`ParticleListInspector`, the chunk `particle-inspector.ts` and `particle-view.tsx`, loaded at
  the first open) under Scene's header (its name, "Particles", the eye): its facts as plain rows (Particles, Format in
  words, Orientations, Entities, Compartments, Fibers, each only when it has some (a "none" row said what it lacks, not
  what it holds), each attribute's range, Cell when it has one; F-PART-8); **Targets**, the quick section: each target a
  row (its name, its source muted: "from the file", "4V4Q · PDB", the file's name, the URL; a spinner while it loads;
  failed, the warning mark and its line why, "Not read from 4V4Q · PDB" (`targetLineText`; the engine reads no reason
  from a source it skips), the issue in its tooltip; "Back to the file's" on a target given a source), picked by a
  click, the first eight and Show all (EC-35); under them the picked target's field (a PDB id, four characters a digit
  first, or a URL: Set or Enter; Open file…), each one `particles.set-targets`, one step; a list of one target shows
  that row and the field; a list read by tiles says "Set by the pack" (EC-374). Then its frames' row (a list with
  frames) and the forms on one pair of columns: **Source** (the format's read params, `particles.read-list`'s
  definition: a change runs `particles.set-source` with that param, the list read again, one step), **Tiles** (a list
  read by tiles: Follow the camera, Particles per step, Draw at most, Occlusion: `particles.set-tiles`), **Playback** (a
  list with frames: Mode, Seconds per pass: `particles.set-options`, viewing). The forms are read again when the list is
  read again or its targets move (an undo), not at each frame.
- **A representation's inspector** is Scene's `NodeInspector` (the update command `particles.set-representation` by
  path): the title its list's name (a representation has none of its own), its kind "Particle representation"; the type
  strip the types its list can have (`particleTypes`: Orientation only with orientations; Fibers, Target and a type the
  engine does not list for it greyed with why: EC-375), the swatches the common particle themes its definition lists
  (`particle-index`, `-entity`, `-compartment`, `-hierarchy`, Uniform), Opacity and Size; then the full form.
- **A cell's inspector**: its kind "Unit cell", Color and Opacity (`particles.set-unit-cell` on its list, a step).
- **Every edit is a transaction**: a row of a list's forms or a cell's is one (`particles:<ref>/<form>/<key>`, sent as
  `set-source`, `set-tiles`, `set-options`, `set-unit-cell` with its gesture: a drag one step); the source form is made
  again only for another shape of params (a definition read anew is a new object), else loaded in place.

## Sequence

- **The band** (`core.top.sequence`, a `stage-top` part; F-SEQ-1): the plugin's one Seq\* viewer
  (`plugin.models.sequence.viewer()`) mounted with Seq\*'s canvas (`@molstar/seq-viewer/mount`), as tall as what is
  described (`bandContentHeight`: Seq\*'s laid-out tracks, its canvas as tall as its content, and the legend row while
  on; Stage, Bands). Only the sequences: the complex as the plugin describes it (plugin › Sequence, Band: one row, a
  block a chain named by its chain id on the ruler's line with the residue numbers (one compact row: Seq\*'s
  `blocks.labels: ruler`, the plugin's viewer's config), the ruler on top, then the residues, a box each with its letter
  where it fits, then the secondary structure; no label column: the tracks are named Ruler, Residues and Secondary
  structure in the inspector), no head and no controls of its own; what it shows is set in the Sequence node's
  inspector. Hover, selection (the canvas's click model: a click adds, one on a selected residue removes it, Shift
  extends; plugin › Events › Bindings) and focus are linked by the plugin's adapter. Its code is a chunk
  (`band-view.ts`) loaded at its first show: nothing of Seq\* in the viewer's start. Why no controls: the canvas stays
  clean (the author: the sequence's settings belong in Scene). Why these tracks: the band is the agreed one (the
  author), kept in a section of its own above the canvas rather than over it.
- **Ink** (`inkProperties`): drawn on the canvas, not on a card: the band's element carries the canvas's color
  (`StageModel.ink`) as Seq\*'s `--msui-bg` (the view's background) and `@molstar/ui`'s well on content's own color as
  `--seq-track` (`--msui-surface-well`: that color under the theme's text at its `--msui-well-mix`, light 8 %, dark 14
  %; Seq\*'s wells, a quiet rounded place a track), its theme as `data-msui-theme` (the text, accent and residue colors
  of that theme); Seq\* reads its token table from them at the mount and again at each ink. Why a tint of the canvas's
  color: the well is that color a little lifted, whatever the background (the author, Gate 1: text at 8 %); why the mix
  a token of the surfaces: a dark theme needs more (the author, 2026-12-01: dark wells "really bad").
- **Join**: seamless with the canvas below it: no hairline on either side of its pane, no active-pane line on it or its
  split's other panes (whatever their order), its pane no panel's surface, shadow or padding (the viewer's styles, by
  the band's element); the band's element pads nothing: Seq\*'s frame insets the wells 8 px from its edges, the stage
  toolbar's inset from the canvas's edges (the author: "the padding/margin around the sequence is bigger than for the
  toolbar"); any padding it is given is counted in `bandContentHeight`. Its element fills its pane however tall it is
  resized (it grows, never shrinks): one background, the band's, below its tracks too. The splitter between them still
  resizes it. Why: the band is the canvas's, as the stage's overlaid band is (`@molstar/ui`'s Stage › Split › Sequence
  Overlay).
- **Hover label**: a residue hovered in the band shows the canvas's hover label (its lines the plugin's hover from the
  `sequence` surface), at the stage's corner or beside the pointer as the label's setting says (beside it: kept inside
  the stage, under the band). The band's pane is outside the stage's element, so its pointer is relayed by the shell's
  band (`relayHover`, ui shell §2.1 Bands): its moves (the last one a frame) and its leaving dispatched from a hidden
  hover source in its stage, as the stage's own; the band unmounted relays a leave. Why one label: the band and the
  canvas name a residue the same way, in one place.
- **Brush** (`BandBrush`): the ruler's rail, always shown (Seq\*'s `navigator.rail.atFit: shown`, the plugin's viewer's
  config: drawn at the fit as at any zoom, a hover growing it), is the band's range brush: a sweep along it zooms to
  that range, its window's grips zoom, its body pans, a double-click fits. Seq\*'s `navigator` behavior, registered on
  the plugin's viewer (`viewer.extend`) while a band is mounted and undone when it goes. Why here: the plugin composes
  Seq\* headless (its entry has no navigator), and the gestures are the mounted view's.
- **Scrolling**: the band scrolls only past its height (its pane's scroll area, one scrollbar); a plain vertical wheel
  over it is the page's otherwise (Seq\*'s `pointer.verticalWheel: page`, the plugin's viewer's config), the horizontal
  and Shift wheels pan it, the modified zoom. Why: a band that fits never takes the page's wheel (the author: scroll
  past a height only).
- **Text** (the Sequence node's Style: Tracks, Text; the row's "…" Style too): the text wraps whole groups of 10 across
  the band's width, its column centred, and fills the band's height as it is resized (its pane's height less its inset
  and legend, Seq\*'s `setFillHeight`, read at a resize): past it its lines scroll inside, one scrollbar, Seq\*'s; a
  text shorter than the room is its own height (one line, one line's). Compact, Text's option (a switch under Text in
  the inspector, an item right under Text in the "…" Style while Text is the style; style `compact`; kept across another
  style and back to Text, never saved), is the same text in Seq\*'s compact density (shorter lines). Why an option: two
  kinds of band, the author (2026-12-01): "should be option of text, not a separate category". The inset is read at the
  mount and at each ink, never a frame; the legend row takes no room while off.
- **Legend**: off by default (`plugin.models.sequence.legend`; the author: legends off by default); while the Sequence
  node's Legend is on (`sequence.set-legend`), Seq\*'s legend of the band's colors in a row under the tracks
  (`mountLegend`, compact, horizontal), in the band's ink; off, the row is empty.
- **Defaults** (`sequenceBandShown`): shown while the style is not `none` and a SeqViewSpec is loaded or the followed
  structure has polymers (EC-44: none, no band and no Sequence node) and a chain shown (EC-124: chains none, no band
  until one is shown); past the size gate the node says "whole chains", muted (EC-125).
- **The Sequence node** (Scene's `sequence` group row): its facts on its row ("3 tracks · auto": the tracks shown,
  `auto` while `sequence.behavior.follow` is on, "whole chains" past the gate), its eye the band (`sequence.show` this
  structure or none; from style `none`, `tracks` first), its "…" F-SEQ-3's menu (Add track, Style, Letter colors, Chains
  with Every chain apart, Ligands and water: a toggle a kind, `menuitemcheckbox`, Ligands, Ions, Water, Sugars, each
  `sequence.set-kinds` with the band's kinds with or without it, then Everything, `sequence.set-everything`; Follow
  automatically, Legend), a pick its inspector (the picked key `<structure>/sequence`, unpicked when the structure goes,
  EC-37).
- **The inspector** (`SequenceInspectorModel`, the chunk `inspectors.ts` loaded at the first pick): its header
  (Sequence, the facts, the eye); then Style (Tracks, Text: `sequence.set-style`, the view's; under Text its Compact
  switch), Letters (a select: Plain, Residue classes, Hydrophobicity: `sequence.set-colors`; a scheme of long names,
  ui's styles §5), Chains (All or None as a strip, its value "2 of 4" while picked by hand; a search by chain id, label
  or author; the checklist, virtual, as tall as its rows up to half the inspector (ui's `listHeight`, at least seven
  rows), a row a polymer chain with its entity muted, `role="checkbox"`; Every chain apart) through one
  `sequence.set-chains { structure, chains, apart }`; then the kinds, a switch each (Ligands, Ions, Water, Sugars:
  `sequence.set-kinds`, a chip a unit after the chains; the ligands on by default; Everything is the menu's); then
  Follow (`sequence.follow`) and Legend (`sequence.set-legend`); then the tracks in the composition's order (the
  built-ins, then extensions' by order), an eye each (`sequence.add-track` at the band's end, `remove-track`), "N
  hidden" and Show all (one `sequence.set-tracks`, one step). The document's edits (chains, tracks, colors) are steps of
  the one stack (F-HIST-2). Why a search and a virtual list: a structure of 1,000 chains is usable.
- **An ensemble** (EC-349): one Sequence node for the group is not built (no group row yet: `packages/struct/TODO.md`).
- **The toolbar's Sequence item** (More): Scene opened at `sequence` (`view.open { section: 'sequence' }`), the band's
  structure's Sequence row picked (else the first shown), its inspector below (the author, 2026-11-30).
- **`mountSequenceBand(plugin, element)`**: the band alone on any element (Parts a custom UI can mount alone), its chunk
  loaded at the mount; `dispose()`.

## Trajectory

- **The frame row** (Scene's `trajectory` group row, first under a structure while its frames model counts more than
  one, EC-110): `@molstar/ui`'s `TimelineRow` in the row's text column (`framesTimeline`: the frame and count from
  `plugin.models.frames`, play while `models.trajectory.playing` is it; a seek `trajectory.set-frame`, one request in
  flight, the latest wins, EC-111; play and pause `trajectory.play`, `stop`), its frames called "Model". A pick shows
  its inspector: the header ("Frames of 1CBS", "Model 3 of 10" muted), the row, then one form: Mode (Loop, Palindrome,
  Once: `trajectory.set-options { mode }`), v5's Direction (not a palindrome's), Timing (Fixed, Computed, Sequential)
  and its rate (Seconds per pass, Target FPS or Max FPS; `playbackParams`, `views/trajectory/frames.ts`, the one form
  the Animation panel draws too), and with a box, Periodic box (Molecules whole, Into the box, No jumps, As in the file:
  `trajectory.set-periodic`, a step).
- **Over the canvas** (F-TRAJ-3, `framesChrome`): what plays (`framesPlayer`: a structure's frames, else a particle
  list's: one player at a time) while its row is on screen (Scene the open, unfolded panel, no card), a chip in the
  bottom row (`trajectory`: "Model 3 of 10" or "Frame 3 of 40", which opens Scene, and Pause); otherwise the full bar in
  the top-left corner: a `PlaybackDeck` with the frames' row and, in the row's `actions`, the playback options' menu
  (the mode, the periodic box when it has one; a list's mode `particles.set-options`, read by `particles.read-list`). A
  story's bar holds the corner first: the frames keep their chip then. Why: one place for what plays, the stop always in
  view. The row's content, the chip and the bar are a chunk (`frames-views.tsx`) loaded at the first frame row or play;
  where they show is decided eagerly (`frames-bar.tsx`).

## Selection

`views/selection/` (the `core.tab.selection` part, shown with the selection feature): what is selected on top, then what
to do with it, each action on the selection as its target. **Picks**: no Struct\* list picks many (Scene's tree and the
State tree pick one row, ui's `selectionOfOne`: Shift and Mod pick the pressed row alone); a list that comes to pick
many takes ui's `ListSelection` (selection §1) with the plugin's selection as its port. The canvas keeps its own
binding: Shift extends, Mod toggles (plugin › Events › Bindings; a canvas has no order to range over, selection §1). The
panel (its model, its sections' models and views) is a chunk loaded at its first open (`selection-tab.ts`,
`loadSelectionPanel`); the bar's words are `selection-words.ts`. `SelectionPanelModel` and `SelectionBarModel` hold
everything, with no DOM (tested in Node); the views draw them. Every action is a command run as the person's
(`viewer.run`): its result and failure are the status line's.

### Panel

- **Queries** (the tab's header, `views/selection/selection-queries.tsx`; the part's `actions`): a labelled button that
  opens the command menu on the Select group (`view.open-commands { group: 'select' }`): v5's selection queries by
  category (Type, Structure, Rings and bridges, Amino acid, Nucleotide, Element, Manipulate, each part's keywords under
  its title; plugin › Commands › Generated), By chain, By entity, the shared Mode (Replace, Add, Subtract, Intersect).
  In the start bundle with the header (a label and a press). Why: v5's panel offered its queries in its own menu; the
  command menu is where every command lives, and the header reaches it in one press (the authors: "we have lost the
  selection queries").
- **The summary** (F-SEL-11): where, then how many, by kind (the plugin's words, plugin › Selection, Words: "A 10–17 · 8
  residues", "ALA 23 A (8 atoms)", "A 10–11 · 2 residues · 14 volume cells · 1 shape", `models.selection.summary`), a
  line per structure ("1CBS · A 10–17 · 8 residues", the part's `words`, made only for the lines shown and when read)
  then per node of another kind ("blob · 14 volume cells"), the first `viewerSpec.selection.summary.namedStructures` (3)
  named, "and N more structures" (EC-72); Focus (`focus.set` of the selection), Clear, and its menu (…). Under it, with
  a selection or without, **its row** (a toolbar, "Selection actions"): Select all, Invert, Expand to ▾ (residue, chain,
  entity, structure), Around ▾ (3, 5, 8 Å), each a button, the two menus greyed with "Select something first" while
  nothing is selected. The menu (…) holds what is kept rather than done: Previous selection, History
  (`selection.restore { index }`), Named selections (each Apply, Remove), Save as… (a name row: `selection.save-named`,
  the summary as the name to type over); then, apart, Subtract from every component (v5's: `component.modify` of each
  component of its structures, one group, one step; in the menu because it edits the components, not the selection). Why
  a row: the common actions seen, not found behind one button (the author: the "…" "carries quite a lot of weight"); the
  body stays the sections. v5's Set/Add/Remove/Intersect by query and its residue-list helper are the command menu's
  Select group (its shared mode, a query or an address list in the target field).
- **Empty**: the hint by mode: Interact "Clicks on the canvas focus now. …" with **Switch to Select**
  (`selection.set-mode`; named for what happens next, Visual language › Words), Select "Click to add, click again to
  remove, Shift+click a range; or type a target (⌘K)." with the menu (the Select mode's clicks, plugin › Events ›
  Bindings).
- **Shift, one gesture everywhere** (plugin › Selection, The Shift gesture is one): the viewer tells the plugin when
  Shift is held or let go over it (focused or under the pointer, never a key from a field; let go or the window left
  ends it: `hover.shift`), so the canvas, the band and any row light what a Shift+click would add (the span from the
  last pick to the hovered atoms) and the click extends to it; the band's click is the canvas's gesture (the sequence
  runtime's side `pick`, through the pointer bindings), so Shift extends there as on the canvas.
- **The sections**, in order, one open at a time (`viewerSpec.selection.oneOpen`, on; off: each opens and folds on its
  own), each with one Apply (`ActionFooter`) greyed with its reason (EC-70: "Select something first"; a command not
  composed: "… is not part of this viewer"); Measure has none (its kinds' rows are its actions):
  - **Color, transparency, glow**: Kind (a select: Color, Transparency, Glow, Material; four names, one long, wrapped
    one alone as a strip, ui's styles §5), on one label column with its forms; Color's swatches (a data palette and a
    color the person sets in the picker, one line of nine at a docked panel's width); an amount (0–1) or a material
    (metalness, roughness, bumpiness). Apply: Color `representation.color { target: 'selection', color }`, the others
    `representation.add-layer { kind, value }`, on the representation types picked (`types`, v5's "representations":
    every registered type by its name, read once from a representation's form by `scene.read-node`; the representations
    field, ui's params §3, its `everyChosen` "All representations": none or every one is that and sends none, so a type
    registered later is on too); Reset (v5's Reset color, Reset material) the kind's `clear`. An Apply shows at once:
    the status line says what was colored ("Colored A 10–17 · 8 residues") with Undo, and the selection's mark turns to
    an outline (plugin › Selection › Marks) so the color reads while the selection stays. Below, the layers of the
    selection's structures (every current one with nothing selected) as `@molstar/ui`'s layer list (`layer-row` spec;
    `SelectionPanelModel.layerList`): each row's value is its picture or control and edits in place: a pick in the
    swatch's picker or a change of an amount runs `representation.update-layer { ref, value }` (a drag one gesture, one
    step: `viewer.run`'s `gesture`, a text unique to the press that ends when another command runs (the list calls no
    `endGesture`); the command coalesces), the grip's drag or arrows `representation.move-layer { ref, to }` (the place
    among the structure's layers), Remove always shown (`representation.remove-layer`), Clear all
    (`representation.clear-layers` per structure, one group: one step). A layer keeps each structure's own part of the
    selection and says where it is (plugin › Themes › Layers). The wiggle layer (v5's) is the looks lane's.
  - **Show as** (one card with Make a component, mocks › Show as): Type (a select of the common types; None only for a
    New component), Action (a select: Add beside what is shown, Replace it: `replace: true`, New component), for a New
    component its Name (the selection's words for a name, `nameOf`: the summary's `name`, the first range, "…" where
    more follow, never "+N more"; followed until typed over; empty: "Name the component"); one Apply named for what
    happens (Add, Replace, Make component): `representation.set { target: 'selection', type }`, or
    `component.add { label }` / `representation.set { type, label }` (one step). A muted hint: a removal is Scene's
    (Open Scene). The selection bar's Show as opens this card.
  - **Measure and label** (its own model and body, `measure-model.ts`, `measure-view.tsx`; no Apply: a kind's row is the
    action; the section the bar): **Points**, its header saying how many and that the last ones are measured, and the
    measure tool's toggle (the pointer's icon, "Pick points on the canvas · Esc stops", pressed while the tool is on:
    `tool.set { tool: 'measure' }` at its last kind, a press again `tool.clear`; the toolbar's More › Measure is the
    same tool). Each point is a selection's addition, in the order picked (F-SEL-12), its number in the icon slot, its
    name (the selection model's `nameOf`: "CA · ARG 108 [auth 111] · A", "REA 200 · B [auth A]", v5's form: the label
    numbering first, the author's where they differ) and its structure; its grip (drag, or the arrows on it:
    `selection.move-addition { index, to }`; Visual language › Reordering) and Remove (`selection.remove-addition`: out
    of the picks only, the selection unchanged). None picked: how to pick (the canvas, the sequence). **Measure**: a row
    per kind (Distance, Angle, Dihedral, Label, Orientation, Plane: a `role="button"` row, Enter or Space), saying what
    it takes: "points 2–3" (the last ones, as `measurement.add` takes them), "of the selection"; greyed with why it
    cannot yet ("needs 4 points", its tooltip "A dihedral needs 4 points, 2 picked"; "needs a selection"); a click adds
    it at once (`measurement.add { kind }`, one step; a part is a point at its center, as v5). Why rows and not a strip
    with Add: the author ("click the type of measurement and it directly adds it"), each saying what it will take.
    **Added** (`measurement.list`, read again on the scene's roots and each step): a row each, its kind's icon, the kind
    and value ("Distance 3.81 Å", "Angle 109.47°"), its points' names; its eye (`measurement.set-visibility`, Scene's
    `Eye`: "Visibility of Distance 3.81 Å", pressed while shown; shown while hidden); its "…" (named for what it holds,
    "More: options, hide, focus, select, remove"): Options (the measurement's own, v5's per-measurement params, under
    the row: Label (text), Unit, Text color, Text size, Line color or Color, Line width, an orientation's and a plane's
    Size; each change one `measurement.set-options { ref, values }`, each row's edit a transaction
    (`measurement:<ref>/<key>`): a slider's drag one step; the form follows an undo), Hide or Show (a command, so its
    words an action; the eye a toggle), Focus (`camera.frame` of its points' atoms), Select its points (v5's:
    `selection.set` of them), Remove (`measurement.remove`). "Options for every measurement" folds v5's two (distance
    unit, text color: each change one `measurement.set-options`).
  - **Clipping** (its own model and body, `clipping-model.ts`, `clipping-view.tsx`; no Apply: its actions make the cut).
    Built from the core tasks (a ligand's pocket, a slab through an assembly, a volume's inside, the front half off for
    a figure), each in the fewest presses. **Cut** (the mock `clipping-cut--cut`): the shape chosen once (the strip:
    Plane, Sphere, Box, Cylinder, Cone; plane at first), then where it goes as actions (ui's `ActionToolbar`, labelled,
    each greyed with why and its tooltip what it makes for the shape): Through the middle (through the selection's
    center facing the viewer, or the middle with nothing selected: `clipping.add`; a plane cuts the front away, a box is
    the slab, `place: 'slab'`, 12 Å deep or holding a small selection), Around the selection (`place: 'around'` with the
    shape: keeping what is within 6 Å of the selection; needs a selection and a closed shape: a plane has no inside),
    Draw (pressed while armed; a second press disarms). An added cut keeps its shape: its editor has no shape switch
    (another shape is another cut; `clipping.update { shape }` stays an agent's). Why: the presets only pre-picked a
    shape that each cut then offered to switch (the author, 2026-11-30). **Draw** (the mock `clipping-cut--draw`): the
    draw tool (`clip-draw`, its args the shape and what `clipping.add` takes) is on while armed; a layer over the stage
    (`clip-draw-layer.tsx`, under the tool's chip) takes the pointer, so the camera's drag is off, a crosshair cursor;
    press and drag draw the outline dashed (a box the rectangle, a sphere, cylinder and cone a circle from the press, a
    plane the line and an arrow to the side cut away), what will be cut away dimmed; the release is one `clipping.add`
    with `drawn` (the press and the release in the canvas's CSS px: the plugin's depth pick and frame, plugin › Tools ›
    Clipping), one step, then the cut's handles (the clip tool on it, which disarms Draw: one cut a press). A press
    within the click slop makes nothing and stays armed; Esc cancels a drag first, then the tool. **New cuts** (a fold
    while something is selected; its meta what differs): Representations, what they go through (the types the selection
    is drawn as, by the registry's names, `clipping.representations`' `typeLabel`; the representations field, ui's
    params §3; every one at first; none: "needs a type to cut"; shown past one type; its form made again only when the
    types change, so an open checklist stays open) and Keep whole (a switch on the section's value column; on by default
    only for a small selection, up to `config.clipping.keepWholeMaxAtoms` (300: a ligand, a few residues), off for a
    larger one (a chain kept whole leaves the cut nothing to cut, and costs a loci pass); set again when the selection
    changes, the switch overriding it until then; never sent for Around the selection, which keeps its inside already;
    Through the middle's hint says ", the selection kept whole" while on). Why actions, not + Add then edit: each core
    task was four to six presses (add, shape, flip, sizes); now one or two. One active cut: the clip tool's
    (`tool.set { tool: 'clip' }`: its handles shown, the active tool's chip), its editor open; an action and Scene's
    Clip this… (a plane through what the row draws) and Slab through this… (`place: 'slab'`) make theirs active, a row's
    name toggles it. **The handles live with the section**: the clip tool is on only while the section is shown (its
    body's activity: open, its panel showing, its tab on; `ClippingSectionModel.setShown`). Folded, another section
    opened, another tab, the panel closed or Expand: the tool ends (`tool.clear`), the cut stays; shown again, the cut
    active before gets its handles back unless another tool is on or the cut is gone (the cuts read again first: one
    removed or undone while hidden never comes back). The calls run one at a time, each to the latest shown state (a
    show arriving during a hide's clear is not lost). Esc, Done or another tool while shown is the person's end: nothing
    comes back. The clip tool turned on while the section is hidden (a command) opens it (`view.show-section`). Why:
    handles left over a canvas whose editor is closed claim its clicks with nothing saying why. **Cuts**: a row each,
    keyed by its ref (the list is the refs: a row's own edits never make it again, so its editor and its slider stay
    under the pointer), reading `models.clipping.cuts` (committed ⊕ pending: a value being dragged shows in the row, the
    handles and every reader at once), the shape's icon and name ("Plane 1"), what it cuts (a count past three; a
    measurement named once with its value, "Distance 3.81 Å"), Options (its editor), remove (the active one's tool ends
    first), shown always (a list's row: ui styles §8.5). The editor: cut away the other side (or the outside: an action
    inside the editor's padding), its one size unfolded (a sphere's and a cylinder's diameter, the others in proportion;
    a box's depth; a cone's half-angle; a plane none: a slider), its Representations on the same label column (what it
    cuts through: every representation by its name, the representations field: one transaction from open to close,
    `clipping.update { representations }` at close, one step; None mid-choice shown, refused at close with its reason
    beside the field, a cut keeps one, EC-97, nothing sent and the field put back), then folds closed at first: Kept
    whole (keep the selection, cut them again), Position and size (a box's and an ellipsoid's up, twist and three sizes,
    a cylinder's axis, twist, two diameters and height, a cone's axis and half-angle); then **Show the plane** (a
    `SwitchRow` named by the shape, "Show the sphere": drawn in the scene, `clipping.show-cut`; the author: "the 'draw
    it in the scene' control to be option in the options instead so it's more obvious?") and In the scene (while drawn:
    the drawing's options). **Every edit is a transaction** (ui commands §4.8, params §2–4): the editor's forms are made
    once per cut and shape, kept while the cut is, and loaded in place from `models.clipping.cuts`; each row's edit is
    `models.clipping.edit(ref, field)` (`cut:<ref>/<field>`: a form path is a cut field or a part of one, a cylinder's
    diameter, height and across the scale's three, the one size the scale with the others kept in proportion to the
    press's, a drawing's option `drawing` through `clipping.show-cut`): a slider's drag live, one step at its release,
    the same element throughout; a send refused rolls back with its reason. A Settings fold under the cuts: Cut by
    (pixel or instance; its meta "whole copies"), Solid surface, Fade arrow, Ghost and its look while on
    (`clipping.settings`, each field a transaction the same way; the ghost is the canvas look's: it stays with the
    section closed, a figure keeps it). The panel's reads run one at a time, the latest winning; its dispose awaits the
    one in flight. Its reads are `clipping.list`, `clipping.get-settings`, `clipping.representations` (reads: a refresh
    never closes a gesture). v5's clipping stays reachable: its clip objects' type, invert, position, rotation (as up
    and twist; `rotation` by command) and scale here, the variant in Settings, the camera's near, far and radius in the
    canvas's Clipping (Settings), an object's `transform` in the representation's own params (the state tree).
  - **Move** (its own model and body, `move-model.ts`, `move-view.tsx`, a chunk loaded when it first opens; no Apply:
    its numbers and handles are its actions; the bar, v5's transform reachable): the models that can be moved
    (`move.list`: the structures and their components, the shapes and volumes loaded on their own, the particle lists;
    when several, one compact picker, ui's `Select` grouped by kind, so many loaded stay one control), the one shown:
    the person's pick, else the move tool's, else the closest holding the selection (`move.closest`: a ligand's
    component, not its structure; read again as the selection changes, which drops the pick), else the first. Its row:
    its name and Move it by hand (the move tool on it: `tool.set { tool: 'move', args: { ref } }`, its handles on the
    canvas, pressed while on; its tooltip how it stops, "· Esc stops"). Its pose as numbers (`move.pose` as `move.list`
    reads it): Position (Å, where its center is), Turn axis and Turn (°, from as loaded; v5's axis and angle); the
    models are `models.move.poses` (committed ⊕ pending: a turn dragged shows in the handles and every reader at once)
    and each row's edit is a transaction on `models.move.edit(ref)` (`pose:<ref>`, `move.set`; Turn's slider live from
    press to release, one step, the same element: the body is keyed by the model's ref); the form is made once and
    loaded in place from the pose shown (an undo; a row held by a press keeps what is being edited). Reset
    (`move.reset`: back to as loaded, one step), Done while the handles are on (`tool.clear`). A picked model with the
    handles on moves them to it. v5's matrix is `move.set { matrix }`'s (the command menu). Why numbers and handles
    together: the handles place it by eye, the numbers exactly (v5's transform).
  - **Superpose** (its own model and view: `superpose-model.ts`, `superpose-view.tsx`): on one `FormGroup` (one label
    column), the method (chains by sequence or TM-align, atoms, ligands, database) a select labelled "Method" (five
    names, three of them over two words: a strip wrapped to a tall column, L3); a method that cannot be used (fewer than
    two structures; by ligands, fewer than two with a ligand) stays listed and gives Apply its reason; the Reference
    select labelled; folded under "Options" (closed, after the structures, as v5 folds them) C-alpha trace or all atoms
    (`traceOnly`: chains, TM-align, database) and by chains "Pair residues by" Sequence alignment or Residue order
    (`alignSequences`, v5's option): selects too. Its foot shows with its body (the lazy chunk), never alone. A row per
    loaded structure (EC-93): the reference first, then those moved onto it, then those left out, each with its part and
    why; five, then "Show all (N)" (EC-368). What a structure contributes is picked in a select labelled "Contributes"
    under its row, per method: by chains and TM-align, the Selection (default: "Selection · A 10–17 · 8 residues", or
    "Selection (nothing selected)", which leaves it out), each polymer chain, Leave out; by ligands the same over its
    ligand residues; the chains and ligands are the structure's Entities rows (`scene.children`), read while the section
    is open (a survey of each structure) and sent as
    `targets { <ref>: { structures: [ref], select: { node: <row> } } }`; the pick is kept per kind (chains, ligands). By
    atoms the single atoms picked (the selection's additions of one atom, in the order picked: Measure's points) per
    structure, paired by place and shown as Pairs ("CA · ILE 10 · A ↔ CA · ILE 10 · A", a dash where a structure has no
    partner); Apply sends them as `atoms { <ref>: targets }` (the plugin pairs them in that order, v5's one-atom history
    entries), greyed with "3 atoms in 1CBS, 2 in 1TQN" while the counts differ and "3 atoms per structure are needed, 2
    picked" under `config.superposition.minAtoms`. By database every loaded structure takes part by its SIFTS mapping;
    the plugin leaves out one with none and says so. The reference is a select over the structures taking part (the
    first by default: `viewerSpec.selection.superposeReference`: `first`, or `most-atoms`); fewer than two taking part:
    "Needs 2 structures with a selection or a chain picked, 1 has one". The results (`superposition.list`, RMSD) with
    Put back (`superposition.remove`). Why a select per structure: v5 took what each structure had selected (one chain,
    the atoms of its history); a select reaches every chain and ligand without selecting it first, and the selection
    stays the default.
  - Extensions' sections: the `selection-section` slot.
- **Read again** (the cuts, the superpositions: their `list` commands) after each step, an undo too (`history` events).
- **A section asked for** (`view.show-section { view, section }`: the bar's Color, "Measure…", "Clip…") opens, the
  others fold (with `oneOpen`).

- **A selection of any kind** (plugin › Selection › A selection of any kind): the sections that read atoms (Color, Show
  as, Make a component, Measure's Label, Move, Superpose) are greyed "Select atoms first (the selection is 14 volume
  cells)" when the selection holds other kinds only, and say what they use when it holds both ("Colors the 1 residue …;
  14 volume cells: not colored", a muted line atop the section's body); Focus and Clipping (Front away, Slab, Around it)
  read every part. Expand to and Around read every part (Around: the atoms within N Å of a part's bounding sphere;
  Expand to: Whole structures makes a part its whole node, the atom levels greyed with why over other kinds only).

### Bar

The stage's `selection` slot (F-SEL-10): while something is selected (any kind), ui's `SelectionBar` (status §2; GATE 2,
question 2: the bar the same in every app), made once (its actions keyed by id, its words followed in place: a new pick
keeps the focus): the summary's words, where then how many ("A 23–38 · 16 residues"; a press focuses the selection:
`focus.set`), its clear right after them (`selection.clear`; every clear of the selection, the bar's, the panel's Clear,
the canvas menu's row and the command's own icon, is `square-dashed-x`, a dashed outline crossed out: a close or a
dismissal stays `x`; the authors: an "X" for Clear read as a close), Color (the panel at Color: `view.show-section`, the
one exception to the command-menu rule), Show as (the panel at its Show as card), Hide (`representation.hide`), labelled
buttons with no separators, then ⋯, the selection's menu (Menus: its own rows, uncut: Focus, Make a component…,
Measure…, Clip… open their section in the panel, an extension's `summary-menu` rows, More in Selection), opened above
the bar (the stage's bottom row: `side`), its first row ringed from the keyboard. A toolbar: one Tab stop, ← → between
its buttons. Its clear emptying it while it held the focus gives the focus to the canvas (`returnFocus`: the stage's
canvas box). No Narrow to: no command narrows the selection to a kind. A clear of a selection leaves "Selection cleared"
with Restore (`selection.previous`) in its place for `viewerSpec.restoreMs` (8,000 ms; a new selection ends it): a toast
(ui's `StatusPill`: Restore a button with its icon, the time a ring around it, held while the pointer or the focus is on
it, `SelectionBarModel.holdRestore`), then its ✕ ("Dismiss", reached by Tab: `dismissRestore`, the toast and its time
gone; the focus in it goes to the canvas box); a press elsewhere on it does nothing. Why the ✕: a notice with an action
has one (ui status §1; the authors: "would work with toasts with undo as well"), and Restore stays safe from a stray
click. Color, Show as and Hide read atoms: over other kinds only they are greyed "Select atoms first (the selection is 1
volume cell)" (`SelectionBarModel.atoms`), beside other kinds the sentence saying what they act on ("Color the 1 residue
…; leaves 1 volume cell as is") is their accessible description and tip, their name their word.

### Tools

Over the canvas (F-MEAS-4; `@molstar/ui`'s `ToolChip` in the stage's overlays, stage §3.3): while a tool is on
(`models.tool`, plugin › Tools › Tool mode), the active tool's chip, the same for measure, clip and move: its name, what
to click ("Click two atoms for a distance"), what it has so far (the tool's `status`: "1 of 2 picked" while measuring),
Esc, and Done (`tool.clear`); a tool with modes shows them as a strip first (the measure tool's kinds: Distance, Angle,
Dihedral, Label), another chosen being `tool.set` at it. The toolbar's Measure has a menu of the kinds (the tool on at
one). The pill's Measure, and M (the viewer's key after the keymap's, never in a text field), turn the measure tool on
at its last kind (`tool.set { tool: 'measure' }`), pressed while on; a press on the button ends it. The canvas's clicks
are the tool's (the plugin's: the bindings yield). **Escape** ends a tool wherever the focus is in the viewer: a rung of
the ladder after the inner layers (a menu, a card, the shell's Expand: each prevents the key it took), before the keymap
and its focus and selection rung (EC-345; Command menu › Escape's one order).

### Menus

The canvas's menus are routes by kind on ui's `ContextMenus` (context-menu §3; `stageMenus`,
`views/selection/selection-bar-view.tsx`): `atom` (titled by the pick's label), `canvas` and `selection`, each its
`SelectionBarModel` rows, opened through `openRouteMenu` (one route menu open at a time), at most nine rows each, the
rest under More… (ui's default cut: the atom menu's nine rows, an extension's after them under More…; GATE 2).

- **The selection's menu on a thing in it**: where the atom under the pointer (`atom`, the pick at `element`) is
  selected (`inSelection`: `SelectionBarModel.holds`; `selectionKind` `selection`), a right-click opens the selection's
  menu, so a row acts on the set: titled in the bar's words ("5 residues"), its rows `selectionMenu` (Focus, Color…,
  Show as…, Hide, then the summary's after its Focus), each on `target: 'selection'`. The picked atom, never the whole
  pick: a residue sharing one selected atom, right-clicked on another, keeps its atom menu (its Color… colors what was
  pointed at); a selection in another structure, or of other kinds only, is not one the pick is in. Why: the authors,
  with GATE 2's answer: Color…, Show as… and Focus on a selected range acted on the one residue (menus and selection,
  M1).
- **The thing's own rows, a narrow away**: the selection's route has a path, [the selection, the thing]: the title row's
  narrow button ("Narrow to GLU 12", Alt+↓) re-opens the menu at the same point as the thing's atom menu (Measure from
  here, Copy address, an extension's rows), its widen (Alt+↑) comes back (M5). Why: on a selected atom the selection's
  menu would hide them.
- **The check is said when it fails** (`holdsSelection`, also a scene node's Focus): false for a real "not in it" (a
  pick of no structure, a node gone, `struct.target.no-structure`, `struct.scene.not-found`); any other failure false
  too, with a warning in the log, `struct.viewer.selection-check-failed`. A row of the selection's menu whose selection
  was cleared while it was open runs nothing and says so (a warning, `struct.selection.empty`, the selection's words).
- **The bar's ⋯ menu is not one of these**: its own rows (`menu`) on a `ContextMenus` of its own (`mostRows` unbounded,
  opened through `openRouteMenu`, so it is the one route menu open), uncut (its separated More in Selection last), its
  Color, Show as and Hide the bar's buttons. Why: ui's cut is per `ContextMenus`, and the bar's menu was never cut.

Why not `installMenuRoutes` on the canvas: its `find` is synchronous, and the canvas's kind is known only after
`scene.pick` answers; its gesture is the canvas's own (below).

A right-click on the canvas (A5; `rightClick`, `views/selection/canvas-menu.ts`: a right press within the click slop,
`config.interaction.clickSlopPx`, the canvas's one click rule; a right drag, a pan, opens nothing; the browser's menu
suppressed on the canvas either way; `contextmenu` at the press, macOS, waits for the release; a right press released
off the canvas is forgotten; the menu's first row takes the focus on every path), or a press held on touch
(`@molstar/ui`'s `longPress`: iOS sends no `contextmenu`; a touch's `contextmenu` is left to it), listened once a canvas
(attached again, it moves), asks `scene.pick` at the point (CSS px from the canvas's top-left; no view, none): on
something whose atom under the pointer is selected, the selection's menu (above); on something else, the atom menu,
titled by its label (the route's `title`): Select, Add to selection, Focus, Show surroundings (`focus.set` without
framing), Color… (a swatch per color, `picture`), Show as…, Measure from here (the atom under the pointer, picked again
at `element`: the next pick of the measurement running, its kind kept; else the tool on at its last kind, this its first
pick), Make a component, Copy address (`targets.print`, the clipboard where there is one); on nothing, the canvas menu:
Reset camera, Back, Select all, Clear selection (greyed when empty), Hide legends or Show legends (`view.legends`),
Screenshot (`view.export`). Each row runs its command.

## Looks

`views/looks/`: the look's pieces over the plugin's `look-menu` (plugin › Presets › Menu). Models with no DOM
(`looks-model.ts`, `canvas-card-model.ts`), tested in Node; the views draw them.

- **Preset and Styles**: the command menu at the `preset` and `styles` groups (Scene's toolbar, Command menu). Preset's
  rows are the plugin's (`structure.apply-preset.<id>`): the presets' groups as captions, each row's painted thumbnail
  and description in ui's row, the mode as the group's toggle in the menu's head; a row runs on pick, nothing previewed
  on its rest (`config.presets.preview` off by default: the menu a plain command bar). With the flag on, a pure row's
  rest previews it on the canvas, and the stage's corner says "Preview: <title>" while it shows; while it is drawn the
  menu steps aside (dimmed to 0.3, `CommandMenuModel.previewing`, `ViewerCss`) so the structure under it shows. Preset
  opens on the presets, Styles on the quick styles' rows (Default, Illustrative, Stylized), then Color by, Color, the
  palette, a style layer, Wiggle (v5's Dynamics, Uncertainty, Clear). Save look as preset is `preset.save-current`'s
  sentence. A style layer (`representation.add-layer`) lists the layers the current structures already have under its
  sentence, as ui's layer list (`views/looks/layer-list.ts`, `StructLayerList`: the Selection panel's model too; edited
  in place, dragged, removed, cleared through the four layer commands).
- **The theme picker** (Color by's own form): `ThemeTilesModel` lists every theme of the engine (`look.load-themes`
  first: v5's list) that applies to the first current structure, a ui `Swatches` row per category, "Applies to some (n)"
  last; each tile painted with what it applies (Swatches, below; a placeholder until painted, or for a theme with
  neither data nor a table), one preview at a time; the picked theme's help under the tiles. Element symbol is a tile
  per carbon color (v5's `carbonColor`: by chain, its default; by entity, uniform, by element), each painted with its
  params and run as `params` (the picked tile read back from them, `tileKey`). The theme's own params stay in the
  Options fold (v5's every param).
- **Swatches** (`swatch.ts`, `themeSwatch`: the Color by tiles and the inspector's): a theme's swatch paints what it
  applies to what is drawn, from the legends' source (`ThemeInfo.legend` with `drawn`: the node's data, cut to it): a
  table's entries as bands (ui's `SwatchOption.bands`), at most 16 (Element symbol: the drawn elements, a single Zn too;
  a node that draws a ligand, the ligand's), a gradient's ramp a gradient; element symbol's carbon band is its carbon
  theme's own swatch (by chain: the drawn chains'), as the theme colors carbons by it. Only a theme with no legend
  paints from its strip (`themes.preview`: a strided sample misses a rare element). Legends cached per plugin by the
  structure's and the drawn nodes' versions, the theme, its params and the palette (256, least recent dropped). Why
  bands: a gradient between categories reads as a scale (C, N, O, S read as a rainbow).
- **Theme help** (`theme-help.tsx`, v5's color theme help): wherever a theme is chosen, the chosen theme's description,
  then its legend over what is drawn (the plugin's one source, `ThemeInfo.legend`, plugin › Themes › Legends), then
  "Show on canvas" or "Hide on canvas". In Color by's form, under the tiles: ui's Legend over the structure, folding to
  its title (the fold `legendFold`, one per theme and plugin, shared with the corner), the toggle `view.legends`. In a
  representation's full form, under its Color theme row (ui's param help, its ?; `representationThemeHelp`): the legend
  over what that representation draws (read again after each change of the engine's data: a component edited, a
  structure replaced), the toggle that representation's legend (`representation.set-legend`; shown again while every
  legend is hidden, `view.legends` shows the corner too), as Scene's row menu's Show legend. Uniform has a description
  and no legend. The quick section has none. The Selection panel's color takes a color, not a theme: no help there.
- **The palette** (`representation.set-palette`'s own form): Default, Standard (each theme's own: painted as the chain
  theme's list), Colorblind safe, painted from their colors, and Custom: colors typed as text (`#rrggbb`, `rgb()`, a CSS
  name, by commas or spaces), set as a list.
- **Legends** (`stage-looks.tsx`, in the stage's `topRight` column): the legends of the themes the visible
  representations are colored by (`lookMenu.legends`; uniform none), in the stage's top-right column, under the hover
  label's `top-right` place (stacked, never overlapping; a floating stage pane opens in another corner while they show,
  the shell's `freeCorner`), on the raised surface (the same in both UI themes), at most `viewerSpec.legends.max` (3),
  each table at most 12 items then "… n more", a gradient a ramp, one with no entries never drawn;
  `viewerSpec.legends.show` is the default, **false** (legends off until asked for: the author, 2026-11-27), and the
  person's `view.legends` (the command menu's View group, the canvas menu's Hide legends) is kept over it in the
  settings' `layout.legends`; the views given no spec (the Scene menu's Show legend) read the viewer's default through
  `setLegendsDefault` (per plugin, undone with the viewer). Show legend (Scene's "…", Show on canvas) turns the corner
  on with its own legend: its row is checked only while that legend is on the canvas. A legend folds to its title (the
  ui Legend's own: its title a button, a chevron after it, right folded and down open: a folded legend never reads as an
  empty card), the fold kept per theme for the plugin's life (`legendFold`, shared with the theme help; never saved), so
  a theme applied again stays folded. The list is compared by value: the engine's data changing without the colors draws
  nothing again. Only a legend's title there takes the pointer. A representation whose legend is hidden
  (`representation.set-legend`: Scene's Show legend, its full form's Hide on canvas) adds nothing to the corner.

### Canvas settings

Settings' first part (`CanvasSections`, viewer › Settings; the toolbar's Canvas settings opens Settings at it): one
search with the rest of Settings (ui's `formSearch`, styles §8.4: a section with no match hides, one that matches
opens), `CanvasCardModel`'s look sections as expandable wells (a form of one row draws no heading), in the design's
order: Background, Lighting and effects (lighting, occlusion, shadow, outline, fog, illumination, depth of field, bloom,
glow light, tone mapping, effect order), Marking, Camera, Clipping, then extensions' `canvas-section` parts. The model's
This device section (the canvas's design: Performance, Graphics backend, XR, Camera and controls) is not drawn: the
device's rows are the preferences' groups (the same settings). Marking has one row of the look's own beside the
engine's: Adapt the selection color (`marking.adaptive`, off by default: plugin › Selection › Marks). Each look section
is the one form over the engine's params (`canvasLookParams`, plugin › Canvas › Look and device): each row's edit is a
transaction on its section of the look (`models.canvas.edit(view, section)`, `canvas.set` with the section as the row
makes it: every reader of the look has it at once, a drag one step); a device row's on its setting
(`setting:device/<key>`, `settings.set`, no step; Settings' rows of the same setting are the same key). The forms load
in place when the look and the device change (an undo, another view); a row held by its press keeps what is being
edited. The background's style carries the offered background styles (plugin › Canvas › Background styles) as its
Presets: a flat group around the style (v5's Presets menu over it), none offered no group; followed (`sectionList`: a
style offered or taken while the card is open makes the Background section again). Every v5 canvas setting is a row (a
test reads v5's `SimpleSettingsParams` from its source): its look items are the engine's own params (Clipping's Near
beside Far, the engine's `cameraClipping.near`), their labels in sentence case where the engine's are not (Glow light,
Tone mapping, Field of view: Struct\*'s labels over graphics' params, graphics untouched), the device's v5's groups; the
trackball's spin is the device's (and the toolbar's Spin), the layout the shell's.

**What the canvas draws** (`views/looks/canvas-drawn.ts`, over `models.canvas.drawn`, plugin › Canvas › Look and device;
the classic UI's rule, its `limitCanvasSettings`): a row of what the canvas does not compose is hidden (an effect
section it does not list; illumination, multi-sampling and the volumes' resolution where its context lacks the pass,
illumination's budget and pace with it; sharpening and antialiasing where it does not list them), a row the device
cannot draw is disabled with the device's reason (`ParamsFormModel.disable`: an effect's row, illumination's switch row,
the device's rows). Illumination is one row like Fog: the engine's group switched by its `enabled` (ui's `switchedBy`,
params §2), its switch and its sliders, its rows behind the switch (all of them, the engine marking none essential: no
Advanced) and not drawn while it is off, so none of them gives a reason; its device rows, Budget and Pace, are disabled
with "Turn on Illumination to change this." while it is off, in the card and in Settings (`disableDevice`; the device's
reason first where it cannot draw the pass), the display range's row's help ends with what is in effect ("HDR: not
available (this screen is not HDR)": `SettingsViewModel.help`, the form's host help, followed in place). The effects'
order (Effect order, after tone mapping) is one row (`EffectOrderModel`, `effect-order.ts`; drawn by
`effect-order-view.tsx`): its control a disclosure saying how many effects (`aria-expanded`, `aria-controls`), opening
under the row the list of the output chain's effects the canvas lists, first to run at the top (the look's `effectOrder`
over the engine's own priorities, ties by id as the engine breaks them), each named as its section reads (Depth of
field, Tone mapping, Antialiasing, Sharpening: `effectName`, `EffectNames`, the card's effect sections titled by the
same; an effect not there, its id as a sentence-case label). The list is ui's reorder (Visual language › Reordering): a
row dragged by its grip, the grip's ArrowUp and ArrowDown a place at a time, the focus on the moved row's grip (rows by
place, so the moved effect's row is the one at its new place); a move writes the whole order, each effect the number of
the place it lands in (`movedOrder`: the order's own numbers, ties spread ten apart first), one `canvas.set`, one undo
step; a move shows at once and the next builds on it (the order as moved while its runs are on their way: two quick keys
lose neither), standing only on the look and the canvas it was made from: an undo (at once, even back to an order of the
moves in flight), another edit or another canvas drops it, so a later move never sends an undone one again; the list
follows the look (an undo). Closed by its control, the focus stays on it. Why one row and a list: the order is one
thing, and numbers per effect said nothing a person could read. With no canvas every row shows and the order has none.
The card's sections and Settings' device groups are made again where the rows change (a canvas attached, another: the
effects, passes and order listed, never the display range, so a screen change replaces no form, keeps the focus and a
held row), the reasons set again otherwise (another backend); a form replaced holds no subscription of its own
(`ParamsFormModel` has nothing to dispose). Why: a setting the canvas cannot draw would change nothing the person sees;
a pass the host did not compose is not this viewer's to offer. Tested per row on the testing canvas
(`canvas-drawn.test.ts`).

## Snapshots

`views/snapshots/`: the Snapshots tab (`core.tab.snapshots`, `fill`), a chunk (`snapshots-tab.ts`); its model is
DOM-free (`snapshots-model.ts`, tested in Node). Every action is a `snapshot.*` command as the person's; the list's
edits are saved, never undone (plugin › Session › Snapshots).

- **Split as Scene** (the author, 2026-11-30; ui's `ViewSplit`): the rows above, the picked step's editor below ("Pick a
  snapshot to edit it here." with none), the lower part's share kept (`keptSplit`, `splits.snapshots`).
- **Toolbar**: Add (a ghost button at the start: the current scene as "Snapshot n", n the next number from the count
  that no step's name uses, nor the removed one's while it can be restored (neither a remove nor a Restore makes one
  repeat), then applied and picked, so its editor shows), what Add includes beside it (a popover of the session's
  levels, at least one; `config.snapshot.include` until the person picks), Play (from two steps; none with none:
  EC-180), the Story (docked: Story), the list's view (an icon-only `Segmented`, compact or expanded). The view and what
  Add includes are kept per viewer in the `layout` store (`snapshots.view`, `snapshots.include`), never in a session or
  a snapshot. Clear all is the command menu's only (`snapshot.clear`). More (⋯) opens its menu under the button (ui's
  `openMenuBelow`, its `aria-expanded`).
- **Rows** (`role="option"`, numbered, `#key` · the description's first line as text): compact, one line, its icon slot
  kept empty (the titles on the text column under the toolbar's labels) and the shared grip (`ReorderGrip`: drag, or its
  arrows) among the trailing actions before Retake, as every reorderable list's (the author: "maybe we should show the
  grip on the right too like in other places of the app?"); expanded, ui's `ViewRow` `lg` with the step's picture
  (`snapshots.image(key)`), a tile with the step's number where it has none (ui's `data-media-placeholder`: the names on
  one column, never an empty one). A click or Enter picks the row and shows it (`snapshot.apply`), the row's node and
  focus kept (a row unchanged is the same value); a press moving under 4px is a click, not a drag (ui's `reorderRows`);
  on the picked row it unpicks (the scene stays), as Scene's rows; the picked step renamed (here or elsewhere), the pick
  follows it; gone, nothing is picked; A step's picture is the view a moment after Add and Retake (`export.image`, 256
  px on its long side, then `snapshot.set-image`; none without a view): the tile stands until it arrives. The picture is
  asked for by the step's id and taken once the camera has eased into it; the step gone or retaken meanwhile, or the
  camera no longer its own, drops it. Retake and "…" on hover ("…": Retake, Move up, Move down greyed at the ends with
  why, Remove); drag (`reorderRows`, the whole row the handle) or Alt+↑/↓ moves (`snapshot.move`), the focus kept on the
  row; ↑/↓, Home and End move the focus through the rows; a right-click (Shift+F10) opens the row's "…" menu. The view
  switches in place: no row is made again.
- **Remove** is no undo step and asks nothing: "Removed "…" · Restore" under the toolbar for `viewerSpec.restoreMs`
  (`snapshot.restore-removed`; the plugin decides "too late" by `config.snapshot.restoreMs`), then its ✕ ("Dismiss",
  reached by Tab: `dismissRestore`, the row and its time gone; the focus in it goes to the list's Tab stop, else the
  list); a press elsewhere on the row does nothing. Why: a notice with an action has one (ui status §1), and Restore
  stays safe from a stray click. The focus (`removeRow`): a row's Remove with it in the row (itself or its ⋯, where the
  menu gives it back) or lost on the page goes to the row now at the removed one's place, else the previous row, else
  the list, with no row left the notice's Restore; Restore from the notice gives it to the restored row; elsewhere (a
  field, Add, the canvas) it stays, and a failed remove moves nothing. Why: the row and its menu go with the focus,
  which a keyboard user would find on the page (`body`); a focus the person put elsewhere is theirs.
- **Empty** (EC-180): "No snapshots. Add the current scene as one." with no Add of its own (the toolbar's is the one:
  two would be one control twice, and a press on a body's Add would take the focused control away as the row appears);
  no playback chrome.
- **Session** (the toolbar's More, v5's Save as File and Remote States): Save session (`session.save`, `archive`: with
  its data, v5's Session) and Save state (`tree`, v5's State) to the page's download, Open session… (`.molx`, `.molj`,
  `.molsx`, `.molsj`: `session.open { file }`), each with its story. While one runs, More is greyed with what runs. No
  Share: the viewer has no state server (the author, 2026-12-01: not supported in this viewer for now; a v5 fidelity
  exception, v5's Remote States' Upload): the plugin's `session.upload` stays, unused here (plugin › Session); a page
  opened with `?snapshot-url=` still opens it (the app).
- **Editor** (the picked step's, the split's lower part, its header the step and "n of N"): Name (`snapshot.rename`),
  Key (`snapshot.set-key`: the `#key` and `apply-snapshot=` links to it renamed in every description in the same edit),
  Show for in seconds (`snapshot.set-duration`; the list's delay is `null`), Camera in seconds where the step keeps a
  camera (v5's camera transition: how long the camera eases into it as the story plays or the step is shown; 0 jumps;
  `snapshot.set-camera-transition`), Description in Markdown (`snapshot.set-description`). No Preview: the step is shown
  by picking it, and the Story shows its description. The key is checked as it is typed (EC-181: empty, not a key,
  another step's), said at the field, never set; the form follows the step unless a refused key is being typed.
- **Transition** (v5's frames, under the editor's form): its summary ("n frames · s", or "None: add a frame from the
  scene"); with frames, Autoplay and Loop and each frame's length in seconds (`snapshot.edit-transition`, one run a
  change); Add a frame (`snapshot.add-frame`: the scene as it is now, 1 s; the first makes the transition), Remove the
  last frame, Remove the transition (`snapshot.set-transition { transition: null }`). Why frames from the scene: a frame
  is a state of the data, which only the scene can give.

## Story

`views/story/`: the Story panel (`core.card.story`, a `fill` on-demand panel docked in the panel, Layout), a chunk
(`story-card-view.tsx` loads `story-card.tsx`). Opened by `view.open`, the Snapshots toolbar, and on its own after a
load that brought a story (EC-58, `openStoryOnLoad`: the step list at the load's `loaded` differs from the list when the
first load in flight started, so an edit or an undo before it never counts, and two steps or one with a description).

- **Its header is the current step's title** (the part's `heading`: one title, never "Story" over it); "Story" with no
  step, or when the description's first heading repeats the title (`headingRepeatsTitle`): the heading stays.
- **The body** is ui's `StepCard` (`bare`, `title: false`) over a stepper on `plugin.models.snapshots` (every move a
  command): its step row the playback bar (`StoryPlaybackBar`, `inline`) while `viewerSpec.playback.place` puts it in
  the card (`auto`, `card`; then the stage's corner has none), none for `stage` and `off`; the description with the
  Markdown host, images at most `viewerSpec.markdown.maxImageHeight` (320); its footer the narration's bar
  (`plugin.models.audio`: play or pause, the time, stop, close) while a link opened audio. Hiding the panel (its ✕)
  closes the narration (`audio.close`, `closeNarrationWhenHidden`: its body is kept while hidden).
- **Empty** (EC-180): "There is no story. Add snapshots to tell one." with a way to the Snapshots tab. A step with no
  description says "This snapshot has no description. Write one in Snapshots." with the same way.

## Markdown

`markdown.ts` (`@molstar/struct-viewer/markdown`, a subpath: only lazy views use it, so the start carries none):
`createMarkdownHost(plugin, { inert? })`, the host every description is shown with (the Story card, the editor's
preview; a custom UI's). Each link read by the plugin's `readLink` against its commands and
`config.security.linkCommands` (plugin › Markdown):

- **A command link** runs its events' commands in order as `link` (`enter`, `leave`, `click`; a failure stops the rest);
  one with no click is `hoverOnly` (a tap shows its highlight: ui markdown §3). Focus and blur are enter and leave
  (ui's).
- **`#key`** applies its step (`snapshot.apply`, as `link`); one to no step is inert: muted, "No snapshot "key"".
- **Blocked and unknown links** are muted text with the reason (not safe for links; not a link this viewer runs).
  **`https:`** is the renderer's own (a new tab).
- **`inert`** (a preview): command and step links drawn, nothing run.
- **Inline renderers** (an image whose `src` is a link): `color-swatch` (a tile of the text's size, a hairline edge),
  `color-palette-colors` (a bar, `-discrete` in steps); a color is a hex or a name, never an expression. Another engine
  renderer is its alt text (EC-365). A link whose refs (`focus-refs`, `highlight-refs`: scene node ids) resolve to
  nothing is inert and muted, "Nothing named `lig` in this scene" on hover (EC-362); one with some resolving acts on
  those.

## Export

`views/export/`: the Export tab (`core.tab.export`, the rail's Export after Snapshots, the panels' width), opened by
`view.export { section?, output? }` (mod+E; the toolbar's export button, the canvas menu's Screenshot, `export.image`'s
place in the menu). Why a tab, not a card of its own width: one place for every export, and a crop at the panel's width
is enough. The panel is a chunk (`export-view.ts`); its models are DOM-free (`export-model.ts`), tested in Node.

- **Sections** (expandable wells, open as the person left them this session): Image (open first), Camera, Session &
  state, Geometry, Models; extensions' `export-section` parts after.
- **Outputs** (`export-output` parts, an extension's animation): with none the section is Image, its body the image's;
  with one or more it is "Image & animation" (`outputsTitle`: the parts' labels after Image) with an Image | … switch
  over the body (a strip while the names fit, else an Output select: ui's styles §5, `segmentedFits`)
  (`ExportImageModel.mode`: `image` or the part's id); a picked part that goes takes the switch back to the image
  (`offerOutputs`), and the plugin's request follows the switch (`output`). `view.export { output }` opens the tab with
  that output picked (its subject; the command menu's "Export a video…"). Why a slot, not a command check: the output
  brings its own options and footer (Image & animation).
- **The shared frame**: the preview with its crop, Resolution (and its Custom and Print rows), Expand, Axes, Scale and
  Legend are drawn for every output and kept when the switch flips (`frameForm`, `FrameKeys`). The rows are drawn by the
  output in its own `FormGroup`, first: the image's with its own rows (Format and its quality, Transparent, Name, the
  path tracer's: `imageForm`) and footer; a part's with its form, given as `ExportOutputContext.exportFrame`. Why: the
  labelled rows of a section share one value column (Visual language › Layout, L2), and only forms in one group do. Both
  forms are views of the one `form` (an edit is its). An output reads the frame from the plugin's request
  (`models.export.request`: size, crop, overlays). Why: an animation is framed as the image is; flipping the switch
  never loses the framing.
- **Image** (`ExportImageModel`): the request, its plan and the preview's state are the plugin's `models.export` (its
  `edit` on each change, with the whole request: `edit` merges, so what the view leaves out is cleared; its `plan`
  re-resolved with the look and the view's size, its `preview`); the preview (the same `export.image` path run quiet: no
  status message, no task, no busy overlay; raw RGBA at 320 px on its long side, with the request's overlays as the
  download draws them (Axes, Scale, Legend: a toggle shows in it; without them each toggle rendered the same picture
  again, the flicker measured: one render and one canvas commit a toggle, nothing drawn new), again 300 ms after the
  request, the look, the camera or the plan changed, only while Export › Image is shown: `watch`, its subscriptions to
  the look, the camera and the plan made then and dropped when the tab is hidden (the view's scope inactive, `onActive`)
  or the section folds; shown again, one render, at once (not after the 300 ms: the section opening resizes the stage,
  and each step of it restarted the wait, so the first picture came seconds late; what changes meanwhile renders once
  after it); paused too while a task holds the app (a video on the shared pass: `stale`, again when it ends); hidden, no
  render, run or message: why, a hidden preview would render on every scene change): a change marks a settled preview
  `stale`, a render that saw one ends `stale` and renders once more after it (a pending flag: a change mid-render is
  shown) (EC-195); the crop (`CropBox` fractions, clamped, at least `config.export.crop.minPx` a side; a drag outside it
  draws one, inside moves it, on a handle (each edge and corner: `dragCrop`) resizes it with the opposite edges kept; a
  drag of Auto-crop's box makes it a manual one, Auto-crop off: one state for the crop; arrows move it a frame pixel
  (Shift: 10), Alt+arrows its right and bottom edges, Delete clears (the preview a tab stop only once it has a picture:
  before, it is 0 × 0); a press takes no selection (its default prevented, the preview `user-select: none`): the page's
  selection over the picture was a "selected" tint; v5's Crop fits the settled preview's content box with a tenth around
  it once, then it is a box like a drawn one); Auto-crop is `crop: 'auto'` (the content box with
  `config.export.crop.autoMargin` around it, inside the frame: the box shown on the preview is the render's), on for a
  new export (why: an image without the empty frame around it); **Expand (px)** (0) adds frame pixels on each side of
  Auto-crop's box or a drawn one, inside the frame (the request's `crop.expand`; no crop, none): the dashed box stays
  the one the person moves, the footer's size has the Expand; the row shown only with a crop (Auto-crop on or a box: the
  form's hidden `hasCrop`). Where the region encoded is not that box (an Expand; another output's region,
  `models.export.region`: an animation's drawn crop made even or its fitted Auto-crop), the preview outlines it too,
  dotted and muted, not a target (`encoded`, `data-export-encoded`). Why: the box moved and the picture encoded are both
  seen, the handles stay on the one moved. The controls are v5's model (`CropControls`, the screenshot helper; the
  author: the earlier three buttons' logic "doesn't make sense"): **Auto-crop** a switch, "Auto-crop On" / "Auto-crop
  Off" (pressed while on): on, every render crops to its content and the box follows; turned off, the whole frame (v5
  resets the crop as it turns off); off, **Crop** fits the content once (the content: pixels not the background drawn,
  the shown one over the look's, as v5 crops against the canvas's) and **Reset crop** (shown only while a box is not the
  whole frame, `cropped`) restores the whole frame, Auto-crop staying off; a box that is the whole frame is none. Each
  change is one write of the request (one step), so the switch, the buttons, the box shown and the image exported always
  agree; the controls a row under the preview's well (v5's place: never over the picture or the box's handles), the
  switch at its start, Crop and Reset crop at its end; the picture centred in its well, the frame's aspect, at most 80
  units high; Auto-crop's box shown only once the preview settled (the content box of its picture, EC-195), and Download
  with it waits for the settle up to `viewerSpec.export.frame.maxWaitMs` (2,000), then the render crops itself; the
  options as one form (`imageParams(formats)`: Resolution with its Custom (v5's minimum, 128 px) and Print rows by
  `hideIf`, a unit's change converting the numbers, the exact size held and rounded only where shown (back and forth
  keeps the pixels); Format (JPEG HDR, a JPEG with its gain map, everywhere; WebP only where the page encodes it:
  `imageFormats`) and quality, v5's 0.9, JPEG HDR's headroom (v5's 4); Transparent not for JPEG nor JPEG HDR; Axes,
  Scale, Legend as `overlays`; Name, the file's; v5's path tracer rows, Extra iterations and Iteration time, sent as
  `illumination` with the look's illumination on); the footer (ui's `ActionFooter`: the output line as its info, Copy as
  its second action, Download greyed with `export.image`'s refusal or its dry run's). Copy makes the clipboard's item at
  once, in the gesture, its PNG a promise (Safari takes a write only there); without a clipboard for images, or the
  write refused, the PNG is shown to copy by hand (v5's, EC-192) until Done. What an action did goes to the status line.
- **Camera**: `cameraFacts` (v5's rows, the MolViewSpec camera) and Copy MVS camera; a value cut fades with its whole
  text a tooltip (`data-tip-overflow`). No Save or Load viewport: the camera's facts and its MolViewSpec copy are what
  the section is for; `camera.snapshot` and `camera.set` stay the plugin's (a host's camera file).
- **Session & state**: one form (`SessionParams`): Name (a labelled row like the rest, its placeholder "From the loaded
  entries"), Include (`session.save`'s levels, v5's canvas3d and interactivity the scene's) and Thumbnail (v5's image:
  the view through `export.image`, 256 px, as a data URL) and Play on load (v5's: the story plays when the file is
  opened, `session.save { playOnLoad }`); a line pointing to Snapshots to prepare the session (a snapshot with the
  default settings is made otherwise); no Duration (a step's display time is a snapshot's: v5's durationInMs is reached
  there) and no shortcut shown (the save has none here). Save session (`form: 'archive'`) and Save state (`'tree'`). No
  Upload: no state server in this viewer (Snapshots, Session). **Geometry**: with `export.geometry` composed (the
  geo-export extension's `./struct` entry; the app composes it), the format (a Format select in a form,
  `GeometryParams`, as Models': glTF, STL, OBJ, USDZ) and Export, greyed with the command's reason; else it says it is
  the extension's. **Models**: `export.models`, one form (`ModelsParams`): a Format select (mmCIF, BinaryCIF) and a
  Selection switch (on: the selection only; off: every structure), Export at the foot. Why not strips: a labelled field
  reads as what it sets, and the form is the other sections' pattern.
- **Reasons, live**: each footer greys with its command's refusal (`commands.describe`), asked again whenever what the
  `when`s read changes (the commands' context, the scene's roots, the views, the runs): a load or a clear greys or frees
  Models without reopening; the image's dry run is asked again when a view attaches or goes.
- **Ports** (`ExportPorts`): `save(file)` (the page's download), `copyImage(png: Promise<Blob>)`, `copyText` (the
  clipboard where it takes them); a test passes its own.

## State tree

The plugin's cells for experts (F-TREE-1), a docked rail tab (`core.tab.state-tree`, list-tree, after Selection, while
the plugin has `state.get`; a chunk loaded at its first open through the shell's `lazyView`, as Settings, Snapshots,
Animation, Export and History are: a chunk that fails, one line saying so with Retry, never an empty panel (the review's
empty first open: an app rebuilt under an open page, its chunk's old name gone; reproduced, the panel itself reads the
tree as it is when it mounts); `core.page.state-tree` its retired name), **split as Scene** (the author, 2026-11-30;
ui's `ViewSplit`, one ratio of the panel): the toolbar and the tree above, the picked cell below, the lower part's share
kept (`keptSplit`, the `layout` store's `splits.stateTree`). Why: a wide page over the canvas hid what it is about, and
had no rail icon. Opened by `view.state-tree { node? }` (`node` a ref or a selector of one, resolved as the state
commands do: not found and ambiguous fail; the command menu's State tree; Scene's "Open where it lives", `view.open`
with `context: { node, path }`): at `node`, else at the cell of the row picked in Scene (Scene's pick shared while Scene
is mounted, `scene-picked.ts`: a lazy group's row its structure's), else as it was. Opening at a cell picks it, opens
the folds above it and clears a filter that hides it. All state is `StateTreePageModel`'s (headless); every change a
command run as the person's.

- **The tree** (`@molstar/ui`'s `Tree`, virtual): `plugin.models.stateTree`'s nodes, a level a step (12 px), the kind's
  icon (a scene kind's, else the object's type class), the label, the object's description muted, no transformer id; a
  pending mark, a failed mark (its reason in its tooltip), the eye (`state.set-visibility`), "…". Hidden and ghost cells
  muted. **Folds** are the cells' `cell:collapsed` (`state.set-collapsed`, no step; saved with the session). Why: v5's
  folds were the cells', and a session keeps them.
- **The toolbar**: the filter (a plain text over label, transformer and ref, ignoring case: the matches and the cells
  above them, shown open, the folds untouched; nothing matching says so with Clear), the failed count (shown while any
  failed; a press picks the next failed cell; its `data-state-tree-failed` draws it in the danger ink, as a failed row's
  mark: the page's rule, `Button` passing `data-*`). No Add under the root and no root row (the author: "the root will
  always get populated from Home"); an empty tree says "Nothing is loaded yet. Open an entry from Home." with Home.
- **"…"** (a row's, the column's, a right-click; read as it opens: `state.applicable`): v5's actions that apply (each
  `Name…`), Add (a submenu of every transformer that applies, by name), Retry when failed, Remove. Under a failed cell
  nothing can be added (greyed with why). Choosing an action or a transformer opens its form in the column
  (`state.read-params`, at its defaults): Apply (`state.run-action`) or Add (`state.apply`, the new cell picked),
  Cancel. Why: v5's state actions stay usable here (the author: "details should be accessible").
- **The cell** (the part below): a pinned header (the kind's icon, the label, the kind in a word, the eye, "…"), the
  error with **Retry** (`state.update { ref, force: true }`, no step) when failed, Parameters, Details (transformer,
  reference, tags, flags). **Parameters are a draft** (`CellDraft`, `state.read-params`): edits stay in the form;
  **Update** runs one `state.update` with the changed top-level params (one step); Reset loads the cell's values. A
  change of the cell from elsewhere (an undo, a command) loads into an unedited form; an edited one keeps the edit and
  says the cell changed elsewhere; while the focus is in the form a load waits until it leaves (EC-42). A draft left
  with edits is kept until its cell goes or it is reset, its row marked edited, and picked again it resumes (an unedited
  one goes); what is being added is kept the same way until Apply or Cancel (a pick leaves it; the same choice resumes
  it); the latest read wins. Why: an edit is never dropped silently. A refused Update keeps the draft, the reason in the
  status line (the plugin keeps the cell's values). A failed cell's Update is greyed with why. The form is
  `@molstar/ui`'s `ParamsForm` with an editor registry (`ParamsEditors`; a representation's choices by provider, as
  Scene's inspector).
- **A failed cell** stays only from outside a command (a session's, a run that completed): a command's failed apply or
  update is put back (plugin › Tools › State tree).

## Animation

`views/animation/`: the Animation rail tab (`core.tab.animation`, clapperboard, after Snapshots, while the plugin has
`representation.wiggle` or `trajectory.play`), a chunk (`animation-tab.ts`); its model is DOM-free
(`animation-model.ts`). Every action a command run as the person's; a refusal said on the status line.

- **Play**: the animation (a choice of what this plugin plays: Camera spin and Camera rock, v5's trackball animations
  with their own params, played as the device's `animate` setting, `settings.set`, no step; Model frames with v5's
  trajectory options (mode, direction, timing and its rate), `trajectory.set-options` then `trajectory.play`, with the
  trajectory feature; Snapshots, `snapshot.play`, with the snapshots feature), its params under it, Play and Stop (Stop
  stops everything that plays, the camera's and the frames alike, started here or elsewhere; Play stops the others
  first); the footer says what plays.
- **Wiggle** (v5's Procedural Animation): Mode (Dynamics, Uncertainty) and Amplitude (Uncertainty's), Apply
  (`representation.wiggle { mode, scale? }`, one step), Clear (`{ mode: 'clear' }`).
- **State animations** (v5's, `animation.play`, plugin › Canvas › Animation): Unwind assembly (the duration, Loop, the
  structure), Spin structure (the duration, Loop, the axis as a vector or a principal axis A, B or C, the origin as the
  structure's center or a point), Explode units (the duration) and Interpolate snapshots (the duration of each step);
  with the plugin's animation commands. They play and stop as the others: one at a time, Stop stops them too.

## Settings

`views/settings/`: the Settings foot tab (`core.tab.settings`), a chunk (`settings-tab.ts`); its model is DOM-free
(`settings-model.ts`, tested in Node). One tab for the canvas and the preferences (the author, 2026-11-30): two parts,
each headed with what it is (hidden, heading too, while the search finds nothing in it). **The canvas** first (Looks ›
Canvas settings), "Part of the scene: undone step by step, saved in snapshots and sessions"; then **the preferences**,
"Yours: kept between visits, never in a snapshot or a session". Opened at `canvas` or a canvas section
(`view.open { section }`, the toolbar's Canvas settings; `lookFocus`'s `<section>|<words>` sets the search too), it
scrolls to the canvas's part. `core.card.canvas` and `canvas` are retired names for it (`RetiredParts`).

- **Search**: one field over everything (ui's `searchParams` per form, a group's title taking its words first; a
  behavior by its category, label, description and id; Storage by its stores): only what matches shows, its sections
  open; cleared, the person's own open state returns.
- **Groups** (preferences, `settings.set`, no undo step), folded: Appearance (`layout`: Theme, Legends, Messages: a
  status message's seconds, 2–15, 3 by default, `followMessageSeconds`), Camera controls (not the canvas's Camera),
  Performance, Advanced (the device's `DeviceParams` by intent, `DeviceSettingsGroups`, marked "This device": neither
  undone nor saved in a session). A form follows a change made elsewhere (a host, another tab, Forget). A group of one
  row shown (derived from its values: a `hideIf` moves it) draws no heading (styles §8): the row stands alone.
- **Behaviors**: every behavior of `models.behaviors`, as it comes and goes (a category's rows a state, keyed by id),
  grouped by category (case-insensitive, capitalized; a category of one behavior, or of none the search shows, draws no
  heading; no behavior shown, no section), `viewerSpec.settings.behaviorsFirst` first (default the focus's
  surroundings); each one `SwitchRow` (ui styles §8.5): its label, what it runs on (its triggers) or a failed one's
  reason (its switch tries again) as the description, Reset and Options trailing, the switch last
  (`behavior.set-enabled`; on while enabled, registered or not yet, off when it failed); Options folded under it
  (`behavior.params` at the first unfold; a failed read is not kept: its reason and Try again; an edit is
  `behavior.update` with the changed param), Reset while it differs from the composition's (`behavior.reset`). Only the
  generic commands.
- Extensions' `settings-section` parts, then **Storage**: what the page keeps beside the plugin
  (`StructViewerOptions.kept`, `KeptItem`: a name, a value and its forget; the app's theme, "Theme · Dark", this
  browser), then `storage.list`'s rows, each with Forget (`storage.forget`, the page's item's own forget), and Forget
  everything (the page's items too; without a store that keeps (`models.settings.keeps`, never the list, loaded later),
  the page's items alone, never `storage.clear`, which would reset this visit's settings; its help says what it forgets,
  `forgetsAll`), which alone asks, inline, once (`storage.clear { confirm }`; the question withdrawn on a fold, a
  search, a reload of the list; a press while it clears does nothing); "This viewer keeps nothing between visits" only
  without a store that keeps (`models.settings.keeps`) and with nothing the page keeps (an embedded viewer's: no item
  given). A Forget that takes its row moves the focus to the Forget now in its place, else the last, else Forget
  everything, else Storage's toggle; Forget everything that empties the list sends it to Storage's toggle too. Why the
  page's items: the app's theme is kept in the browser, not in the plugin's stores (memory in the app), and Storage said
  nothing was kept while it was.

## History and Log

`views/history/`: the History foot tab (`core.tab.history`), a chunk (`history-tab.ts`): the steps above, the Log below,
ui's `ViewSplit` between them (styles §8.4). The Log's share (the divider's release, a key) and the person's filter are
kept in the `layout` store (`history: { log, filter }`, `settings.set`); the filter is followed from the viewer's making
(the store may load later), applied when the kept filter itself changes, never on another layout write (a Show's
problems stay), checked (unknown kinds dropped). Why one panel: what happened and what was said are read together (the
author).

- **Running tasks** at History's head while any (ui's `TaskList` over the status's tasks): each task and its parts with
  progress and Cancel.
- **History**: `@molstar/ui`'s `HistoryView` over `plugin.models.history` (ui history §4): Start at the top, the steps
  oldest first, the list opened at the position; each step its origin's icon and name (the plugin's origins: the page, a
  file, a link, a script, you), what was done to what (its label, plugin › History › Step labels; else the step's
  `target` beside it) and its time; undone steps muted after the position with Redo to; the unsafe ones' reason ("Too
  old to undo") and the large-scene note once checkpoints are off. Every control is a command (`history.undo`,
  `history.redo`, `history.go { step }`, Start `step: 0`), so the status line says each result. Empty: "Nothing has
  happened yet.". No Log button: the Log is under it.
- **The Log** (History's lower part, `section[data-log-panel]`): ui's `LogView` over `plugin.models.log` (ui log §3):
  every message with its detail and code, All, Errors, Warnings and Info with their counts, More filters (Success,
  Debug, Messages and a source each: v5's levels message, info, warning, error all reachable), a text filter, a repeat
  one entry with its count (the plugin's merge), an entry's action run as its command. The status line's message and a
  failure's Show open History (Show at the problems: `LogProblems`, not kept).
- **The Log card retired**: `core.card.log` and `log` resolve to `core.tab.history` (`RetiredParts`, `partIdsOf`), so a
  script, a link or a kept layout naming it still opens; a kept layout listing it places nothing (the shell drops a view
  it does not have); a host spec naming it (`cards`, `tabs`, `toolbar`, `overrides`) has the name dropped and said once
  a name (`struct.viewer.retired-part`, a warning), never a failure at start (its overrides are not History's).

## Help

`views/help/`: the Help foot tab (`core.tab.help`, `fill`), a chunk (`help-tab.ts`) loaded at its first open; its model
is DOM-free (`help-model.ts`, tested in Node). `help.show` (the `viewer` extension's, `?` from the plugin's defaults)
opens it. The body is `@molstar/ui`'s `HelpView` (ui commands §6.6) over a `KeysModel` on the plugin's command manager;
its search a `ViewToolbar` over the scroll (`PinnedHeader`: the field stays while the keys scroll).

- **The status line of Basics**: with `viewerSpec.badge` (the app's "Beta") a line over the Basics says Struct* is new
  and still tested, feedback welcome, v5's viewer available; none without. Why: the status is the spec's, one field
  every place that names the app reads (`views/status-badge.tsx`).
- **Basics** (`HelpBasics`): load, select, focus, color, show as, image (v5's help sections), commands, undo; each a
  sentence, the keys of its commands as the keymap has them now (a remap shows), and a button that runs its command as
  the person's (`view.open` Home, `selection.set-mode`, `view.export`, `view.open-commands`, `history.undo`).
- **The keys** by area (a command's category) and scope (the plugin's keymap's: a default's scope too, so the canvas's
  keys are told apart, "on the canvas"; a chord id read back with ui's `parseChord`, commands §6.5, as the stage's
  canvas keys are), several keys per command with "or" between, conflicts first (and under them the shadows: a canvas
  key that a global command has too), naming the one that runs (plugin › Keys › Conflicts: the table's over a command's
  own over a default, then the order).
- **Change keys** (`pluginKeyEdits`): Change, Add (one more key), Clear, Reset, Give a key to…, Reset all; each one
  `behavior.update` of `core.behavior.keys`'s table as the person's (`remapUpdate`; Reset the entry as `undefined`, so
  the host's or the command's own shows again), so a remap is kept like any preference and the keymap follows. What a
  change said goes to the status line too; a chord the browser keeps is refused (ui's `ReservedChords`); clearing
  `help.show`'s key or giving `?` away says Help still opens from the command menu. Without the keys feature (the
  minimal spec) the edits are ui's keymap's person layer, for the visit.
- **The canvas's bindings, read and never written here**: the camera's gestures from the engine's trackball bindings
  (`cameraBindings`: v5's "Moving in 3D"); what a click does by mode (`clickTable`, Interact and Select) from the active
  gesture behaviors' `explain` (plugin › Behaviors › Explained: `plugin.behaviors.explain`), never from the bindings'
  table alone: a host's replacement shows its own lines, a host's own gesture behavior its lines beside them, a tool's
  claim too; in one behavior the canvas's line over every surface's and a mode's over none (the bindings' order). None
  is remappable here: a click is a host's (the bindings' params), a camera gesture the engine's.
- **The search** (`keys.query`): one rule (ui's `searchTakes`, a form's search) over the keys (title, aliases, area,
  keys as shown), the Basics (title, sentence, words, keys), the tables and the camera's bindings; nothing taken: "No
  key or command matches." with Clear the search.

## Ports

`domPorts()`: the frame clock and the DOM's media port, as `createStructPlugin`'s options; the app adds its persistence
key (and its storage, with the settings lane).

### Canvas host

`domCanvasHost(container)` (`dom-canvas-host.ts`): what `plugin.attachCanvas` takes on a page; the viewer gives it the
stage's `[data-struct-canvas]` (`StructViewerOptions.canvasHost`), at creation, before a host loads (plugin › Lifetime
allows either; at creation the first load draws with no attach after it). `create` puts a canvas filling the container,
makes the graphics context on the first of the default backends (its own asset manager reads only the graphics layer's
files; every location a person or a file names goes through the plugin's assets port and its read policy), then
`Canvas3D`. **What it draws is the viewer spec's** (`StructViewerSpec.canvas`: `effects`, `passes`, the one place a host
says it): the viewer gives them to the canvas host at attach with the device's backend and power preference
(`DomCanvasOptions.effects`, `passes`: their carrier); where the spec leaves one out, the engine's (`create`'s `effects`
and `passes`: its registry's, the canvas feature's), else the built-in effects (`DefaultCanvasEffects`) and every
optional pass (`DefaultPasses`), as the default spec does (composed by the host, so a module that reads the spec never
loads the effects' code); a spec gives fewer as the headless host does (`@molstar/plugin-headless`'s screenshot helper),
and Settings hides the rows of what it leaves out (Looks › Canvas settings, What the canvas draws). Why: a canvas lists
what it draws, and one given none draws no occlusion, shadow, outline, bloom, glow light, depth of field, tone mapping,
antialiasing, sharpening, illumination, multi-sampling or clip ghost, its look's values kept, never drawn; the default
effects' code is on the bundle that composes them (the viewer's root, which the plugin's entries never import). Tested
with a stand-in canvas composed as asked (`dom-canvas-host.test.ts`): the defaults, fewer, a spec's without occlusion
(no Occlusion row), a look's occlusion and outline listed and reaching the canvas; it resizes with the container (a
`ResizeObserver`) and with the device pixel ratio (a media query on the current ratio, made again at each change). **A
resize is sized and drawn in the observer's callback** (`handleResize`, then a `tick`: the callback runs after layout
and before paint), and a size the canvas has (the container's fractional box in device pixels: ratio and pixel scale in)
sets nothing, and a hidden container (0 × 0) keeps the last size: sizing a canvas clears it, so a draw a frame later
(`requestResize`) showed a blank frame at each step of a drag, the panels' blink. The sequence band's canvas (Seq*'s
surface) does the same on its own. A create that fails half way disposes what it made (the context, the canvas) before
it rejects; `dispose` (the plugin's detach) disconnects the observer, removes the listener, disposes `Canvas3D` and the
context and removes the canvas. Why in the viewer: it is the page's, and `@molstar/graphics` is the viewer's only for it
(Names). **XR** is the viewer's too (plugin › Canvas › Look and device): the viewer wraps the host it is given
(`withXr`) and follows the engine's XR of the canvas it made (`XrPort`, `viewer.xr`: `supported`, `presenting`, `set`),
let go when the canvas goes; `view.xr` enters and leaves (refused, with why, where the browser offers no session).

## Themes

- **The UI theme** (F-THEME-1): `auto`, `light`, `dark`, `blue`, `contrast` (`@molstar/ui`'s tokens) on the root's
  `data-msui-theme`; the spec's until the person picks one (the rail's Theme menu, `view.next-theme`), then kept in the
  `layout` store (`theme`). Its light or dark (blue and contrast dark, auto the platform's) is the plugin's
  `models.settings.uiTheme`: the canvas's background follows it while `look.behavior.background-follows-ui` is on
  (`StructViewerSpec.backgroundFollowsTheme`, default on: the viewer sets the host's layer as its spec says, so the
  person's switch in Settings wins), never over one the person set; the chrome over the canvas follows the canvas's own
  color (F-SHELL-14).
- **The kept theme** (the app's page): the browser keeps the theme in `localStorage` under `ThemeStorageKey`
  (`readStoredTheme`, `writeStoredTheme`, `keepTheme`: every read and write in try/catch, the spec's default when the
  storage is unavailable). The app starts with it as the person's pick (`layout.theme`, set before the viewer is made,
  not the spec's) and keeps each pick (`keepTheme` over `pickedTheme`: none picked writes nothing); it tells the viewer
  what it keeps (`kept`: "Theme · Dark" in Storage), whose Forget clears the key (`forgetStoredTheme`) and the pick, so
  the spec's theme shows and stays (the next visit's too); its `index.html` reads the same key in a tiny inline script
  before the first paint and sets `data-msui-theme` and the theme's background on the page's root, so a dark theme never
  flashes white (the viewer's root sets the same attribute from the same value, never another). The app keeps `<html>`
  in step with each change (what body-mounted menus read) and stops with the viewer; an embedded viewer neither reads
  nor writes the key. Why: the plugin's stores are memory in the app (no browser storage port), and the first paint
  cannot wait for the app.
- **The splash** (the app's page): `index.html` draws the favicon's star (its outline, the logo's colors around it; the
  light or dark set by `data-msui-theme`, else the system's) on the theme's background over `#app` before any script.
  Its inline script fades it out and removes it once the app sends `struct-viewer:ready` on the document (`index.ts`,
  also when the viewer could not be made) or a script fails: no sooner than a second into the page, after two frames
  (the viewer's first paint under it); without the fade with reduced motion. The page needs nothing of the app for it.
  Why: the blank page showed a half-made frame (a dot at the top left) while the app composed; a second, so it is seen
  rather than flashed.
- **Isolation** (F-THEME-2): the viewer's CSS (`ViewerCss`) is in `@molstar/ui`'s cascade layers (`msui.components`),
  every rule under `[data-struct-viewer]`; registered with the UI's styles and adopted by the document or shadow root
  the viewer is connected in, when it is (a hidden `struct-viewer-styles` element), never as a `<style>` in the host's
  tree. Why: a host's unlayered styles win, and another Mol\* UI on the page is untouched.

## Visual language

- **Long forms and one row** (ui's styles §8.4): Settings takes one search over its forms, the canvas's and the
  preferences' (ui's `formSearch`): the matching rows show, their sections open, the rest hide; a section or form of one
  row draws no heading (Occlusion, Fog: the row's label names it). A switched group's rows (Illumination's Steps) are
  found only while it is on (ui's params §2): off, they are not drawn, so a search for one finds its switch row only by
  the group's own name.

A view composes `@molstar/ui`'s components and tokens; its own styling is layout only (a display, a gap from a token, a
fixed region's width), never a control's or a row's look, the accent or a color outside data. Why: one look for every
Mol\* UI, restyled by the tokens, dark and contrast for free.

### Lint

`_lint/visual-language.mjs` over the viewer's `src` and the Storybook's built-viewer stories (`_stories/viewer/`; tests
left out; comments not read): no `<input>`, `<select>`, `<textarea>`, `<button>` in JSX nor made by
`document.createElement`; no inline style setting `border*`, `background*`, `box-shadow`, `outline*`, `padding*`,
`margin*`, `font*`, `color`, in any form (a string or a template over lines, `style={{ … }}`, `el.style.*`, `cssText`,
`setProperty`); no `--msui-accent`; no hex, `rgb()` or `hsl()` in an inline style. A line opts out with
`// visual-language-ignore: <why>` on the line before (a data color). Run by a quick test and by `pnpm lint`.

### Words

A button names what happens next, in the person's words, never only where it happens ("Switch to Select"; never "Measure
on the canvas"); a tool that takes the next clicks says in its tooltip what they do and how it stops ("Pick points on
the canvas · Esc stops", Measure's toggle). Why: the place is not the action (the author: "i don't know what 'measure on
the canvas' is supposed to mean").

### Strips and selects

ui's rule (styles §5, when a strip fits; `segmentedFits`): a `Segmented` for a mode flipped while working, of two to
four short one-word names or up to six icons; a choice picked once is a `Select` in a labelled row; a boolean a switch.
Every use in the viewer:

| Where                                | Options                                | Verdict                                                              |
| ------------------------------------ | -------------------------------------- | -------------------------------------------------------------------- |
| Scene › Inspector, the quick type    | the common types, icons                | strip (a mode, icons)                                                |
| Volume › Inspector, a slice's Axis   | X, Y, Z                                | strip                                                                |
| Sequence › Inspector, Style; Chains  | Tracks, Text; All, None                | strips                                                               |
| Sequence › Inspector, Letters        | Plain, Residue classes, Hydrophobicity | select (a scheme, long names)                                        |
| Snapshots, the list's view           | Compact, Expanded, icons               | strip                                                                |
| Selection › Color, the kind          | Color, Transparency, Glow, Material    | select (one long name: wrapped one alone)                            |
| Selection › Show as, Add or Replace  | a boolean                              | switch (Replace)                                                     |
| Export › Image, Image or an output   | Image and the outputs' names           | strip while they fit, else a select                                  |
| Export › Geometry, Format            | glTF, STL, OBJ, USDZ                   | select (a format picked once)                                        |
| Export › Models                      | Format; Selection                      | select; switch                                                       |
| A stage pane's open panes            | their names                            | strip while they fit, else a Plot select                             |
| The tool chip, Measure's kinds       | Distance, Angle, Dihedral, Label       | strip (ui's `ToolChip`)                                              |
| The command menu, a query's language | the registry's languages               | select (ui's)                                                        |
| Show as's form in the command menu   | the common types, icons and names      | `Choices` (primary picks on declared columns)                        |
| Selection › Clipping, a cut's Shape  | Plane, Sphere, Box, Cylinder, Cone     | a select by the rule (five names); the clipping section's own change |

### Reordering

A list that can be reordered is dragged: `@molstar/ui`'s `reorderRows` on the list and a `ReorderGrip` on each row
(`components/reorder`), its arrows the keyboard's path, never arrow buttons as the only control (the layers, Measure's
picks, the effects' order). Why: one gesture for every ordered list (the author: "should obviously get drag and drop
reorder").

### Layout

The rules a view's layout keeps, at 1280 and 390 px, light and dark, right to left: reviewed by the look as a view is
added or changed, in the browser (jsdom lays nothing out). Code cites them by number (`L2`).

- **L1 one inset**: a section's parts start on its header's text column; a block ending on the trailing column (a
  footer's actions) may start past it, never before. A field's help (its `?` opened as any fold) starts at its box, as a
  control does: on the inset, never full-bleed to the card's edge.
- **L2 shared columns**: a section's labelled rows on one value column (a form's subgrid, or several forms in a
  `FormGroup`), and so are the forms of one stack outside a fold (an inspector's: the focus's options and its
  surroundings, a structure's source); a narrow form, its labels over its values, is its own.
- **L3 strips**: a strip that wraps is an even grid: one width (the widest content's, `evenColumns`), wrapped lines on
  the first line's columns, the last left on them, never one segment centred alone. A strip of names fits one line or is
  a `Select` (ui's styles §5, when a strip fits): any wrapped strip of names is a break, however few its lines
  (Selection's Color | Transparency | Glow | Material wrapped "Material" alone). A row on columns it declares
  (`Choices`' `columns`, `data-columns`: Show as's two by two) is laid out so, when its laid-out tracks are the count it
  declares (`--msui-choices-columns` or an inline `repeat(<n>, …)`: the attribute on an auto-fit strip exempts nothing);
  swatches have no names and wrap on even lines (a last line one fewer at most: five and four, never seven and two);
  under 180 px, the narrowest docked width, a strip wraps by design.
- **L4 text**: a control's own label never cut; variable text cut on purpose (a fade or an ellipsis) with its whole text
  in its tooltip; a label (40 characters at most, a row's or a form's) never cut to under half its text in a row 240 px
  wide or more (its place is the wrong one; a description shrinks first, a narrow row may cut a name); no text past its
  box. A well's header (`Expandable`, `fixedTitle`): the title at the start, its description muted at the end against
  the chevron, never under it, cut with an ellipsis and whole in its tooltip (ui styles §5).
- **L5 nothing past its container**: no box past the nearest surface or clipping box; no panel, card, menu or overlay
  scrolls sideways (a table or code in text, a sequence (`data-scroll-x`) may).
- **L6 no overlap** of siblings in a row; nothing in a table cell painted past it into the next column (a key cap that
  does not wrap); no empty band under a stacked part's content above its divider (but a `ViewPart fill`: ui styles
  §8.4).
- **L7 targets**: a press target at least a line of text (16 px) either way.
- **L8 labelled fields**: a select or text input in a row has its label in the row's label column (text of the row
  beside the control), never only an `aria-label` that shows the value alone.

Why: the author's looks at the Selection panel ("broken UI on all (paddings, overflows, ...)"); every lane's jsdom tests
had passed.

## Hosts

How a page embeds Struct\*: one call, the custom element, the app's URL. All three read into one contract (`host.ts`,
its own entry `@molstar/struct-viewer/host`: it composes the default plugin, which the root never imports), so an option
or a load does the same from each.

### Embedding

- **`createStructViewerHost(target, init)`** (v5's `Viewer.create(elementOrId, options)`; the app's `createViewer`, the
  same over its composition): `target` an element or its id (none: it rejects before anything is made); the plugin made
  from `init.pluginSpec` (default `DefaultStructPluginSpec()`) with the options' configuration over it, on `init.ports`
  (default `domPorts()`, no `persistKey`: a host keeps nothing unless it says so, and several share a page); the viewer
  from `init.viewerSpec` with the options' layout over it; the canvas `domCanvasHost` with the options' backend and
  caveat; then `applyHostOptions`; then `init.loads`, in order, as `host` (`loaded`). It returns
  `{ plugin, viewer, options, loaded, load(...loads), loadAs(origin, ...loads), dispose }` (`load` as `host`, the host's
  code; `loadAs('url', …)` for what markup or a link names). A creation that fails disposes what it made before it
  rejects.
- **Sized by its element**: the viewer's root fills it (`width`, `height` 100%); the canvas follows its container (Ports
  › Canvas host). A page sizes the element; the viewer never sizes the page.
- **Several on a page**: each its own plugin, viewer, keys (a focused viewer's) and Shift (the one under the pointer or
  focused); one persist key a plugin (plugin › Persistence), so a host that keeps a layout gives each its own.
- **Disposal** (`dispose`, twice is once): the viewer (its listeners on the window and the document, its root, its
  canvas and loop), then the plugin. What the page installs once (the DOM runtime's delegated events) stays for the
  next. Tested: two mounted, one disposed leaves none of its listeners, no root, a plugin that refuses runs; the other
  keeps working (`host.test.ts`, no canvas: jsdom has none). The canvas host's own disposal (its canvas, observer, ratio
  listener, context) is `domCanvasHost`'s test with stand-ins (`dom-canvas-host.test.ts`); the two together are not run
  in jsdom.
- **Options** (`StructHostOptions`, v5's `ViewerOptions` by what they do here): `hostPluginSpec` writes
  `config.data.providers.pdb` (`pdbProvider`), `config.volume.streaming.server` (`volumeStreamingServer`),
  `config.canvas.lookDefaults` (`illumination`, `backgroundColor`, over the spec's own), `config.settings.overrides`'
  `device` (`pixelScale`, `pickScale`, `transparency`, `resolutionMode`, `graphicsBackend`, `powerPreference`: a host's
  values for the run, over the person's kept values, never kept, plugin › Configuration), `config.reporting.log.debug`
  (`debug`); `hostViewerSpec` the layout (`embedded`), `theme`, `splash`, and `backgroundFollowsTheme: false` with a
  `backgroundColor`; `hostCanvasHost` v5's `webgl` backend and `allowMajorPerformanceCaveat`; `applyHostOptions`
  `view.set-layout { panel, controls }` (v5's `layoutShowControls`, `collapseLeftPanel`, `layoutControlsDisplay`;
  controls never under `embedded`), `view.expand` (`layoutIsExpanded`), the core's debug and timing modes
  (`holdDebugModes`: the process's, every viewer's on the page, never one's; held while a host that set them lives, put
  back as they were after the last one's disposal). Why the device as the run's overrides: a link's pixel scale is the
  page's for this visit (v5's: applied, never kept); it wins over a kept value and is never written into the person's
  preferences; what the person sets in the run wins over it.
- **Loads** (`StructHostLoad`, v5's loading calls as data; `hostLoadCommand` the command of each, `runHostLoads` them in
  order, each its own run, a failure the status line's and the next still runs; one that cannot be made, bad base64, is
  that load's error in the log, never a rejection): `snapshot` (`loadSnapshotFromUrl`: `session.open { url }`, the bytes
  tell the type), `snapshot-id` (`setRemoteSnapshot`: `<stateServer>/get/<id>`, v5's server by default), `url`
  (`loadStructureFromUrl`, `loadUrl`: `data.load-url`, no format detected), `mvs` and `mvs-data` (`loadMvsFromUrl`,
  `loadMvsData`; `.mvsx` text as base64 after `base64,`: `data.load-mvs`), `entry` (`loadPdb`, `loadPdbIhm`,
  `loadAlphaFoldDb`, `loadModelArchive`: `data.load-entry`), `emdb` (`loadEmdb`:
  `data.load-volume { source: 'pdb-emd-ds' }` on `emdbProvider`'s server). v5's other calls are the plugin's API as they
  are: `loadStructureFromData` and `loadFiles` (`plugin.api.data.loadData`, `loadFiles`), `loadTrajectory`
  (`data.load-trajectory`), `loadVolumeFromUrl` (`data.load-volume { url }`), `handleResize` (none: the canvas follows
  its element), `structureInteractivity` (`selection.set`, `highlight.*`, `focus.set`), `subscribe` (`plugin.events`,
  the models).
- **The device's backend and power preference** are applied when the canvas is made (`StructViewerOptions.canvasHost`
  gets them from the device settings at attach; `domCanvasHost(container, options)`): a change takes effect at the next
  canvas (a reload). `powerPreference: 'default'` keeps the engine's (`high-performance`, v5's).

### The custom element

`<struct-viewer>` (`element.ts`, its own entry; F-API-6, EC-245):
`defineStructViewerElement({ tag?, defaultSpec?, create? })` defines it once (a second call, or a page that defined the
tag, keeps the first; it returns whether it defined it); the app's `defineElement()` over its composition.

- **Itself the target**, no shadow root: the viewer's styles are adopted where its root is connected and its menus mount
  on the page's body, both the page's. Its defaults (a block, `position: relative`, 320 px high) are a stylesheet of no
  specificity (`:where(struct-viewer)`, once a document): any rule of the page wins, never an inline style.
- **The attributes are the parameters** (Parameters: one reader, the same names as the app's URL): the options read when
  the viewer is made; the loads run after it as origin `url` (the page's markup, as a link's parameters: an embedding's
  hosts list and its refusal of the private network hold; a host's own call is `host`). A load's attribute changed
  (`pdb`, `afdb`, `emdb`, `url` and its `url-format`, `mvs-url`, `snapshot-url`, …) runs the loads it names now that
  this viewer has not run: the changes of one task load once, a microtask later (`url` then `url-format`: one load); a
  load is known by its own source (an entry by each id, a URL by its address; never `assembly`, `all-models` or a
  format), so only what is new loads; the loads run one after the other, in the order the changes came. `theme`,
  `hide-controls` and `collapse-left-panel` follow their changes (`settings.set` of the theme, `view.set-layout`); the
  other options are read at creation only. Set while the viewer is being made (between connect and `ready`), the
  followed ones apply once it exists; one read at creation only is said in the log (it applies when made again). A value
  it cannot read is a warning in the viewer's log. Only the reader's names are read: a page's `id`, `class`, `data-*`
  are its own.
- **`spec`** (a property: `{ plugin?, viewer? }`, default `defaultSpec()`, else the defaults): a new one makes the
  viewer again. **`viewer`** the host (`StructViewerHost`) while made; **`ready`** resolves with it (a new promise after
  the element comes back or the spec changes) or rejects as the **`error`** event fires (`detail.error`); **`ready`** is
  also an event (`detail.viewer`).
- **Moved within the page** (disconnected and connected in one task) it keeps its viewer; **removed**, a microtask
  later, it disposes it; back, it makes a new one. Makes and disposals run one at a time, so a persist key a host gave
  is free before the next viewer takes it. Tested in jsdom (`element.test.ts`).
- **Example**: the app's `embedded.html` (`build/embedded.html`): two viewers by `createViewer`, one disposed by a
  button, and the element whose `pdb` a field sets.

### Accessibility

A pass over the shell (axe in jsdom over its main states: Home at start, Scene with a structure, Settings, History,
Help, the command menu; `accessibility.test.ts`, the quick lane), with fixes as `@molstar/ui` patterns:

- **Landmarks**: the shell is `@molstar/ui`'s (`application` "Workspace"); its main area a named region ("Main area"),
  never a `main` (the page that embeds it has its own); the rail a `nav` ("Views and tools") of named tab lists, its
  tabs roving (one in the tab order); the panes' titles headings; the status line said politely by ui's one announcer
  (no region of the viewer's own).
- **The canvas** (`StructStage`: ui's stage `canvasLabel`, stage §2): a `group` in the tab order, "3D view" its role's
  description, named by what is loaded (the scene's roots: "1CBS", "2 structures"; "Nothing loaded" when empty; never
  the facts, which are counted only when read), its keys the keymap's `canvas` scope (`data-msui-scope`), listed as
  `aria-keyshortcuts`. The keyboard path: Tab to the canvas, then its keys (R reset, F frame, B back, mod+A all, the
  story's arrows) as the pointer over it gives them; the engine reads no key off the canvas's box (only its own
  `<canvas>`'s), so a key runs once.
- **Focus order**: the main area (the canvas, the stage's chrome), the rail, the open panel; the command menu returns
  the focus where it was (Command menu).
- **The check's canary** (ui's dom § Tests, canaries): the test's copy of ui's axe helper reports a name without its
  visible words and an unnamed button planted in an open view, under the shell root's `overflow: hidden`, by a run over
  the whole viewer, and nothing else ('the canary', the medium lane: `pnpm test:medium`). Why: a copy that reads every
  word under that root as clipped (jsdom's sizeless boxes) passes every state.

### Parameters

`readHostParams(source)` (`host-params.ts`): v5's viewer URL parameters by name (`apps/viewer/src/index.html`) into
`StructHostOptions` and `StructHostLoad`s; the app reads its query string with it (`url.ts`, through `queryParams`: as
v5's `getParam`, the raw value `decodeURIComponent`d, so a `+` stays a `+`, names in any case), the custom element its
attributes, so one name does the same in both. The first of a name given twice wins; a flag is on for `1`, `true`, `on`,
`yes`, and empty only as an attribute present (`<struct-viewer hide-controls>`; a URL's empty `?illumination=` is off,
v5's); a value it cannot read is left out and listed in `problems`, a name it does not know in `unknown` (each once).
The app writes both as one warning in the log (source `url`): never dropped silently (EC-244). The loads in F-URL-1's
order: the snapshot, the structure URL, MolViewSpec, the database ids (v5's order), any URL.

| Parameter (v5's)                                                                                       | Here                                                                                                                                                                                |
| ------------------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `snapshot-id`                                                                                          | `session.open { url: <state server>/get/<id> }` (v5's server)                                                                                                                       |
| `snapshot-url`, `snapshot-url-type`                                                                    | `session.open { url }`; the type is read from the bytes (accepted, a wrong value listed)                                                                                            |
| `structure-url`, `structure-url-format` (default `mmcif`), `structure-url-is-binary`                   | `data.load-url { url, format, binary }`                                                                                                                                             |
| `mvs-url`, `mvs-data`, `mvs-format`                                                                    | `data.load-mvs { url }` or `{ data }` (`.mvsx` base64 after `base64,`); both given: neither, said (EC-244)                                                                          |
| `pdb`, `pdb-ihm`, `pdb-dev` (v5's old name), `afdb`, `model-archive`                                   | `data.load-entry { source, ids }` (ids by comma or space; the plugin drops short ones, EC-53)                                                                                       |
| `emdb`                                                                                                 | `data.load-volume { source: 'pdb-emd-ds', id }`, on `emdb-provider`'s server                                                                                                        |
| `url`, `url-format`, `url-is-binary`                                                                   | `data.load-url`; no format: detected (v5 needed one)                                                                                                                                |
| `assembly`, `all-models` (the app's)                                                                   | modify the entry and URL loads (`assembly`, `hierarchy: 'all-models'`); alone, said                                                                                                 |
| `hide-controls`, `collapse-left-panel`                                                                 | `view.set-layout { panel: 'hidden' }`: every control (the rail, the panel, the compact bar; Show controls brings them back); `{ panel: 'collapsed' }` (the one panel is the rail's) |
| `show-toggle-fullscreen`                                                                               | accepted: the toolbar's Fullscreen is always there (`core.toolbar.fullscreen`)                                                                                                      |
| `pdb-provider`, `emdb-provider`, `map-provider`                                                        | `config.data.providers.pdb`; the EMDB load's `provider`; `config.volume.streaming.server` (v5's two servers)                                                                        |
| `pixel-scale`, `pick-scale`, `transparency`, `resolution-mode`                                         | the device settings for the visit (`config.settings.overrides.device`: over the kept ones, never kept)                                                                              |
| `graphics-backend` (the v6 viewers', not 5.x's), `prefer-webgl1` (5.x's: `webgl1`), `power-preference` | the device's backend and power preference (`webgl`: the canvas host's own)                                                                                                          |
| `allow-major-performance-caveat`                                                                       | the canvas host's; off by default as in v5 (a slow, software context refused)                                                                                                       |
| `illumination`                                                                                         | the look's illumination on in a new view (`config.canvas.lookDefaults`)                                                                                                             |
| `debug-mode`, `timing-mode`                                                                            | the core's debug and timing modes; the log's debug lines                                                                                                                            |
| `stats` (the app's)                                                                                    | the canvas's display of frame times and memory on, a device setting for the visit (for development)                                                                                 |
| `embedded`, `theme` (the app's)                                                                        | the embedded layout; the UI theme for this visit (the kept one untouched)                                                                                                           |
| `pick-padding`                                                                                         | **not applied**, said: the engine's `pickPadding` is a device prop with no device setting here (a setting to add)                                                                   |

## The app

`apps/struct-viewer`: `compose.ts` is the composition root (`appPluginSpec`: `DefaultStructPluginSpec()`; `appPorts`:
`domPorts()` and `persistKey: 'struct-viewer'`; `appViewerSpec`: the default viewer spec with the extensions' parts
(`appViewerParts`), embedded by `?embedded=1` only; `composeApp`: the URL's options over them, Hosts; `createViewer`:
the embedding call over the same composition, Hosts › Embedding), `url.ts` the URL (Hosts › Parameters: options, the
loads after ready in F-URL-1's order as origin `url`, what was not read one warning in the log), `index.ts` the page
(`window.molstar`), `single.ts` the single file (`molstar.single` in the manifest: `build/struct-viewer.js`, one ES
module with every lazy chunk inlined, no workers, wasm or fonts to fetch; a page imports it and calls
`composeApp(element, search)`; its smoke page `smoke/browser/struct/`, `node smoke/run.mjs struct`). The app holds no
feature: what it does, a host does with the same calls. Measured at its first build: the start (entry and its static
chunks) 4,376,997 B, 1,360,790 B gzipped; the viewer's own share 19.8 kB minified.
