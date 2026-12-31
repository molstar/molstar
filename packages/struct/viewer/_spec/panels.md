# Struct\* viewer: panels, hosts, the app

Part of the specification indexed in [README.md](README.md).

## State tree

The plugin's cells for those who need them (F-TREE-1), a toggle of Scene: a button at the end of its toolbar
(`list-tree`, pressed while on), and the tree in the place of Scene's rows and inspector, never beside them. Why (the
author): for those who need it, not a second place for everyone; two trees at once ask which one is the scene.

- **The mode** is the viewer's (`viewer.stateTree`, `SceneStateTree`), not Scene's view: a command turns it on while
  Scene is not mounted. Off at each start, never kept in a layout; kept while another tab shows. Scene's rows stay
  mounted meanwhile, hidden and paused (`activity`), so back their scroll and inspector are as they were. While it is on
  Scene's frame rows are not on screen (Trajectory: the chip shows).
- **The pick goes both ways**, a row picked from elsewhere is brought into view once, **Back** returns to Scene's own
  row: [scene.md](scene.md), Between the two trees.
- **The focus** stays on the button through a press (one toolbar, one button in it); taken from what gives way it goes
  to the button, or back to Scene's row.
- **Opened** by `view.state-tree { node? }` (`node` a ref or a selector of one, resolved as the state commands do: not
  found and ambiguous fail), `view.open { view: 'scene', section: 'state-tree', context: { node } }`, the command menu's
  State tree, Scene's "Open where it lives". Another section of Scene opened by a command shows the rows. Opening at a
  cell picks it, opens the folds above it and clears a filter that hides it.
- **Left out** by `overrides: { 'core.scene-toolbar.state-tree': null }` (Composition, Pieces), without `state.get`, or
  without Scene: no button, no command, nothing leads to it (`SceneStateTree.there`). The tab it was: its ids
  (`core.tab.state-tree`, `core.page.state-tree`) and its name lead to the section, an override that left the tab out
  leaves the button out (and says so, `struct.viewer.retired-part`), a kept layout shows Scene where it showed the tab
  (Layout). A host's order list that does not name the tab leaves nothing out.
- **What is kept**: its model lives while it shows, and after while a draft is not updated or something is being added;
  else only the pick and the filter. **Hidden (off, or under another tab) it does no work** (`setActive`): no node list,
  no cell read; a write only asks whether the cells of its drafts are still there (`stateTree.has`). A cell removed
  takes its draft with it, the last one the model. Why: a playing trajectory writes each frame, and a list of thousands
  of cells was made at each.
- **The button's mark**: a cell failed since the tree last showed; gone as it shows, or as those cells are mended or
  removed.
- A chunk (`StateTreeCode`), loaded as it first shows; one that fails says so with Retry (`LazyPart`).

It is split as Scene (ui's `ViewSplit`): the tree above, the picked cell below, the lower part's share kept
(`keptSplit`, the `layout` store's `splits.stateTree`). All state is `StateTreePageModel`'s (headless); every change a
command run as the person's.

- **The tree** (`@molstar/ui`'s `Tree`, virtual): `plugin.models.stateTree`'s nodes, a level a step (12 px), the kind's
  icon (a scene kind's, else the object's type class), the label, the object's description muted, no transformer id; a
  pending mark, a failed mark (its reason in its tooltip), the eye (`state.set-visibility`), "…". Hidden and ghost cells
  muted. **Folds** are the cells' `cell:collapsed` (`state.set-collapsed`, no step; saved with the session). Why: v5's
  folds were the cells', and a session keeps them.
- **Its tools**, in Scene's toolbar (`StateTreeTools`): the filter (a plain text over label, transformer and ref,
  ignoring case: the matches and the cells above them, shown open, the folds untouched; nothing matching says so with
  Clear), the failed count (shown while any failed; a press picks the next failed cell; its `data-state-tree-failed`
  draws it in the danger ink, as a failed row's mark: the page's rule, `Button` passing `data-*`). No Add under the root
  and no root row (the author: "the root will always get populated from Home"); an empty tree says "Nothing is loaded
  yet. Open an entry from Home." with Home.
- **"…"** (a row's, the column's, a right-click; read as it opens: `state.applicable`): v5's actions that apply (each
  `Name…`), Add (a submenu of every transformer that applies, by name), Retry when failed, Remove. Under a failed cell
  nothing can be added (greyed with why). Choosing an action or a transformer opens its form in the column
  (`state.read-params`, at its defaults): Apply (`state.run-action`) or Add (`state.apply`, the new cell picked),
  Cancel, greyed with why while it is applied. Why: v5's state actions stay usable here (the author: "details should be
  accessible"); a run of the engine's state is not cut short, so a Cancel then would close the form and add the cell.
- **The cell** (the part below): a pinned header (the kind's icon, the label, the kind in a word, the eye, "…"), the
  error with **Retry** (`state.update { ref, force: true }`, no step) when failed, Parameters (none, no section),
  Details (transformer, reference, tags, flags). **Parameters are a draft** (`CellDraft`, `state.read-params`): edits
  stay in the form; **Update** runs one `state.update` with the changed top-level params (one step); Reset loads the
  cell's values. A change of the cell from elsewhere (an undo, a command) loads into an unedited form; an edited one
  keeps the edit and says the cell changed elsewhere; while the focus is in the form a load waits until it leaves
  (EC-42). A draft left with edits is kept until its cell goes or it is reset, its row marked edited, and picked again
  it resumes (an unedited one goes); what is being added is kept the same way until Apply or Cancel (a pick leaves it;
  the same choice resumes it); the latest read wins. Why: an edit is never dropped silently. A refused Update keeps the
  draft, the reason in the status line (the plugin keeps the cell's values). A failed cell's Update is greyed with why.
  The form is `@molstar/ui`'s `ParamsForm` with an editor registry (`ParamsEditors`; a representation's choices by
  provider, as Scene's inspector).
- **A failed cell** stays only from outside a command (a session's, a run that completed): a command's failed apply or
  update is put back (plugin › Tools › State tree).

## Animation

What plays, in Scene's lower half: a button at the end of its toolbar (`clapperboard`, before the state tree's), and
Animation in the inspector's place, the rows above it (`views/animation/`). Why (the author): fewer icons on the rail;
an animation is set beside the scene it plays, and is no place of its own.

- **The mode** is the viewer's (`viewer.animation`, `SceneAnimation`), as the state tree's: off at each start, never
  kept in a layout. The inspector is hidden, not taken away (`lowerHalf`), so the button again, or Escape (before the
  tree's own unpick), gives back what it showed; the focus in Animation goes to the button. By touch it has a close.
- **A pick shows its inspector** and Animation goes: a row pressed (the picked one too), a row or a section a command
  names, a form opened in the state tree. What plays goes on: a pick is no Stop. A pick the state tree carries to Scene
  is none.
- **The state tree on**, the button is there still, and Animation is in the cell's place.
- **While something plays** the button has the shell's dot at its corner, clear of the icon, its name and tip say what
  ("Animation, playing: Camera spin"), and it opens at that one; Play and Stop are under the form's scroll, always in
  sight. What plays is read by `playing.ts`, apart from the panel's chunk (`AnimationCode`), which loads as it first
  shows.
- **Stop on the canvas** (`core.toolbar.stop`): while something plays, whatever panel is open, the toolbar's first
  button is "Stop: Camera spin"; the pill grows away from its corner, so no other button moves. Not for frames and a
  story's snapshots (`stoppable`): their own bar over the canvas has Pause. Left out by
  `overrides: { 'core.toolbar.stop': null }`. Why: with Scene closed nothing said that something plays, or stopped it.
- **Play**: the animation (a choice of what this plugin plays: Camera spin and Camera rock, v5's trackball animations
  with their own params, played as the device's `animate` setting, `settings.set`, no step; Model frames with v5's
  trajectory options (mode, direction, timing and its rate), `trajectory.set-options` then `trajectory.play`, with the
  trajectory feature; Snapshots, `snapshot.play`, with the snapshots feature), its params under it, Play and Stop (Stop
  stops everything that plays, the camera's, the frames and a wiggle alike, started here or elsewhere, and what Play is
  starting; Play stops the others first, but a wiggle); the footer says what plays. Every action a command run as the
  person's, each at work on its own (`starting`, `stopping`); a refused run is the status line's to say.
- **State animations** (v5's, `animation.play`, plugin › Canvas › Animation): Unwind assembly (the duration, Loop, the
  structure, of those there are now), Spin structure (the duration, Loop, the axis as a vector or a principal axis A, B
  or C, the origin as the structure's center or a point), Explode units (the duration) and Interpolate snapshots (the
  duration of each step); with the plugin's animation commands. One plays at a time, Stop stops them too.
- **Its model** (`AnimationModel`, DOM-free) lives with the viewer: what was set is there the next time.
- **There** with Scene and `trajectory.play` or `animation.play`, unless left out by
  `overrides: { 'core.scene-toolbar.animation': null }` (`SceneAnimation.there`). The tab it was, `core.tab.animation`
  and `animation`, is read as the state tree's: they lead to `view.open { view: 'scene', section: 'animation' }`, an
  override that left the tab out leaves the button out, a kept layout shows Scene.
- **A tab of an app's own**: a `rail-tab` part whose view is `AnimationView`, under an id of the app's
  (`my.tab.animation`: a kept layout drops the retired one); `view.open { view: 'animation' }` then opens it. An app
  without Scene has no button and gets Animation that way; the commands are there either way.
- **Wiggle** (v5's; `representation.wiggle`, plugin › Presets › Styles) plays here: its mode, its amplitude
  (Uncertainty), what moves (Of: everything, a structure, a component). It is kept with the scene, a step of its
  history, so it plays beside the others: a Play of another leaves it be, and only Stop ends it, all of it
  (`looks.wiggles`, `mode: clear`); one an undo or a session brings back is playing too. Why: in Styles nothing said it
  was on or how to end it (the author, 2026-12-26).

## Settings

`views/settings/`: the Settings foot tab (`core.tab.settings`), a chunk (`settings-tab.ts`); its model is DOM-free
(`settings-model.ts`, tested in Node). One tab for the canvas and the preferences (the author, 2026-11-30): two parts,
each headed with what it is (hidden, heading too, while the search finds nothing in it). **The canvas** first (Looks ›
Canvas settings), "Part of the scene: undone step by step, saved in snapshots and sessions"; then **the preferences**,
"Yours: kept between visits, never in a snapshot or a session" (without "kept between visits" where not all of it is).
Opened at `canvas` or a canvas section (`view.open { section }`, the toolbar's Canvas settings; `lookFocus`'s
`<section>|<words>` sets the search too), it scrolls to the canvas's part. `core.card.canvas` and `canvas` are retired
names for it (`RetiredParts`).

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
  `behavior.update` with the changed param), Reset (`behavior.reset`) while the person's layer changes it: what the page
  set up is no change, and Reset goes back to that. Only the generic commands.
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
  page's items: the app's theme is kept in the browser under its own key (read before the first paint), beside the
  plugin's stores.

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
  one entry with its count (the plugin's merge), an entry's action run as its command. An entry is read whole under the
  list (a press, Enter). The status line's message and a failure's Show open History with their entry read whole (Show
  at the problems: `LogProblems`, not kept); a task's pill opens it at the running tasks.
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
  keys are told apart, "on the canvas"; a chord id read back with ui's `parseChord`, keys §1, as the stage's canvas keys
  are), several keys per command with "or" between, conflicts first (and under them the shadows: a canvas key that a
  global command has too), naming the one that runs (plugin › Keys › Conflicts: the table's over a command's own over a
  default, then the order).
- **Change keys** (`pluginKeyEdits`): Change, Add (one more key), Clear, Reset, Give a key to…, Reset all; each one
  `behavior.update` of `core.behavior.keys`'s table as the person's (`remapUpdate`; Reset the entry as `undefined`, so
  the host's or the command's own shows again), so a remap is kept like any preference and the keymap follows. What a
  change said goes to the status line too; a chord the browser keeps is refused (ui's `ReservedChords`); clearing
  `help.show`'s key or giving `?` away says Help still opens from the command menu. Without the keys feature (the
  minimal spec) the edits are ui's keymap's person layer, for the visit.
- **The canvas's bindings, read and never written here**: the camera's gestures from the plugin's bindings of the
  engine's trackball (`config.camera.bindings`, `cameraBindings`: v5's "Moving in 3D"); what a click does by mode
  (`clickTable`, Interact and Select) from the active gesture behaviors' `explain` (plugin › Behaviors › Explained:
  `plugin.behaviors.explain`), never from the bindings' table alone: a host's replacement shows its own lines, a host's
  own gesture behavior its lines beside them, a tool's claim too; in one behavior the canvas's line over every surface's
  and a mode's over none (the bindings' order). None is remappable here: a click is a host's (the bindings' params), a
  camera gesture the engine's.
- **The search** (`keys.query`): one rule (ui's `searchTakes`, a form's search) over the keys (title, aliases, area,
  keys as shown), the Basics (title, sentence, words, keys), the tables and the camera's bindings; nothing taken: "No
  key or command matches." with Clear the search.

## Ports

`domPorts()`: the frame clock, the DOM's media port and `painted` (a press is answered before its work), as
`createStructPlugin`'s options; the app adds its storage and its key in it.

### Browser storage

`browserStorage({ name?, openTimeoutMs? })` is the plugin's storage port (plugin › Ports › Storage) in a browser: one
IndexedDB table of keys and JSON texts (what the in-memory storage keeps, so both read alike), opened at its first use.
Opt-in (`createStructPlugin`'s `storage`): `domPorts()` has none, so a host keeps nothing unless it says so.

- **IndexedDB for every key.** Why: saved sessions and presets do not fit `localStorage`; the settings are read before
  the viewer is made, so nothing needs a synchronous read (the theme before the first paint is the app's own key).
- **A database that does not open in `openTimeoutMs` (3 s) is unavailable**, as a blocked one is: the stores go on in
  memory. Why: the plugin's start waits for its settings, and some browsers never answer.
- **Other tabs** hear of a write by a `BroadcastChannel` of the database's name. An open connection lets go when another
  tab deletes or upgrades the database, and opens again at its next use.
- **`onLeave`** is the page hidden or going (`visibilitychange`, `pagehide`), its transactions told to commit. Why: a
  setting changed and the page reloaded within the stores' debounce was lost.

### Canvas host

`domCanvasHost(container)` (`dom-canvas-host.ts`): what `plugin.attachCanvas` takes on a page; the viewer gives it the
stage's `[data-struct-canvas]` (`StructViewerOptions.canvasHost`), at creation, before a host loads (plugin › Lifetime
allows either; at creation the first load draws with no attach after it). `create` puts a canvas filling the container,
makes the graphics context on the first that can of the composition's backends (`create`'s `backends`, plugin › Canvas ›
Backends; both, lazy, where it is given none), the device's choice first (the images a background names are read by
`create`'s `assets`, the plugin's, which judges each: plugin › Security › The canvas's images), then `Canvas3D`. **What
it draws is the viewer spec's** (`StructViewerSpec.canvas`: `effects`, `passes`, the one place a host says it): the
viewer gives them to the canvas host at attach with the device's backend and power preference
(`DomCanvasOptions.effects`, `passes`: their carrier); where the spec leaves one out, the engine's (`create`'s `effects`
and `passes`: the composition's parts, plugin › Canvas › Parts), and with neither none: the host names no part's code.
Settings hides the rows of what the canvas lacks (Looks › Canvas settings, What the canvas draws). Why: the composition
of the plugin says what is in the start, so a host that brought its own would carry what the composition left out. **Its
code is asked for as creation starts**: a canvas host may have a `request` (`CanvasHostMaker`; `domCanvasHost.request`
and `hostCanvasHost`'s, with the options' backend), called with the composition's backends and the device's options, so
the backend is on its way while the page is made (plugin › Canvas › Backends). Not at a page that has its canvas
already, nor without the canvas feature. **Creation does not wait for the canvas** (plugin › Lifetime, The canvas's
making): the viewer is there and usable while it is made; a press that needs it shows its working look until it is there
(plugin › Commands › Runner). Why: the page is ready long before a graphics device is on a slow machine. **Not made**
(no graphics): the stage says why with Retry (`canvas-message.tsx`, `ViewError`; `view.retry-canvas`), the Log has it,
and the rest works headless. Why on the stage, not the status line: the next message would replace it, and the empty
canvas is where the person looks. A maker that throws (a host's mistake) still fails creation. Tested with a stand-in
canvas composed as asked (`dom-canvas-host.test.ts`): the plugin's, the host's own, a spec's without occlusion (no
Occlusion row), a look's occlusion and outline listed and reaching the canvas; it resizes with the container (a
`ResizeObserver`) and with the device pixel ratio (a media query on the current ratio, made again at each change). **A
resize is sized and drawn in the observer's callback** (`handleResize`, then a `tick`: the callback runs after layout
and before paint), and a size the canvas has (the container's fractional box in device pixels: ratio and pixel scale in)
sets nothing, and a hidden container (0 × 0) keeps the last size: sizing a canvas clears it, so a draw a frame later
(`requestResize`) showed a blank frame at each step of a drag, the panels' blink. **The first size draws nothing**, and
the canvas feature holds the frames (`Canvas3D.holdFrames`) until the look, the device's settings and the background are
written: the engine's defaults (black, axes and a scale) showed for a moment. The sequence band's canvas (Seq*'s
surface) does the same on its own. **A container with no position** (`static`) gets `position: relative` while the last
canvas in it is there, else the canvas lies at the page's corner; **one with no width or height** is said in the
console, naming the element the page gave (the viewer's host element for its stage) and the CSS, and draws once it has a
size; one hidden or not in the page is not said. A create that fails half way disposes what it made (the context, the
canvas) before it rejects; `dispose` (the plugin's detach) disconnects the observer, removes the listener, disposes
`Canvas3D` and the context and removes the canvas. Why in the viewer: it is the page's, and `@molstar/graphics` is the
viewer's only for it (Names). **XR** is the viewer's too (plugin › Canvas › Look and device): the viewer wraps the host
it is given (`withXr`) and follows the engine's XR of the canvas it made (`XrPort`, `viewer.xr`: `supported`,
`presenting`, `set`), let go when the canvas goes; `view.xr` enters and leaves (refused, with why, where the browser
offers no session).

## Themes

- **The UI theme** (F-THEME-1): `@molstar/ui`'s themes, their list and names its own (ui styles §1.1), on the root's
  `data-msui-theme`; the spec's until the person picks one (the rail's Theme menu, the part `core.rail.theme`;
  `view.next-theme`), then kept in the `layout` store (`theme`). A page's `setTheme` is the host's layer: over what the
  person picked until then, under their next pick, never kept. Its light or dark (blue and contrast dark, auto the
  platform's) is the plugin's `models.settings.uiTheme`: the canvas's background follows it while
  `look.behavior.background-follows-ui` is on (`StructViewerSpec.backgroundFollowsTheme`, default on: the viewer sets
  the host's layer as its spec says, so the person's switch in Settings wins), never over one the person set; white and
  black, or the spec's `background`: an opaque color, or one for the light themes and one for the dark (it follows then,
  whatever `backgroundFollowsTheme`), one of the page's own followed (The page's colors); what is no opaque color is
  refused by name, never black. It is the shown background, so the look and what is saved keep their own; the chrome
  over the canvas follows the canvas's own color (F-SHELL-14), in high contrast where the UI is and the canvas is dark.
- **The page's colors** (`page-background.ts`): a color our parser cannot read alone is the page's, whatever it is
  written as (`var(--…)`, `currentcolor`, `light-dark()`, a system color, `oklch()`): the browser resolves it on the
  element. It is read again after any change it could come from, guessing nothing of which: an attribute, any, of the
  element or of one around it, out through slots and shadow roots; the element moved; a transition ended there; the
  system's scheme, contrast or forced colors. At most once a frame; one that reads the same tells nothing, one that is
  no color any more leaves the last. A style sheet added, edited or swapped is not seen: `setTheme` reads it again (the
  canvas alone: `readBackground()`). On an element not in the page yet nothing resolves: white and black until its first
  box, and what is no color then is said (the Log; the canvas alone, the console). Why: following by the names a color
  mentions missed `[data-page='dark'] { --page: … }`, the most common switch.
- **The kept theme** (the app's page): the browser keeps the theme in `localStorage` under the app's `ThemeStorageKey`
  (`@molstar/ui`'s `themeStore`: the spec's default when the storage is unavailable). The app starts with it as the
  person's pick (`layout.theme`, set before the viewer is made, not the spec's) and keeps each pick (`follow` over
  `pickedTheme`: none picked writes nothing); it tells the viewer what it keeps (`kept`: "Theme · Dark" in Storage),
  whose Forget clears the key and the pick, so the spec's theme shows and stays (the next visit's too); its `index.html`
  reads the same key in a tiny inline script before the first paint and sets `data-msui-theme` and the theme's
  background on the page's root, so a dark theme never flashes white (the viewer's root sets the same attribute from the
  same value, never another). The app keeps `<html>` in step with each change (what body-mounted menus read) and stops
  with the viewer; an embedded viewer neither reads nor writes the key. Why: the plugin's stores are memory in the app
  (no browser storage port), and the first paint cannot wait for the app.
- **The splash** (the app's page): `index.html` draws the favicon's star (its outline, the logo's colors around it; the
  light or dark set by `data-msui-theme`, else the system's) on the theme's background over `#app` before any script.
  Its inline script fades it out and removes it once the app sends `struct-viewer:ready` on the document (`index.ts`,
  the viewer in the page, its canvas still being made; also when it could not be made) or a script fails: after two
  frames (the viewer's first paint under it); no fade with reduced motion, or before the star shows (300 ms: a quick
  start shows only the background). The page needs nothing of the app for it. Why: the blank page showed a half-made
  frame (a dot at the top left) while the app composed. No least time: it would hide a usable page.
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

`_lint/visual-language.mjs` over the viewer's `src`, the Storybook's built-viewer stories (`_stories/viewer/`) and
Seq\*'s packages (its stories left out; tests left out; comments not read): no `<input>`, `<select>`, `<textarea>`,
`<button>` in JSX nor made by `document.createElement`; no inline style setting `border*`, `background*`, `box-shadow`,
`outline*`, `padding*`, `margin*`, `font*`, `color`, in any form (a string or a template over lines, `style={{ … }}`,
`el.style.*`, `cssText`, `setProperty`); no `--msui-accent`; no hex, `rgb()` or `hsl()` in an inline style. A line opts
out with `// visual-language-ignore: <why>` on the line before (a data color). Over every package and app: no `var()` of
a `--msui-*` token that nothing sets (with a fallback too, but in `@molstar/ui`, where it is a knob a host may set).
Why: a misspelt token draws nothing, or its fallback in every theme, and no test sees it. What Seq\* still breaches is
counted by file and rule in `visual-language-breaches.json`, a bound both ways. Run by a quick test and by `pnpm lint`.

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
- **L4 text**: a control's own label never cut; variable text cut (ui styles §10) with its whole text in its tooltip; a
  label (40 characters at most, a row's or a form's) never cut to under half its text in a row 240 px wide or more (its
  place is the wrong one; a description shrinks first, a narrow row may cut a name); no text past its box. A well's
  header (`Expandable`, `fixedTitle`): the title at the start, its description muted at the end against the chevron,
  never under it, gone before the title is cut, whole in its tooltip (ui styles §5, §10).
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

**The examples** (`examples/struct-*`), a project a way to embed: its `src/` is what its Storybook story (`Embedding`)
runs and the docs site's page quotes (`v6/viewers/embedding-struct`), so the three cannot drift apart. Each imports
named entries only, sits in a page with a look of its own, and has a test on that page.

### Embedding

- **`createStructViewerHost(target, init)`** (v5's `Viewer.create(elementOrId, options)`; the app's `createViewer`, the
  same over its composition): `target` an element or its id (none: it rejects before anything is made); the plugin made
  from `init.pluginSpec` (default `DefaultStructPluginSpec()`, loaded only where none is given) with the options'
  configuration over it, on `init.ports` (default `domPorts()`, no `persistKey`: a host keeps nothing unless it says so,
  and several share a page); the viewer from `init.viewerSpec` with the options' layout over it; the canvas
  `domCanvasHost` with the options' backend and caveat; then `applyHostOptions`; then `init.loads`, in order, as `host`
  (`loaded`). It returns
  `{ plugin, viewer, options, loaded, load(...loads), loadAs(origin, ...loads), show(view), shown, setPanel({ panel, width }), setTheme(theme), dispose }`
  (`load` as `host`, the host's code; `loadAs('url', …)` for what markup or a link names). `init.loadsLater` says that
  the page loads after creation (the start: frame.md › The start). Each method rejects on what is none of its arguments
  (Composition, What an app passes) and once disposed (`struct.viewer.disposed`); a load that fails is a result. A
  creation that fails disposes what it made before it rejects.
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
  `config.canvas.lookDefaults` (`illumination`, over the spec's own), `config.settings.overrides`' `layout.theme`
  (`theme`: over the spec's, which shows again once the page takes its own back) and `device` (`pixelScale`,
  `pickScale`, `pickPadding`, `transparency`, `resolutionMode`, `graphicsBackend`, `powerPreference`, `stats`, the
  canvas's display of frame times and memory for development: a host's values for the run, over the person's kept
  values, never kept, plugin › Configuration), `config.reporting.log.debug` (`debug`); `hostViewerSpec` the layout
  (`embedded`), `splash`, `background` (v5's `viewportBackgroundColor`); `hostCanvasHost` v5's `webgl` backend and
  `allowMajorPerformanceCaveat`; `applyHostOptions` `view.set-layout { panel, controls }` (v5's `layoutShowControls`,
  `collapseLeftPanel`, `layoutControlsDisplay`; controls never under `embedded`), `view.expand` (`layoutIsExpanded`),
  the core's debug and timing modes (`holdDebugModes`: the process's, every viewer's on the page, never one's; held
  while a host that set them lives, put back as they were after the last one's disposal). Why the device as the run's
  overrides: a link's pixel scale is the page's for this visit (v5's: applied, never kept); it wins over a kept value
  and is never written into the person's preferences; what the person sets in the run wins over it.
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

### The canvas alone

`createStructCanvas(target, { loads?, onClick?, background?, tooltip?, keys?, name?, scroll?, spec?, canvasHost? })`
(`canvas.ts`, its own entry `@molstar/struct-viewer/canvas`): a structure in an element with one call and no viewer.

- It makes the plugin (`spec`, default `MinimalStructPluginSpec()` and `Hover`) on `domPorts()`, asks for its canvas
  (`domCanvasHost`: Ports › Canvas host, its position and size) and runs `loads` in order as `host`: `url` and `entry`,
  what the minimal spec reads; anything else is `plugin.api`'s. It resolves with
  `{ plugin, loaded, readBackground, dispose }`, the plugin usable and the canvas on its way. `onClick` is
  `plugin.on('click', …)`.
- **Its background is the page's** (`page-background.ts`): the backgrounds of the element and those around it, each over
  the next out to an opaque one, read once as it is made; where the page paints none, the system's `Canvas` (dark in a
  dark `color-scheme`). `background` wins: a color (the page's own `var(--…)` followed, as the viewer's: Themes, The
  page's colors), or `transparent` (the look's, with no checkers). It is the shown background (plugin › Canvas › Look
  and device), so the look and what is saved keep their own; it shows while the look's background is the one the view
  started with, so a session's, a MolViewSpec's or a run's own shows instead. The canvas's scale and axes are read on it
  (plugin › Canvas › The helper's inks). Why: a picture in a page is part of it; the engine's black is not.
- **Tooltip** (`canvas-tooltip.ts`; on where the plugin has `Hover`): what is under the pointer, beside it. `true` is
  Mol\*'s lines, a document's own tooltips before the entry's name; `false` none; a function of
  `{ at, component, label }` the page's: a text (a line each, the first the title), an element of its own, or nothing. A
  text is never markup, a line of Mol\*'s keeps its inline tags alone. What a page's function throws goes to its console
  (`reportError`) and shows nothing. Not for a finger, nor in a press. It is a popover in the canvas's element, so a
  small picture never cuts it; its look is a sheet of no weight (`:where`), so the page's CSS on
  `[data-molstar-tooltip]` and its `[data-line]` wins. Its rules stand in a layer as well: `@molstar/ui`'s reset
  (`revert-layer`) left the text black on dark in a page of that UI. Why on: a highlight with no word of what it is
  reads as a fault. Why `Hover` by its own entry (`/features/hover`): `/default` puts 100 kB more in the start.
- **`keys`** (off): the canvas a stop of Tab with a name (`name`), its keys as a scene's in a page (Scrolling and keys;
  `page-keys.ts`). What it takes is `defaultPrevented`, so a page's own arrows leave it. Why off: a page has its own
  keys.
- **`scroll: 'page'`** (default `picture`): the wheel and a finger are the page's until a press in the picture, as a
  mounted scene has it (Scrolling and keys; `mount-input.ts`). `<mvs-story>` asks for it.
- **Said**: a canvas that cannot be made in its place, plain text with Retry (`data-canvas-failed`, the page's font); a
  load that failed in the console and in `loaded`, never a rejection. Why the console: there is no status line.
- **`dispose`** (twice is once): the canvas, one still being made too, then the plugin; the element is as it was.
- **No viewer UI in it**: the loads are `host-loads.ts`, apart from `host.ts`, which imports the viewer. Its start is
  bounded (`packages/struct/_measure/sizes.mjs`, `viewer-canvas.ts`: 1,221 kB gzipped, 1,197.3 measured). Why: the root
  entry costs 200 kB more.

### A story in a page

A page that tells a story itself composes parts, with no viewer: the canvas alone (its `spec` the scene's with
`MvsFeatures` and `Audio` of `@molstar/struct-plugin/features/audio`: `/default` puts 80 kB more in the start), the text
with `createMarkdownHost` (selection.md › Markdown), and `@molstar/struct-viewer/story` (`story.ts`): `StoryPlaybackBar`
(`wrap`, `size`: ui playback §4), `storyPlayback` (its models, for a control of the page's), `NarrationBar`,
`followReducedMotion`.

- **`NarrationBar`**: ui's `PlaybackBar` with no steps and the sound as its clip (play or pause, a scrubber that seeks,
  the time), "Loading…" and "Could not play" in words, Close; shown while a sound is open. The Story card keeps its own
  row (selection.md › Story): a card names the file, a page's story is one voice.
- **Why an entry**: the root one brings the viewer, 245 kB more. Bounded: `_measure/viewer-story.ts`.

### A scene in a page

`mount(element, scene | scene[], options?)` (`mount.ts`, its own entry `@molstar/struct-viewer/mount`): a scene said
whole, in an element of a page, over the canvas alone. The scene is MolViewSpec: `createMVSBuilder()`'s (exported beside
it), its JSON, an address ending in `.mvsj` or `.mvsx`, or `mvs({ url })`, `mvs({ data })` where the ending does not say
it.

- **At once a `View`**: `ready`, `update`, `on`, `describe`, `residues`, `atoms`, `plugin`, `dispose`. `ready` and
  `update` give `{ ok, issues }` and never reject for what a scene, a file or a device does; what is written wrong (no
  such element, a thing that is no scene, an unknown option, a second mount in one element) throws at the call with what
  to write. Why: the first is the visitor's page going on, the second its author's to fix.
- **Options by their place alone**, never told by their shape; a scene or a list in their place throws with the list
  form. Why: a stranger's list that ends in `{ "readAs": "host" }` would raise what every scene of it reads. MolViewSpec
  is one scene (a list of one is it); a list is for a flavor whose scene is several values.
- **`update(scene | scene[], options?)`** is the whole scene again (plugin › Loading › A scene in a page). Of several
  the last wins, the others answer `overtaken`. One made with no scene waits for it.
- **`ready`** comes after the first frame that shows the scene (3 s at most; at once where no frame is drawn: hidden, no
  size, no canvas). Why: a page that takes its poster away at `ready` showed 0.7 s of nothing.
- **`on('click' | 'hover', fn)`**: `{ at, component, label, surface, modifiers }`, the place in the author's numbers and
  in MolViewSpec's names (plugin › Targets › Places); a click on nothing and a hover's end have `at` and `component`
  undefined, and are never `null` (why: `({ at }) =>` is what everyone writes, and it must not throw at the first click
  beside the molecule); of a volume or a label, which have no place, a click is not told. While the page has a click
  handler, Mol\*'s own acts on a click (focus and its end, add to the selection) are off, the double click stays. Why:
  two answers to one click; taking the binding is what a page would have to find out.
- **Rights** (`readAs`): the document's addresses are a file's by default, the page's own folder and public `https:`;
  `readAs: 'host'` says the page wrote it, of every scene of the view; `update(scene, { readAs: 'file' })` is for one
  that is not the page's own: of that one, less only (`struct.mount.reads-widened`), and it is not handed what the
  page's own read (plugin › Loading › A document of an app, Whose reads). The issue of a refused one names it. A
  background already drawn stays when a narrower scene names the same: nothing is read or handed over. `origin: 'url'`:
  the scene's address came with the page's (a visitor's link).
- **Scrolling and keys** (`mount-input.ts`): the wheel and one finger over the picture scroll the page until the person
  presses in it (a tap is a press); then they are the picture's, until the mouse leaves it (a drag out ends where it is
  let go) or a press elsewhere. A wheel's run (events less than 150 ms apart) stays whose it was as it began: a page
  still gliding is not caught by a press. Two fingers, and the wheel with ⌘ or Ctrl, are always the picture's.
  `scroll: 'picture'` leaves all of it to the picture. What is the page's is stopped before the canvas, which is not
  changed. Why: a picture in an article must not hold who reads past it. The canvas takes the focus: arrows turn, `+`
  and `-` zoom, `0` and Home show all; what is pressed before a move is drawn is added to the next, for the camera reads
  as before until its frame. A page's `prefers-reduced-motion` makes camera moves cuts.
- **Background**: `background`, else the page's color behind the element; either followed as the page changes it (a dark
  theme), as the canvas alone does.
- **The element**: `null` (not there yet), a React ref, and one with no room for a canvas (`<canvas>`, `<img>`, …) are
  refused, each with what to give. One that gives no height gets 320 px, taken back at the end: judged as if it were
  empty (`contain: size`), for its text, border or padding make a strip. One hidden, or not in the page yet, is judged
  as it comes; one still without a size is the canvas's one line; one with a box and no width is an issue
  (`struct.view.nothing-drawn`): no height given would mend it. What stands in for the picture lies over the canvas.
  `role="img"` and `name` on the canvas (a blank one is none). "Loading…" in the middle after 300 ms, once for all
  updates that wait. The first picture is seen whole: the canvas is transparent until the scene is shown and drawn, then
  fades in (200 ms; at once with reduced motion) as the line ends; one whose scene does not end within 3 s of its first
  structure is seen as far as it is. So a page needs no loading words of its own. While nothing at all is shown, what
  failed stands in it with Retry; with something shown it is the page's to say.
- **What is printed**: nothing, but one line at the first problem, once a page (a mark on `globalThis`, so for two
  copies too), which says how to see more; a hint (`isHint`: the scene is as said) has one of its own, and never takes
  the problem's. `guide: true` prints each problem, once each; `guide: false` none, nor a visitor's address. Why: a
  finished page's console is not Mol\*'s, and an agent that wrote it needs the first word.
- **`describe()`** is a chunk of its own (`mount-describe.ts`): what is shown, hidden, failed, a line each, in the
  document's order whatever the way there (what others added after) (what waits under something failed is failed once
  the load ended), what the scene's flavor says of a structure, whether a person moved it since, what is hidden inside
  it by name, and the problems; also `element.molstar.describe()`, for who looks at the page from outside.
- **`tooltip`** is the canvas's (above); what the scene itself says of it (`SceneHost.tooltip`, a part) is over the
  mount's option, and gives way to it again when it is no longer said.
- **`residues(where?)`, `atoms(where?)`**: what is loaded as plain rows (plugin › Targets › Rows), for a page's own
  table or plot; a chunk of their own (`mount-rows.ts`). They wait for the updates before them; nothing shown or
  disposed, none. A `where` that is not read rejects with what to write, one that is nowhere is no rows. Why:
  `view.plugin` gives the engine's objects, which take `@molstar/model` to read.
- **`describe({ can })`** is what there is (plugin › Reporting › Describing), with what the view's specs say a scene is
  written with (`SceneSpec.areas`) first, and before a scene that alone: the plugin is not made to be asked. While a
  scene is on its way it waits for the plugin, at most 5 s (a feature given as a promise may never come).
- **`element.molstar`** is `{ version, describe, app }` on what `mount`, `mountSequence`, `createStructCanvas` and
  `createStructViewerHost` were given (seq-viewer › Describing, `markElement`), taken away as it is disposed.
- **Its words are for who sees no picture** (`@molstar/struct-plugin/extension`, `load/scene-words.ts`): never an index
  or a ref, the residues as a paper has them, chain first, by the person's numbering. A measurement is its value as
  drawn and its ends: `distance 2.6 Å: A TYR 134 OH to A REA 200 O1`, `angle 98° at …: from … to …`,
  `dihedral −63° about … to …: from … to …`; the Measure tools' and a document's alike. What else a document draws is
  said by what it is and where (`text "Here" at …`, `line: … to …`, `box at …`), a node of it once, not by its mesh and
  its texts, with which of them is hidden where not all are (`(its text hidden)`); an end with no atoms is `not drawn`.
  What stands at a measurement in place of its value follows it (`; written there: "bond"`), and where `instances` draw
  a node (`; drawn 2 times: there, moved by [10, 0, 0]`). Ends are told apart: `of 1CRN (2)` where there are several
  structures, numbered as the Scene tree does, `(alternate B)` for an alternative position. An end in another structure
  is read where that is now, as the picture has it (mvs runtime › load.md §6). A component's `label` is a text at its
  atoms. A component whose name is not a kind's says what it holds, up to six residues by name
  (`3 residues: A ARG 111, …`), more as ranges and a count, whatever language selected them; a name that is only a count
  of criteria is left out. An empty one is left out, but one the page asked for by a kind:
  `component: Ligand: none here`. One that is empty because its contents are hidden is `component: Water (hidden)`,
  whoever made it. A volume says its level (`Isosurface at 1.5 σ`). Why: a look makes a Ligand for every structure, and
  read as said it was there; water hidden read as absent. With no opacity: `(fully transparent)`. Of each kind of drawn
  thing, and of each kind under a structure, 12 lines, then `and 46 more: 28 texts, 18 distances`. What is selected is a
  line of its own. Why: `shape: Mesh` told an agent that something was drawn, never what was measured or whether it was
  the right atoms.
- **No name makes a line of its own** (`security/text.ts`): every name out of a file, a document or a person goes
  through `nameInWords` (one line, nothing unseen in it, 40 characters, 80 for a label, in quotes where it is more than
  a word, no word at all or one of the program's own: `(hidden)`, `none`), every text, problem and flavor's line through
  `oneLine`; a problem's addresses are redacted. Why: a chain named `X⏎problem: …` read as the program's word.
- **One plugin**: made a microtask after the first scene, so a mount disposed at once (React's strict mode) makes none.
  `dispose` leaves the element as it was; twice is once.
- **A person's undo takes back theirs, never the page's**: what the page says is no step (plugin › History, Outside it),
  so with nothing of theirs there is "Nothing to undo". An undo and a redo bring back the picture of their time, so the
  scene the page last said is written over it (`#goBack`, once they are through; the camera stays). Redo stands through
  it, and through later updates.
- **`createMount(specs, flavor)`** makes another `mount`: other scene specs, extensions, `features` (whose commands
  `view.plugin` and a part of one's own then have), `config`. Its type is of the specs' own scenes (`SceneOf`). Features
  and extensions are given as they are had: lists in lists, ones still to come (awaited before the plugin is made). What
  has no `id` (a name, a whole module, a function not called) is refused with the line, at the call, or by `ready` where
  it was still to come: a list that adds nothing and says ok is the worst answer.
- **The canvas's parts**: those that smooth the edges from the start, each other when a scene draws with it (plugin ›
  Canvas › Parts).
- Its start is bounded (`_measure/sizes.mjs`, `viewer-mount.ts`: 1,303 kB gzipped, 1,277.3 measured, 80 over the canvas
  alone, 25 of it the builder); MolViewSpec's runtime loads with the first scene.

### Panels alone

A panel of the viewer in an element of the page's own, with no viewer (`ui.tsx`, `@molstar/struct-viewer/ui`): beside
`createStructCanvas`, or beside a canvas of the page's.

```ts
const { plugin } = await createStructCanvas('canvas', { loads });
const ui = createStructUi(plugin, { export: { frame: { maxWaitMs: 500 } } });
const panel = ui.mount('core.tab.export', 'picture'); // later: panel.show({ section: 'camera' }), panel.dispose()
mountSequenceBand(plugin, document.getElementById('sequence')!);
mountCanvasMenus(plugin, document.getElementById('canvas')!); // a right click, a press held (viewer › Selection › Menus)
```

- **Takes** a plugin and the part of the viewer's spec that is a panel's: `add` (the panels' places: `export-section`,
  `export-output`, `selection-section`, `inspector-section`, `scene-row-part`, `scene-other-row`, `node-menu`,
  `editor`), `overrides` (those, the panels' own sections and pieces), `extensions` (their parts of them; their other
  parts are left, as the same extension serves a viewer), `export`, `selection`, `busy`, `theme`; `keys` and `open`. The
  types of all of these, and of `mount`'s id, are read from the records, so what would be refused does not compile.
  Checked as the viewer's is; a field of the stage or the layout, a part of another place, an unknown id are refused by
  name. `settings` and `markdown` come with the panels that read them. **Gives**
  `{ plugin, mount(id, target), status, question, setTheme, dispose }` at once: a panel's code loads at its first mount
  and the panel says so. `target` is an element or its id, as the viewer's.
- **A record** (`panels/`, a file each, `PanelRecord`): what a panel is to whatever it is in: its label, icon and view;
  whether it fills or is scrolled, is a landmark, is a half of another; the places whose parts it draws, its pieces and
  its sections by name; the viewer's own parts of those places that have no view (`parts`: the Unit cell row); the
  plugin's features it needs, the spec's fields it reads, the models it keeps in `shared`. The viewer's tab and a page's
  panel are made from the same one (Scene, Selection, Export; the page's list is `Mountable` in `ui.tsx`, the one line
  that changes when a panel can be mounted). Its view takes a `PanelContext`. **One resolver** too (`composePlaces`,
  given a page's records): overrides, `add` with its neighbors, extensions and refusals are the viewer's code, for any
  panel of the page's, mounted yet or not (components of a page mount in any order). It imports no view and no default
  spec (`panels.test.tsx` follows the entry's imports). A panel whose feature is not composed is refused with the
  feature, its import and the line that adds it (`struct.viewer.not-composed`). Why: two hosts of one panel drift apart.
- **What mounts**: `core.tab.scene`, `core.scene.inspector` (Scene in two), `core.tab.export`, `core.tab.selection`,
  `core.selection.field`, `core.selection.mode`, `core.frame.selection-bar` (Selection › In a page) and
  `core.frame.status`; another id is refused (`struct.viewer.unknown-part`). The entry has no shell, no stage and no
  list of the viewer's parts (bounded, `_measure/sizes.mjs`, `viewer-ui.ts`: 88 kB gzipped over the canvas alone).
- **One plugin, one `ui`.** The panels, the canvas and the band share the plugin and so agree; what is the UI's (which
  sections are open, the message shown) is the `ui`'s, shared by its panels. A second `ui`, or a viewer, on that plugin
  is refused (`struct.viewer.plugin-taken`), the message saying what to do: **`structUiOf(plugin)`** gives the one there
  is. Why: components of an app that know only the plugin each mount a panel with
  `structUiOf(plugin) ?? createStructUi(plugin)`, and none has to pass it on. The plugin stays the page's. A part is
  mounted once at a time (`struct.viewer.part-mounted`).
- **What a section needs is its type** (`StructPanelContext`, whose `viewer` is a `StructUiHost`: `plugin`, `run`,
  `load`, `status`, `theme`); a viewer's views get more (`StructViewContext`: `badge`, `controls`, `xr`). A part of a
  panel's (`export-section`, `export-output`, `selection-section`, `inspector-section`, `scene-row-part`,
  `scene-other-row`) takes a view of the first only, checked by the compiler. Why: an extension's section works in a
  viewer and in a panel alone with no check at run time.
- **`show`** answers as a run does: a section the panel has not, by name with the nearest (`not-found`), a disposed
  panel (`blocked`). A section is there only with what it runs (Geometry with an `export.geometry`; Selection's Measure,
  Move, Clipping and Superpose each with its feature), in a viewer too. The names a view and a section had
  (`retired.ts`) are read in one place, for a viewer, a page and `view.open`.
- **Answers.** The line and `ui.status` say the end of a press, wherever it was made (a panel, the canvas, the band),
  and what the plugin did itself and failed; never what a run composed, never what the page ran, which answers the page
  (plugin › Commands › Runner, Who is told). `ui.status` (`StructUiAnswer`: `text`, `kind`, `origin`, `command`, a
  failure's `code`) keeps no result: an export's holds its bytes. The line is where `core.frame.status` is mounted, else
  at the foot of the panel pressed last.
- **A file's question** (`unknownHosts: 'ask'`) shows where the line is, brought into the window, and only where that is
  on the screen (`onScreen`: a closed tab's is not). `ui.question` is the same as a state, with `allow` and `cancel`: a
  page that follows it asks it, and the panels do not; one that stops while a file waits leaves it to them. With nobody
  to ask, the answer is no at once (plugin › Security › Files). What draws it is a chunk loaded with the first question;
  one that cannot load is nobody to ask.
- **Keys** (default on; `keys: false` for a page with an undo of its own): undo, redo and Escape on its rungs, from
  inside a panel only, as from the band (`own-keys.ts`); never one typed in a field, never a listener on the page, and a
  key the plugin has no use for is not taken. With Focus or Keys not composed Escape still clears the selection.
  **Focus** is never moved by a mount.
- **Undo** ends at what the page made (`page-history.ts`; from `createStructUi` on): its loads and what its code ran
  before the person's first step are no steps, one that failed still taken back; after that step the page's own are
  undone as any. A run the page makes for a press of its own says so (`origin: 'person'`). Why: ⌘Z in a panel took the
  page's structure away. In the viewer a structure loaded is a step whoever loaded it: its person opens and closes them.
- **For a finger** (`pointer: coarse`, followed) a panel is `compact`, its rows and buttons 40 px high, a field's text
  16 px (a phone zooms the page to a smaller one).
- **Look.** Each element gets one root, its styles adopted where it is connected, shadow roots too. The root has no
  background, border or title: those are the page's; the panel's name is its label for a reader. **The page behind**:
  with no `theme`, a panel is light or dark by the color painted behind its element, and `--msui-bg` is that color, both
  followed as the canvas's background is (`followBehind`). An image or a gradient is no color: a page with one says
  `theme`. `theme` and `setTheme` win and end with their `ui` (never the plugin's setting); the page's own `--msui-*` on
  the root win over either. Why: the system's dark on a white page is a block, and the theme's paper on white is a
  stain. It is as wide as the element and as tall as its content, or scrolls inside the element's height, the line
  staying at the foot. An element with only a `max-height` bounds it too where the panel is alone in a plain block: a
  sheet of no specificity makes that a flex column (a percentage of a `max-height` is none); with other content in it,
  the page does. `--msui-inset` is where its text starts.
- **What leads elsewhere.** `createStructUi` returns with `view.open`, `view.show-section` and `view.export` there
  (`ui-commands.ts`; `addCommands`, no extension loaded), gone as the `ui` is: a mounted panel is shown at its section,
  the rest goes to the spec's `open?(view, { section, context })`, `view` a part's id. Without `open`, `offers` is no
  and the control is not drawn. A control asks `offers`, never whether the command is there. `view.state-tree` is
  Scene's. A page that has a `view.open` keeps its own.
- **The command menu** at a group or at one command (`view.open-commands { group?, command?, values? }`: Preset, Styles,
  a density to load, an extension's form) opens under the control pressed, in its panel's look (`page-menu.tsx`, a chunk
  at the first press); that control again, a press outside, Escape and the panel's end close it. `offers` says whether
  the plugin has such commands, so a button with none is not drawn. The list of all of them, and a key for it, are the
  page's. Why: a panel's button works alone, and a page keeps ⌘K.
- **What panels share** (a picked row, a view's model) is the host's, by id (`viewer.shared.of(id, make)`,
  `shared-models.ts`), never a view's: a panel mounted again finds it. A built-in view asks what it is in through
  `ViewSurroundings` (`around`: in front or not, the menu's button, a changed control's name, the most a band may be
  tall), never the shell.
- **Dispose, in any order.** A panel, the `ui`, the canvas and the plugin each may go first, twice is once: the `ui`
  takes its panels; the plugin's end disposes the `ui`, its elements left empty; a focus inside goes to the panel's
  element, not to the page's start; without a canvas Export says why it cannot, and works at the next. An export under
  way ends as its command does, the panel there or not.

#### One host

A viewer and a page's `ui` have one host (`panels/host.ts`, `panelHost`): the plugin, `run` (as the person, `asPerson`),
`load`, `status`, what panels share, the places resolved, their sections. A layout is made over it: the shell's rail,
dock and windows (`viewer.tsx`), or a root in each element (`ui.tsx`). Why: a rule given to one was missing in the
other.

- **One plugin** (`refuseTaken`): a second host is refused in the same words from either. `panelHost` registers what the
  views draw by (styles, icons, label words).
- **What leads elsewhere** is one list (`lead-commands.ts`: `view.open`, `view.show-section`, `view.export`,
  `view.state-tree`, `view.open-commands`), which reads the names (`viewNamed`); a layout says what is there and opens
  it, by id. A page's have no keys and no list of all commands: those are the page's. A run they make is part of theirs,
  with its origin: what a page's own script named wrong is its answer, never the reader's line.
- **The command menu's code** is a chunk of either: one that does not load is the run's failure
  (`struct.viewer.menu-failed`, "The command menu could not load"), told where the answers are with a Retry that opens
  it as it was asked for, under the same control in a page.
- **A layout's own**: its theme (one of the viewer's, or by what is behind each panel), its keys (the viewer's root, or
  inside a panel only), where answers and a file's question show, whether a view that is not shown is kept (a tab) or
  gone (a panel disposed), its sections' folds. A layout kept by an earlier build, and a session, open as they did
  (`master-session.test.ts`).

#### Scene in two

`core.tab.scene` is the rows over what is picked, as in the viewer; while `core.scene.inspector` is mounted too, it is
the rows only and all of the lower half is there: the picked row's inspector, Animation, a cell's of the State tree. For
a wide place: the page has its own columns, and the same two ids serve a phone.

- **Either first, either gone.** The rows' model and the inspector's are the `ui`'s (`SceneModels`, `scene-host.ts`):
  the pick, the folds, the search and both toggles are kept; with its own element gone the lower half is under the rows
  again. In the viewer they are the view's, so two Scenes pick apart.
- **An edit under the hand stays where it is**: the lower half moves once no edit is open (`transactions.idle`), for a
  field taken away takes its edit back.
- Escape closes Animation from either element, and the focus it had goes to its button by the rows.
- **Into view** (`into-view.ts`): what a person opens from the rows (a row or a cell pressed, Animation, the State tree)
  and what `show`, `view.open` or `view.state-tree` opens comes into the window, in one element or two, by the least
  scroll, and again as its code and values arrive, until the person does something else. Nothing moves when it shows
  already (half a window of one that is taller), for a pick made elsewhere (the canvas, a script) or by the arrows, or
  when the page keeps its element out of sight (not drawn, fixed, clipped away in a closed drawer). Why: on a phone the
  inspector filled below the window, and a press seemed to do nothing. A viewer has a frame of its own and scrolls no
  page.
- Its sections are `state-tree`, `animation`, `sequence` and those added; another is refused with these.
- **Narrow**: the toolbar's buttons lose their words, then go on a second line. The root is `border-box` whatever the
  page's rule for every element.
- **Height**: with the inspector, the element's, or 420 px where it says none; the rows alone as tall as they are, to
  420 px; the inspector alone as tall as what is in it. An element's height or `max-height` wins over each.
- **Of the viewer's only**: no Home, no files dropped. "Nothing loaded yet." with a button where the page has an `open`.
  Its own: Undo in the toolbar (`core.scene-toolbar.undo`), for a viewer has it in History.

### Controls alone

`ui.control(value, target, { label?, compact? })` (`panels/control.ts`, its drawing a chunk): one control for one value
of the scene (plugin › Values): a slider, a color, a switch or a select, by the value's `kind`.

- **It takes the value, not its name**: `ui.control(plugin.value('density', 'isovalue'), 'level')`. Why: names, words,
  options and their messages are said once, and the page has the value in hand for an element of its own on it.
- **No params form and no Scene come with it**, and no line of the answers: what is to be said of the value is its
  `message`, under the control. `compact`: why it is disabled, or what it could not be, is a mark beside the control
  with its tip; and in both in the group's `aria-description`. Absent, or its value disposed, it is drawn disabled, so a
  page does not move as the value comes; a slider has its ends then.
- `label` is said beside it; `compact` draws the control alone, `label` for a reader. The root, the theme, the keys and
  what is painted behind are a panel's. Many may be of one value. Its `dispose`, or the `ui`'s, takes it out; the value
  is the page's.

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
  `hide-controls`, `collapse-left-panel`, `panel-width` and `view` follow their changes (the host's `setTheme`,
  `setPanel` and `show`: a width opens no panel). One taken away: the theme is the person's or the spec's again, the
  width the default; the tab stays, said in the log. The other options are read at creation only, and a change of one
  says so in the log. Set while the viewer is being made (between connect and `ready`), the followed ones apply once it
  exists; one read at creation only is said in the log (it applies when made again). A value it cannot read is a warning
  in the viewer's log. Only the reader's names are read: a page's `id`, `class`, `data-*` are its own; one nearly a name
  of the reader's (`panel-widht`) is said with it.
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
  description, named by what is loaded (the scene's roots: "1CBS", "2 structures"; "Loading 1TQN…" while the first load
  runs, else "Nothing loaded"; never the facts, which are counted only when read), its keys the keymap's `canvas` scope
  (`data-msui-scope`), listed as `aria-keyshortcuts`. The keyboard path: Tab to the canvas, then its keys (R reset, F
  frame, B back, mod+A all, V Select or Interact, the menu key its menu, the story's arrows) as the pointer over it
  gives them; the engine reads no key off the canvas's box (only its own `<canvas>`'s), so a key runs once.
- **Focus order**: the main area (the canvas, the stage's chrome), the rail, the open panel; the command menu returns
  the focus where it was (Command menu).
- **The check's canary** (ui's dom § Tests, canaries): ui's axe helper (`@molstar/ui/testing/axe`) reports a name
  without its visible words and an unnamed button planted in an open view, under the shell root's `overflow: hidden`, by
  a run over the whole viewer, and nothing else ('the canary', the medium lane: `pnpm test:medium`). Why: a helper that
  reads every word under that root as clipped (jsdom's sizeless boxes) passes every state.

### Parameters

`readHostParams(source)` (`host-params.ts`): v5's viewer URL parameters by name (`apps/viewer/src/index.html`) into
`StructHostOptions` and `StructHostLoad`s; the app reads its query string with it (`url.ts`, through `queryParams`: as
v5's `getParam`, the raw value `decodeURIComponent`d, so a `+` stays a `+`, names in any case), the custom element its
attributes, so one name does the same in both. The first of a name given twice wins; a flag is on for `1`, `true`, `on`,
`yes`, and empty only as an attribute present (`<struct-viewer hide-controls>`; a URL's empty `?illumination=` is off,
v5's); a value it cannot read (the words and the range are its option's: `OptionShapes`) is left out and listed in
`problems`, a name it does not know in `unknown` (each once). The app writes both as one warning in the log (source
`url`): never dropped silently (EC-244). The loads in F-URL-1's order: the snapshot, the structure URL, MolViewSpec, the
database ids (v5's order), any URL.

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
| `view`, `panel-width`                                                                                  | `layout.start`: the tab open at start (Layout, The start); the panel's width, px (180 to 1200)                                                                                      |
| `show-toggle-fullscreen`                                                                               | accepted: the toolbar's Fullscreen is always there (`core.toolbar.fullscreen`)                                                                                                      |
| `pdb-provider`, `emdb-provider`, `map-provider`                                                        | `config.data.providers.pdb`; the EMDB load's `provider`; `config.volume.streaming.server` (v5's two servers)                                                                        |
| `pixel-scale`, `pick-scale`, `pick-padding`, `transparency`, `resolution-mode`                         | the device settings for the visit (`config.settings.overrides.device`: over the kept ones, never kept)                                                                              |
| `graphics-backend` (the v6 viewers', not 5.x's), `prefer-webgl1` (5.x's: `webgl1`), `power-preference` | the device's backend and power preference (`webgl`: the canvas host's own)                                                                                                          |
| `allow-major-performance-caveat`                                                                       | the canvas host's; off by default as in v5 (a slow, software context refused)                                                                                                       |
| `illumination`                                                                                         | the look's illumination on in a new view (`config.canvas.lookDefaults`)                                                                                                             |
| `debug-mode`, `timing-mode`                                                                            | the core's debug and timing modes; the log's debug lines                                                                                                                            |
| `stats` (the app's)                                                                                    | the canvas's display of frame times and memory on, a device setting for the visit (for development)                                                                                 |
| `embedded`, `theme` (the app's)                                                                        | the embedded layout; the UI theme for this visit (`config.settings.overrides.layout`: over the kept one, never kept)                                                                |
| `background`, `background-dark`                                                                        | the viewer spec's `background`: every theme's, or the light's and the dark's (`background-dark` alone: white in the light); a color that is none, or lets the page through, listed  |

## The app

`apps/struct-viewer`: `compose.ts` is the composition root (`appPluginSpec`: `FullStructPluginSpec` with the canvas
parts the first picture draws with in the start and loaders for those off by default, plugin › Canvas › Parts;
`appPorts`: `domPorts()`, `browserStorage()` and `persistKey: 'struct-viewer'`, `domPorts()` alone when embedded; what
is kept there is the plugin's default, plugin › Persistence, or `composeApp`'s `keep`, without `layout` no theme either;
`appViewerSpec`: the default viewer spec with the extensions' parts (`appViewerParts`), embedded by `?embedded=1` only;
`composeApp`: the URL's options over them, Hosts; `createViewer`: the embedding call over the same composition, Hosts ›
Embedding), `url.ts` the URL (Hosts › Parameters: options, the loads after ready in F-URL-1's order as origin `url`,
what was not read one warning in the log), `index.ts` the page (`window.molstar`), `single.ts` the single file
(`molstar.single` in the manifest: `build/struct-viewer.js`, one ES module with every lazy chunk inlined, no workers,
wasm or fonts to fetch; a page imports it and calls `composeApp(element, search)`; its smoke page
`smoke/browser/struct/`, `node smoke/run.mjs struct`). The app holds no feature: what it does, a host does with the same
calls. Measured at its first build: the start (entry and its static chunks) 4,376,997 B, 1,360,790 B gzipped; the
viewer's own share 19.8 kB minified.

### The start

- **The page asks for its start itself**: a production build writes a `modulepreload` link in `index.html` for every
  chunk the entry imports statically, and for the modules every start of this app imports dynamically (`molstar.preload`
  in the manifest: the extension host, the canvas's view code), so they come in one wave. The links are at the end of
  the body, after the splash and its script. The graphics backend is not among them: which one is the browser's and the
  device's choice, so the viewer asks for it (Ports › Canvas host).
- **The start is one chunk** (`molstar.mergeStart` in the manifest, `scripts/esbuild/merged-start.mjs`; a production
  build): each lazy module also imports the entry, which has run by then, so the bundler, which groups modules by the
  entries that reach them, has one group for all the start. A first build, not written, says which modules are lazy; a
  development build is not merged. `index.js` stays a few bytes, so its name is stable and the start's is hashed. Why:
  split by what each lazy part shares, the start was 457 files, most under 1 kB: slower to come and to run on a slow
  line, and larger gzipped (1,902 kB, now 1,737). Measured, the shell, cold, medians of 5: Fast 4G 2,784 → 2,274 ms,
  this machine 366 → 254, a fast line at 130 ms a request 513 → 562: one file runs only once all of it is in. Why not
  cut by size: it broke the order the modules run in. The cost: any change of the start is one file of 5.5 MB (1.7 MB
  gzipped) to fetch again.
- **`mergeStart: '<source>'`**: that module's start is the one chunk, for a small entry that imports it late
  (`@molstar/mvs-stories`). `bareAddress` writes the file a CDN gives for a package's bare address: an import of the
  entry by its whole path at this version.
- **A change of the start renames the start, not what imports it** (`steadyNames`): the lazy chunks import it through
  `index.js`, which hands on its exports, and their hashes leave its out. Why: named by its hash, one changed line gave
  365 of 378 chunks a new name (11 MB), lost to a returning visitor's cache and to a page opened before the deploy; now
  5 (5.8 MB; the bundler's short names moved in four). An old page keeps the `index.js` it has. Why no import map:
  `index.js` does it with nothing in the page, no Content Security Policy to widen and no browser too old. With a query
  on `index.js` (`?v=2`) it still runs once: both hand on the one hashed start.
- **Old chunks**: `scripts/deploy.js` copies over what is published and deletes nothing, on purpose: a page opened
  before asks for its lazy chunks after. A host that replaces the folder loses those that changed; the page then says so
  with a Reload (Places, a lazy chunk that fails).
- **`index.js` and `index.html` are asked for anew at each visit** (the README tells the hosts): their names are fixed,
  the names under `chunks/` are hashed. An `index.js` kept past a deploy names a start that a replaced folder has no
  more: a page that stays empty. GitHub Pages sends `max-age=600` and an `ETag` for all: ten minutes, and the old chunks
  stay.
- **The page's counters after ready**: `scripts/deploy.js` adds the analytics on `struct-viewer:ready`. Why: they took a
  part of the line the start came on.
- **What a merged start refuses** (`checkMergedStart`, the build fails): a top-level `await` in the start, for a lazy
  part waits for the start and the page would stay blank with no error; a module worker that shares a lazy module with
  the page, for the page's start would run in it.
- **The budget** (`budgets.json`'s `index.js`) is on those files: the entry, its static chunks, `molstar.preload`'s.
- **Measured** by `node packages/struct/_measure/load.mjs --build` (by hand; `pnpm -C apps/struct-viewer measure:load`):
  the production build served as GitHub Pages serves it, on this machine alone, opened in Playwright's Chromium with a
  latency, a bandwidth and a CPU. It prints the page's marks (the app sets `struct-viewer:start`, `struct-viewer:plugin`
  and `struct-viewer:canvas`: ready is the canvas there, the shell before it), the waves of requests before ready and
  the bytes in by then. What it guards: the round trips one after another, which no size shows.

### Reload

`reload.ts` (`AppReload`): what a Reload offered for code that is gone (frame.md, ui styles §8.6) does in the app, given
by `composeApp` (`setPageReload`) unless embedded; `createViewer` gives none, for the page is its host's.

- **The scene comes back**: saved as a tree (`session.save`, quiet) into the tab's own storage (`sessionStorage`) and
  opened as the app starts, in place of the address's loads, which it holds. The light restore's store is not used. Why:
  that store is the browser's, so two tabs reloaded after one deploy would take each other's scene.
- **A record for the one reload**: written just before the page reloads, never while it asks; a write that fails leaves
  nothing, an earlier one neither, and is asked about. It is opened where the page started by a reload (the navigation's
  type) at the record's address; the time is a second guard (10 minutes; a clock set back makes none old). Why: a scene
  left and not reloaded came back later in place of what the address asked for. One of this address not used (too old,
  another version, unreadable) is dropped, and the status line says so after the address's loads; another address asked
  for something else: no word.
- **It gives no trust**: it is read as a file's (plugin › Session › Opening), whatever it says. Why: any script of the
  origin can write the storage. So what only the person may read (`struct.session.not-read-again`: the private network)
  does not come back and is asked about, as a file of the disk is.
- **Kept until it is open**: a scene of which nothing came, its host down, stays in the storage and in the page: the
  status line has Retry, and Reload leaves it again. Another scene made drops it. A part that did not come has a Retry
  too; one that the policy refused has none, for it was asked about.
- **Asked first where not all of it comes back**: the parts are named; also a scene too large for the tab, a browser
  that keeps nothing, a scene still at work after 5 s. Save session and Reload stand beside it, for 20 s; no answer, no
  reload. An empty scene reloads at once. A focus does not come back: a session holds none. A saved session does not
  read the private network either: that part is loaded again.
- **An access key in an address is kept with it**: in this tab, until the page has started again, and taken away as the
  scene opens. Why no question: the scene does not come back without it, and the page's own address often has it.
- **What saves is fetched ahead** (`fetchSessionCode`): when the plugin is at rest after the first load and the page
  idle; the rest of it is in the start. Not in yet when it is needed: asked first, too. Why: it runs when chunks no
  longer come, and in the start a session's code was 80 kB gzipped more for every visit.
