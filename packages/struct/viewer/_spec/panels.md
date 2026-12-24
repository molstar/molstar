# Struct\* viewer: panels, hosts, the app

Part of the specification indexed in [README.md](README.md).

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
  Cancel, greyed with why while it is applied. Why: v5's state actions stay usable here (the author: "details should be
  accessible"); a run of the engine's state is not cut short, so a Cancel then would close the form and add the cell.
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
(`animation-model.ts`). Every action a command run as the person's; a refused run said on the status line by the bridge,
never by the view too.

- **Play**: the animation (a choice of what this plugin plays: Camera spin and Camera rock, v5's trackball animations
  with their own params, played as the device's `animate` setting, `settings.set`, no step; Model frames with v5's
  trajectory options (mode, direction, timing and its rate), `trajectory.set-options` then `trajectory.play`, with the
  trajectory feature; Snapshots, `snapshot.play`, with the snapshots feature), its params under it, Play and Stop (Stop
  stops everything that plays, the camera's and the frames alike, started here or elsewhere, and what Play is starting;
  Play stops the others first); the footer says what plays.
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

`domPorts()`: the frame clock and the DOM's media port, as `createStructPlugin`'s options; the app adds its storage and
its key in it.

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
Backends; both, lazy, where it is given none), the device's choice first (its own asset manager reads only the graphics
layer's files; every location a person or a file names goes through the plugin's assets port and its read policy), then
`Canvas3D`. **What it draws is the viewer spec's** (`StructViewerSpec.canvas`: `effects`, `passes`, the one place a host
says it): the viewer gives them to the canvas host at attach with the device's backend and power preference
(`DomCanvasOptions.effects`, `passes`: their carrier); where the spec leaves one out, the engine's (`create`'s `effects`
and `passes`: the composition's parts, plugin › Canvas › Parts), and with neither none: the host names no part's code.
Settings hides the rows of what the canvas lacks (Looks › Canvas settings, What the canvas draws). Why: the composition
of the plugin says what is in the start, so a host that brought its own would carry what the composition left out.
Tested with a stand-in canvas composed as asked (`dom-canvas-host.test.ts`): the plugin's, the host's own, a spec's
without occlusion (no Occlusion row), a look's occlusion and outline listed and reaching the canvas; it resizes with the
container (a `ResizeObserver`) and with the device pixel ratio (a media query on the current ratio, made again at each
change). **A resize is sized and drawn in the observer's callback** (`handleResize`, then a `tick`: the callback runs
after layout and before paint), and a size the canvas has (the container's fractional box in device pixels: ratio and
pixel scale in) sets nothing, and a hidden container (0 × 0) keeps the last size: sizing a canvas clears it, so a draw a
frame later (`requestResize`) showed a blank frame at each step of a drag, the panels' blink. The sequence band's canvas
(Seq*'s surface) does the same on its own. A create that fails half way disposes what it made (the context, the canvas)
before it rejects; `dispose` (the plugin's detach) disconnects the observer, removes the listener, disposes `Canvas3D`
and the context and removes the canvas. Why in the viewer: it is the page's, and `@molstar/graphics` is the viewer's
only for it (Names). **XR** is the viewer's too (plugin › Canvas › Look and device): the viewer wraps the host it is
given (`withXr`) and follows the engine's XR of the canvas it made (`XrPort`, `viewer.xr`: `supported`, `presenting`,
`set`), let go when the canvas goes; `view.xr` enters and leaves (refused, with why, where the browser offers no
session).

## Themes

- **The UI theme** (F-THEME-1): `@molstar/ui`'s themes, their list and names its own (ui styles §1.1), on the root's
  `data-msui-theme`; the spec's until the person picks one (the rail's Theme menu, `view.next-theme`), then kept in the
  `layout` store (`theme`). Its light or dark (blue and contrast dark, auto the platform's) is the plugin's
  `models.settings.uiTheme`: the canvas's background follows it while `look.behavior.background-follows-ui` is on
  (`StructViewerSpec.backgroundFollowsTheme`, default on: the viewer sets the host's layer as its spec says, so the
  person's switch in Settings wins), never over one the person set; the chrome over the canvas follows the canvas's own
  color (F-SHELL-14), in high contrast where the UI is and the canvas is dark.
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

### Embedding

- **`createStructViewerHost(target, init)`** (v5's `Viewer.create(elementOrId, options)`; the app's `createViewer`, the
  same over its composition): `target` an element or its id (none: it rejects before anything is made); the plugin made
  from `init.pluginSpec` (default `DefaultStructPluginSpec()`, loaded only where none is given) with the options'
  configuration over it, on `init.ports` (default `domPorts()`, no `persistKey`: a host keeps nothing unless it says so,
  and several share a page); the viewer from `init.viewerSpec` with the options' layout over it; the canvas
  `domCanvasHost` with the options' backend and caveat; then `applyHostOptions`; then `init.loads`, in order, as `host`
  (`loaded`). It returns `{ plugin, viewer, options, loaded, load(...loads), loadAs(origin, ...loads), dispose }`
  (`load` as `host`, the host's code; `loadAs('url', …)` for what markup or a link names). A creation that fails
  disposes what it made before it rejects.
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
  `device` (`pixelScale`, `pickScale`, `pickPadding`, `transparency`, `resolutionMode`, `graphicsBackend`,
  `powerPreference`, `stats`, the canvas's display of frame times and memory for development: a host's values for the
  run, over the person's kept values, never kept, plugin › Configuration), `config.reporting.log.debug` (`debug`);
  `hostViewerSpec` the layout (`embedded`), `theme`, `splash`, and `backgroundFollowsTheme: false` with a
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
| `pixel-scale`, `pick-scale`, `pick-padding`, `transparency`, `resolution-mode`                         | the device settings for the visit (`config.settings.overrides.device`: over the kept ones, never kept)                                                                              |
| `graphics-backend` (the v6 viewers', not 5.x's), `prefer-webgl1` (5.x's: `webgl1`), `power-preference` | the device's backend and power preference (`webgl`: the canvas host's own)                                                                                                          |
| `allow-major-performance-caveat`                                                                       | the canvas host's; off by default as in v5 (a slow, software context refused)                                                                                                       |
| `illumination`                                                                                         | the look's illumination on in a new view (`config.canvas.lookDefaults`)                                                                                                             |
| `debug-mode`, `timing-mode`                                                                            | the core's debug and timing modes; the log's debug lines                                                                                                                            |
| `stats` (the app's)                                                                                    | the canvas's display of frame times and memory on, a device setting for the visit (for development)                                                                                 |
| `embedded`, `theme` (the app's)                                                                        | the embedded layout; the UI theme for this visit (`config.settings.overrides.layout`: over the kept one, never kept)                                                                |

## The app

`apps/struct-viewer`: `compose.ts` is the composition root (`appPluginSpec`: `FullStructPluginSpec` with the canvas
parts the first picture draws with in the start and loaders for those off by default, plugin › Canvas › Parts;
`appPorts`: `domPorts()`, `browserStorage()` and `persistKey: 'struct-viewer'`, `domPorts()` alone when embedded;
`appViewerSpec`: the default viewer spec with the extensions' parts (`appViewerParts`), embedded by `?embedded=1` only;
`composeApp`: the URL's options over them, Hosts; `createViewer`: the embedding call over the same composition, Hosts ›
Embedding), `url.ts` the URL (Hosts › Parameters: options, the loads after ready in F-URL-1's order as origin `url`,
what was not read one warning in the log), `index.ts` the page (`window.molstar`), `single.ts` the single file
(`molstar.single` in the manifest: `build/struct-viewer.js`, one ES module with every lazy chunk inlined, no workers,
wasm or fonts to fetch; a page imports it and calls `composeApp(element, search)`; its smoke page
`smoke/browser/struct/`, `node smoke/run.mjs struct`). The app holds no feature: what it does, a host does with the same
calls. Measured at its first build: the start (entry and its static chunks) 4,376,997 B, 1,360,790 B gzipped; the
viewer's own share 19.8 kB minified.
