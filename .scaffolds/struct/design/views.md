# Views: the default UI, a thin layer of views over the plugin's models and commands

With [ux-principles.md](ux-principles.md) and the mocks named below (a mock is a reference, never the source of truth).

## Intent

The default UI of the Struct\* viewer (`@molstar/struct-viewer`): the shell's layout and every view in it, what each
shows, which models and commands it binds, and what it looks like empty, crowded, narrow and dark. Every view is thin:
it reads `plugin.models.*` and runs `plugin.commands`; nothing a view holds is state a host would miss if it replaced
the view. A host composes the views it wants through `StructViewerSpec` (panels, tabs, the toolbar, the places) or writes its own
UI over the same plugin ([composition.md](composition.md)); the default one should be very good on its own.

`createStructViewer(plugin, element, viewerSpec?)` mounts the shell into `element` over a `StructPlugin` already made;
it registers views, sections, rail items and toolbar items with `@molstar/ui`'s shell and stage, and returns a handle
whose `dispose` removes them. Features in [features.md](features.md); the rules every view follows in
[ux-principles.md](ux-principles.md).

## Precedents

- **`@molstar/ui`'s shell and stage**: taken whole: views in groups docked beside the main area (the rail is the right
  group's strip, head, strip and foot), sections in slots that features and extensions fill, cards and pages as the
  shell's layers, the split stage (a band docked above the canvas as a pane), compact and embedded modes, the stage's
  chrome (toolbar folding into one button, hover label, empty mark), the status line with tasks. Departs: nothing; what
  the viewer needs and the shell lacks is proposed in `packages.md`.
- **Inspector beside an outline** (Figma, Blender's outliner and properties): the scene panel's tree with the picked
  node's editor below it.
- **Contextual bars** (Figma's selection toolbar, Google Docs' link bubble): the selection bar on the canvas appears
  with a selection and offers what applies to it.
- **Export dialogs with a live preview** (Figma's export, macOS screenshot tool): the image export's preview, size
  presets and crop box.

## Decision

### The shell

```
desktop, something loaded                                         rail (the right group's strip)
┌──────────────────────────────────────────────┬──────────────────┬──┐
│ ░ sequence band: A ▸ MKTAYIAKQRQISFVKSHFSRQ… │ Scene         ⇲ ✕│⌂ │ head: Home (the star)
├──────────────────────────────────────────────┤ ⌕ search         │◈ │ Scene
│                                              │ ▾ 1CBS 3,624 a 👁…│◎ │ Selection
│                                              │  ▸ Entities      │▤ │ Snapshots
│                                              │  ▸ Sequence      │  │
│                    canvas                    │  ▾ Components    │  │
│                                              │    Polymer   👁… │  │
│                                              │    Ligand    👁… │  │
│                                              ├──────────────────┤◷ │ foot: History
│ ✓ Shown as cartoon                           │ Polymer          │⚙ │ Settings
│ ⟳ Loading 4HHB ▬▬▬▭ Cancel  [12 res ▾][⟲⤢☼⇪] │ Cartoon · Chain  │? │ Help
└──────────────────────────────────────────────┴──────────────────┴──┘
  status column                 selection bar  toolbar                ⌘K corner
```

- **Main area**: the canvas (the stage's content) with the sequence band docked above it as a pane of the split stage
  (one band, shown while the followed structure has polymers; F-SEQ-1).
- **The right group**: one panel at a time, chosen on the rail; a click on the open one folds the group to the rail. Its
  views (top to bottom): Home (head), Scene, Selection, Snapshots, then extensions' conditional tabs; the foot: History,
  Settings, Help; the theme item under the foot; the command menu's button in the corner (F-SHELL-2, F-SHELL-4). The
  rail is stable: with nothing loaded Scene, Selection and Snapshots stay on it and open to their empty states.
- **Moving between views is a command** for every caller: a rail press, Back, ✕, Pop out and Dock run `view.open
  { view, section? }`, `view.back`, `view.close`, `view.pop-out { pane }`, `view.dock { pane }` (effect `view`, never an
  undo step), so a host's own rail and a key do the same as ours (ux-principles.md 3); `view.show-section { view,
  section }` opens a panel with one of its sections unfolded (the selection bar's Color).
- **Docked panels** (A4): panels dock beside the main area; over the structure float only the stage's chrome and a
  popped-out stage pane (below). **Cards**: short tasks in the right panel's place (never floating): Canvas
  settings, Story, Remote states, an extension's (Export is a tab: below). One at a time, with Back to the panel in the card's title bar; Escape,
  ✕ or Back closes (a persistent card, Story, stays) (F-SHELL-6); a view that holds the focus and uses Escape itself (a
  box being drawn, a field) claims it first, the next Escape closes the card. A card is the panel's width unless it
  asks for its own (none of the built-ins does). A view's title follows its model (a snapshot's name, the
  selection's summary).
- **The stage pane** (A4, revised by the author's play of the mocks: "should either replace the rightmost panel or be
  floating"): a plot that sits next to the structure (PAE, Ramachandran, RMSD over frames; extensions.md, place "Stage
  pane") opens **in the panel's place** (`viewerSpec.stagePane.open`), as a card does: the rightmost docked panel shows
  the pane and Back to the panel; with one pane open its title only, the tab strip from two (the pane's own choices, a
  `Segmented` in its body, never a second strip). Its title bar's **Pop out** floats it over the canvas (movable,
  resizable, the canvas live behind it, on top until closed; `viewerSpec.stagePane.floating`), and **Dock** puts it back
  in the panel's place. Never a third column: the canvas keeps its width. Below the compact width it is the sheet over
  the canvas, the structure visible above it. Closing a pane clears the marks it made; switching tabs keeps them (every
  pane). The person's choice (docked or floating, the floating box and its corner) is kept per pane in the viewer's
  `layout` store (persistence.md).
- **Pages**: the full main area, opaque, for what needs room: the state tree (expert).
- **Over the canvas** (the stage's chrome only): bottom left the status column, bottom right the toolbar, the stage's
  bottom row shared by the selection bar and the trajectory's chip (one slot each, side by side, the newest nearest the
  toolbar), the top left the playback bar (a story's steps, a trajectory's frames; below), the hover label in the bottom
  right corner above the toolbar (v5's; the default), the top right corner or beside the pointer
  (`viewerSpec.hoverLabel`), the glass mark when empty (F-SHELL-1, F-SHELL-11, F-SHELL-13). The top right is one
  stacked column (the stage's `topRight`): the hover label at `top-right` first, then the preview chip and the legends
  (viewer › Looks); never overlapping. The legends show or hide by `view.legends` (the View group, the canvas menu,
  the theme help's "Show on canvas"), kept in the settings, off by default (the author, 2026-11-27: "also legends
  should be off by default"; Show legend in Scene's "…" turns one on with the corner); each folds to its title, per theme. Wherever a theme is
  chosen its help shows its description and legend (v5's theme help). The floating stage pane opens in the first free corner (top right, then top
  left, the bottom ones): not over the legends' corner while they show.
- **Overlays**: the drop overlay while files are dragged over the viewer (F-LOAD-4); the busy scrim for a blocking task
  (F-SHELL-12), a person's export past its delay only: a load is the status line's task pill, never a dim over the
  panels (TOOLBAR, 2026-11-27: the panels dimmed a second or more while a load ran, a panel swap's fade held part-way
  by the load's first draw; swaps no longer fade).
- **Closing an overlay** (the author, 2026-11-26: "it's very hard to close the command menu if it doesn't have focus"):
  Escape closes the topmost open overlay wherever the focus is in the viewer, in one order: what has the focus (a text
  field's own Escape), the tool's drag, the tool, the topmost overlay, a panel, then the focus, then the selection (the
  author, 2026-11-27: "also make esc clear the selection too"; one a press); a press outside it closes it without
  acting on what was pressed, except a drag on the canvas, which turns the camera and leaves it.

**Views are entries.** `StructViewerSpec` lists every part in its one list of places (the panels' rail tabs, the
cards, the toolbar's items, each place's parts), and the rail, the cards and the toolbar by id in `tabs`, `cards` and
`toolbar` (which show, in what order; `'...'` the rest, composition.md); the default composition lists every view below. A view marked _optional_ may be left out and
nothing else breaks (its commands stay; the palette opens them where they live, or runs them inline); _core_ views are
the stage and its chrome, the scene panel and the command menu.

The layout follows the viewer's size: desktop, or compact below `viewerSpec.layout.compactBelowPx` wide or
`viewerSpec.layout.compactBelowHeightPx` tall. **Embedded** (no rail, no panels, the stage and its chrome only) is the
host's option alone (`viewerSpec.layout.mode: 'embedded'`), never chosen by size: a small viewer is compact. A card and
a stage pane have no compact width of their own: they follow the viewer's, and in compact they are the sheet.

```
compact (< 720 px of the viewer, configurable: `viewerSpec.layout.compactBelowPx`; also when the viewer is under
`viewerSpec.layout.compactBelowHeightPx` tall, a landscape phone): a bottom sheet, or a side sheet when landscape
┌───────────────────────────┐
│ ░ band (one line)         │
│                           │
│          canvas           │
│ ✓ status         [≡ Tools] │  the toolbar and the select button's menu folded into one
├───────────────────────────┤
│ ⌂ ◈ ◎ ▤ ⋯           ⌘K   │  compact tab bar
│ Scene                     │  sheet: min(45 %, 420 px) (`viewerSpec.layout.sheet.height`)
│ ▾ 1CBS  3,624 atoms   👁 … │  rows 44 px
└───────────────────────────┘
```

### Stage chrome

- **Toolbar** (F-CANVAS-1, F-CANVAS-2; the author's direction, 2026-11-24: "the more compact toolbar was nice"): one
  compact floating pill at the canvas's bottom right, icon buttons only (32 px, 16 px icons, tooltips), its groups told
  apart by hairlines, minimal (the author, 2026-11-26: "the 'canvas settings', and spin i would probably hide behind
  the ... menu; maybe measure too? to keep it minimal? maybe we just need the interact / select mode, reset camera and
  then rest under the 'more' menu?"): [Clear focus, while something is focused (the author, 2026-11-27, with Prism's
  button: "should we add 'clear focus' to the toolbar")] | [Interact | Select, a switch, the picking level as a small
  badge on Select's corner (a hexagon for Residue)] | [Camera: Reset, menu: Reset, Orient, Align axes; Expand (Expand
  viewport, Fullscreen; the author, 2026-11-27: "include the expand viewport icon in the main toolbar")] | [View
  options, an icon that says so, not "…" (the author, 2026-11-27): Spin, Measure, Canvas settings, Export, XR (where
  present), features' and extensions' items: Animation, Story, Sequence style]. A button with a menu has a small corner triangle: a press runs it, a
  press-and-hold or the triangle opens the menu. The picking level's menu (from the Interact / Select button): Atom,
  Residue, Chain, Entity, Model, Operator, Structure, each with its icon, the current one in the picked state (the
  accent), then the muted heading "All instances" with Atom, Residue, Chain; then a group per other kind in the scene
  (Volume: Cell, Segment, Whole volume; Shape: Group, Instance, Whole shape; Particles: Particle, Whole list), one level
  kept per kind (selection.md, A selection of any kind; SELECTION-ANY, 2026-11-27). The pill floats over the canvas, so it is
  rounded and elevated (visual-language.md, B7: the one place in the chrome a shadowed pill is right). Shown once
  something is loaded; folds to one "Tools" menu on a narrow stage, and below the compact width the select button's
  menu folds into it too. Binds `camera.*`, `view.*`, `selection.set-mode`, `selection.set-granularity`, `canvas.*`.
- **Selection bar** (F-SEL-10): while something is selected: the summary as a menu button ("12 residues ▾": Focus, Show
  in Scene, Make a component…, Measure…, Clip…, extensions' rows, More in Selection; a row whose action needs input ends
  in "…" and opens its section in Selection), then the common actions as buttons: **Color** opens the Selection tab with
  its Color section expanded (`view.show-section`: the one exception to the command-menu rule, ux-principles.md 3),
  **Show as** opens the command menu at its group (`representation.set`), **Hide**, then Unfocus (while focused) and
  Clear. Clear (and any clear) leaves "Selection cleared · Restore" in the bar's place for `viewerSpec.restoreMs` (A5).
  Binds `plugin.models.selection`, `plugin.models.focus`; runs `representation.color`, `representation.set`,
  `representation.hide`, `selection.clear`, `selection.previous`.
- **Tools** (F-MEAS-4): the toolbar's Measure button (M) starts the measure tool (`tool.set`): a hint over the canvas
  ("Click two atoms for a distance · three for an angle · four for a dihedral · Escape to end"), picks that add points
  instead of selecting, the measurement made as the points complete; Escape or the button ends it. An extension's tool
  uses the same place (extensions.md, "Tool mode").
- **Menus on the canvas** (A5): right-click (a long press on touch) on an atom: the atom menu (ux-principles.md); on
  empty canvas: the canvas menu (Reset camera, Back, Select all, Clear selection, Hide (or Show) legends, Screenshot).
- **Status column** (F-SHELL-11, F-LOG-2): the one place for results and failures (visual-language.md, B9): the latest
  message (fades after 4 s with its countdown, held while hovered; errors stay until dismissed; a click opens the Log at
  its problems), with its actions as buttons (Undo, Retry, Show: the Log), each running task past
  `config.reporting.tasks.showAfterMs` with progress and Cancel. Cancel aborts the run's signal (no `*.cancel`
  command; a host aborts its own call), and a cancelled run says "Cancelled loading 4HHB · nothing changed", not logged.
  An undo says what it undid with its way back ("Undid Hide the water · Redo"); a failed task's message has Show,
  which opens the Log. Binds `plugin.models.log`, `plugin.models.tasks` through `@molstar/ui`'s `StatusModel`.
- **Hover label** (F-FOCUS-6): what is under the pointer in Mol\* words, cut at 16 rem with a fade, never taking the
  pointer. Binds `plugin.models.hover`.
- **Trajectory bar** (F-TRAJ-3): the playing structure's frames: a chip in the stage's bottom row while its row is on
  screen, the full bar when not: the playback bar (below) over its frames, in the top-left corner.
- **Playback bar**: the one bar for what plays over the canvas, in the top-left corner or the Story card (below).
- **Empty mark**: the glass splash (`GlassEmptyMark`), only.
- **The canvas** is attached before the first load (until the engine change, plugin-context.md, Lifetime): the stage
  creates its view with `domCanvasHost()` when it mounts, and the viewer passes `domPorts()` to the plugin.

**Defaults**: empty: only the glass and, if the host opens it, Home; nothing on the toolbar. Crowded (selection, a
playing trajectory, two tasks): the bar and the toolbar share the bottom row; the status rises above them; on a stage
under 560 px wide (configurable: `viewerSpec.layout.cornerRowBelowPx`) the corner takes its own row. Dark: the chrome's
ink follows the canvas's color, not the theme. **Mock**: `Struct*/Viewer/Design/Viewer/Viewer` (empty, desktop, compact,
landscape phone, embedded) and the chrome in `Viewer/Selection` (the mock retired), `Viewer/History` (the mock retired: the status column with a task and its parts) and
`Viewer/Sequence` (the trajectory bar; the mock retired).

### Playback bar (with the snapshots, trajectory or particles feature)

One bar for what plays over the canvas: a story's steps and the current step's animation (its transition), a
trajectory's models (F-TRAJ-3), a particle list's frames (F-PART-4). `@molstar/ui`'s `PlaybackBar` over the plugin's
models; every press a command. Why one: a person learns one control; a host gets one part to mount. The author
(2026-11-26), on its first iteration: "make it more compact (with the 'scrubber' being expandable) and use the top left
corner instead"; "maybe we make this configurable instead? or just keep the scrubber just in the story card?"; "should
prolly not show it at all for things that don't have the animation".

- **Where, one place at a time** (`viewerSpec.playback.place`, default `auto`): while the Story card is open the bar is
  the card's step row, under its title (never its footer: the audio bar's); otherwise the stage's **top-left corner**
  (a closed card, an embedded viewer, a trajectory's frames). Why `auto`: the step buttons sit beside the text they
  step (proximity), the canvas stays clear while a story is read, and a story stays playable with its card closed; two
  bars for one story would be two answers to "where do I press". **The alternative**, the author's other option:
  `card`, the bar only in the Story card (a closed card: no bar; the keys still step); and `stage`, only the corner (the
  card then has no step row). `off`: a host's own (its own `PlaybackBar` over the same models).
- **The corner**: 12 px in from the stage's top left (`--msui-space-3`), clear of the bottom row (status, selection
  bar, toolbar), the axes and the scale line (the bottom left), the hover label and a floating stage pane (the top
  right); it grows to the right, so what comes and goes never moves the step buttons. On a phone the same corner of
  the canvas above the sheet; the bar never wider than the stage less its insets.
- **Compact by default, the scrubber folded**: collapsed, the bar is its step controls (Previous, Play / Pause, Next,
  where it is: "3 / 8") and **one control, the animation** (`film`), only on a step that has one. A press (or Enter /
  Space on it) unfolds the animation's part after it: the scrubber, the time, the animation's button; pressed again it
  folds (one name, "Animation scrubber", its state `aria-expanded`; Space and Enter on a focused control are its own,
  never the canvas's keys). While the animation plays folded, the control shows its progress as a hairline under its
  icon, so a folded bar still says something plays. The choice is the person's, kept per viewer in the `layout` store
  (`playback.expanded`), never in a session or a snapshot. Why folded: most stories are read step by step; the
  scrubber is for the few who rewatch, and a corner over the canvas should cover little (`viewerSpec.playback.expanded`
  sets the default).
- **Two plays, told apart by place and glyph**: the step controls' Play (▶) plays the story (a step shows for its
  duration, its animation plays on show when it autoplays); the animation's button (▶ in a circle) plays
  the step's animation from the scrubber's place ("Play the animation from here"), from the start at its end ("Replay
  the animation"), Pause while it plays. Pause on either stops all that plays (`snapshot.stop`). Why the circle:
  the same ▶ twice read as one button (the author: "we should use a different icon, like 'rewind' or something"). The turned arrow is its sign at the end only: on an
  animation not played yet it said "again".
- **States**: none (one step and no animation, one frame: no bar, EC-110); idle (Play); playing (Pause: the stop always
  in view, ux-principles.md 10); at the end (Replay); looping (the loop mark, the scrubber wraps); **a step with no
  animation: nothing of the animation's** (no control, no scrubber; `viewerSpec.playback.keepClip` off), the step
  controls stay put because the bar grows from its left edge. A story of one step with an animation: the animation's
  control only, unfolded.
- **The loop** is the story's (the transition's `loop`): a mark while it loops, never a dead toggle. A toggle (a
  viewing override) where the model offers one (`viewerSpec.playback.loopToggle`; the plugin offers none yet,
  `packages/struct/TODO.md`).
- **The scrubber** (matrix row): drag seeks once a frame and stops what plays (the person took over); a press on the
  track goes there; ← → a step (the animation's frame; one model), Page Up / Down a tenth, Home / End the ends. Viewing:
  `snapshot.seek { time }` (`trajectory.set-frame` for frames), no undo step. A hundred thousand frames: a pixel is a
  fraction of the track, the label exact. Frames have no fold: the scrubber is the bar.
- **Said and told**: the scrubber's tooltip is the step's title (full) or the time and the loop (compact; frames: the
  frame); its value says "looping" while it loops. The position takes the focus (its tooltip the title) and is a polite
  live region: "Step 3 of 8: Ligand" on each move. The animation control's tooltip says what a press does ("Show the
  animation's scrubber", "Hide the animation's scrubber").
- **Keys**: the bar's own (Tab to each part, Space / Enter presses, the scrubber's keys above), and, on the canvas,
  the story's keys, commands with keys in the one keymap (commands.md, Keys): ← → the previous and next step
  (`snapshot.previous`, `.next`), Space play or pause (`snapshot.toggle-play`: what plays stops; else the story, or a
  one-step story's animation), `,` and `.` the animation a frame back and forward (`snapshot.frame-back`,
  `.frame-forward`). The snapshots feature owns them (each its command's `shortcut`, scope `canvas`); they are changed,
  added or taken away as every key is, through `core.behavior.keys`'s table (a host's `update`, a person's remap);
  on, as the keys table says. Why command keys and not a key behavior of the feature's own: a key behavior in a
  nearer scope takes its keys before the keymap and is reported as shadowing it (EC-383), and Help lists the keymap;
  one table keeps every key in one place.
- **Sizes**: a floating pill as the toolbar is (rounded, raised: visual-language.md B7), its targets a row high
  (24 px); unfolded at most 448 px wide (`--msui-playback-width`), the scrubber at least 64 px. Narrower: the time goes
  under 360 px of bar, the position and the loop mark under 280 px; the buttons and the scrubber never.
- **Layouts** (`viewerSpec.playback.layout`, the unfolded part): `full`, every part; `compact`, no time and no loop mark
  (the scrubber's value text and tooltip say them). Compact under `layout.compactBelowPx`.
- **Motion**: it enters as what floats does (base, eases out; cut under reduced motion); the fold opens with the
  disclosure's motion (cut under reduced motion); the progress runs linear (a progress); a scrub follows the pointer,
  never eased. A clip under reduced motion does not autoplay (`viewerSpec.playback.autoplayReducedMotion`, through the
  story's `setAutoplay`); Play still plays it.
- **The trajectory's chip rule stays**: while its frame row is on screen, a chip in the bottom row; otherwise this bar
  in the corner. A story and frames at once: the story's bar; the frames keep their chip.

Binds `plugin.models.snapshots` (`steps`, `current`, `playing`, `transitionPlaying`, `transitionTime`,
`transitionDuration`, `transitionLoop`, `transitionFrameMs`), `plugin.models.settings` (`layout`: `playback.expanded`);
runs `snapshot.previous`, `.next`, `.apply`, `.play`, `.stop`, `.seek`, `.play-transition { from }`, `settings.set`
(the fold). Frames: `trajectory.*`, `particles.*` (their slices).

```
the corner, folded        ┌──────────────────────┐
                          │ ‹  ▶  ›  3 / 8 │ 🎞  │   🎞: the animation (only on a step with one)
                          └──────────────────────┘
unfolded                  ┌──────────────────────────────────────────────┐
                          │ ‹  ▶  ›  3 / 8 │ 🎞 ━━━━●━━━━━ 0.4 / 2.0 s ⟲ │   ⟲: play from here, replay at the end
                          └──────────────────────────────────────────────┘
a step without one        ┌────────────────┐
                          │ ‹  ▶  ›  3 / 8 │
                          └────────────────┘
```

**Defaults**: a story without animations: the step controls only; one step with one: the animation's control and its
part, unfolded; empty: no bar; the Story card open: the bar is its step row, the corner empty. Dark: the bar is chrome,
its ink the canvas's (stage). **Mock**: `UI/Components/Playback bar` (Folded, NoAnimation, InCard, Full, Compact,
States, Frames, InStage, InStagePhone); bound in `Struct*/Viewer/MolViewSpec stories` (Animation in the card, Animation
in the corner, MOTM1).

### Home (optional)

Shows (F-HOME-1, F-LOAD-1 to F-LOAD-9): the current session as one line while something is loaded ("1CBS · 3,624 atoms"; nothing loaded, no line: the
load actions are the empty state), with
Clear only while something is loaded (no confirm: Undo, ux-principles.md 4); no Open or Save buttons of its own (opening
is the actions below; saving is a file action, mod+S, in the command menu); the annotation offer line (F-LOAD-12); then
**every load action the composition has, each a well titled by its action with its one-line description muted after the
title** (the first open, the others folded): Download structure (ids with the source, its other params as the form's own
groups, never a bold sub-fold), Open files (a picker and a drop target, the readable formats in its tooltip), Download
density, Download file (a URL), Load trajectory, Download (string or binary data), then
extensions' actions (G3D, Zenodo, remote states): the list is the registry's `data.load-*` and the extensions' import
entries, not a fixed set (the author: "in general we should show the actions that are already present"); MolViewSpec
and SeqViewSpec are formats of Open files, Download file and Download, not wells of their own (`data.load-mvs` and
`data.load-svs` stay for a host and the command menu); a footer
"Search every command ⌘K". Binds `data.load-*`, `session.open` (mod+O), `session.clear`, `plugin.models.session`. On an
empty viewer the entry field has the focus, so opening an entry is two steps (ux-principles.md, Core tasks). A load
started here, when Home is still open, opens Scene (F-HOME-3). No recent files: Home lists what can be loaded, not
what was (the command menu's Recent is the command manager's own). An entry already loaded is not loaded again: the
result's status line says so with **Load a copy** (`data.load-entry { …, copy: true }`).

```
┌ Home ────────────────────┐
│     ✦ Mol*  (glass)      │
│ ▾ Download structure  Lo…│
│   Source       [ PDB   ▾]│
│   Ids          [ 1cbs   ]│
│   ▸ Provider             │   the form's own groups (ParamsForm),
│   ▸ Options              │   never a bold sub-fold
│                 Download │   the well's footer: its one action
│ › Open files  Structure… │
│ › Download density  Lo…  │
│ › Download file  Load …  │
│ › Load trajectory  Lo…   │
│ › Zenodo                 │
│ Search every command ⌘K  │
└──────────────────────────┘
```

**Defaults**: empty as above; a load in flight shows the button busy and, past the task delay, the task with Cancel in
the status line; a failed load is posted to the status line with its hint and Retry, and the well keeps its height
(visual-language.md, B9; EC-51, EC-52); only a check on what is typed, before anything runs, stays at the field ("Enter
an entry id."). Narrow: the sheet, the first action open. **Mock**: `Viewer/Home` (the mock retired).

### Scene (core): the tree and the inspector

Shows (F-SCENE-1 to F-SCENE-9, F-STRUCT-_, F-COMP-_, F-REPR-1 to F-REPR-3, F-LOOK-1): a toolbar under the header with
**Preset** and **Styles** (icon and word; each opens the command menu at its group, `structure.apply-preset` and
`structure.apply-style`, for the picked structure or all; ux-principles.md 3), then, at its end, **Search** (the filter
field opens in the toolbar's place) and **Component options** (a gear: the look defaults of F-LOOK-1, hydrogens, visual
quality, ignore light, solid surface, material, clip objects, non-covalent interactions, interior, animation, as a
params form in a popover under the toolbar, `look.set`); then one virtual tree: each structure with its trajectory row
(when it has frames), Entities (lazy; its leaves a polymer's chains, a ligand's or glycan's residues per instance,
label and auth ids both where they differ, `HEM 508 | B [auth A]`, a saccharide with its SNFG symbol), Sequence, Components (each with its representations), Other (unit cell, density
streaming, extension rows); then Volumes, Particles, Shapes, Measurements. A row: icon, label, its facts muted on the
label's line (one line, cut; visual-language.md, B6), the eye, "…"; a dot when it carries its own look. Below, a hairline apart (the shell's), the inspector of the picked row at a fixed height: header (title,
renamable for components; its kind muted; eye), facts, the quick section (the type strip at full width and the color
swatches, each under a caption naming its value; opacity, size), the full form (a select per choice with its params
button), contributed sections.

Binds `plugin.models.scene` (the tree as data: nodes, labels, facts, visibility), `plugin.models.hover` (row hover),
commands `structure.*`, `component.*`, `representation.*`, `contents.*`, `volume.*`, `look.*`, `focus.set`.

```
┌ Scene ───────────────────────────┐      crowded: mesoscale, 2,000 chains
│ ⧉ Preset  🖌 Styles          ⌕ ⚙ │      ┌──────────────────────────────┐
│ ▾ 1CBS  3,624 atoms · 2 c 👁  …  │      │ ▾ HIV capsid  41 entities ·… │
│   ▸ Entities                     │      │   ▾ Entities                 │
│   ▸ Sequence  3 tracks · auto 👁 │      │     ● capsid protein   1,152 │
│   ▾ Components               …   │      │     ● … 7 more               │
│     Polymer              👁  …   │      │     Show all (41)            │
│       Cartoon · Chain ID 👁  …   │      │   ▸ Components               │
│     Ligand REA           👁  …   │      └──────────────────────────────┘
│       Ball & stick · Elem 👁 …   │      same names
│   ▸ Other                        │      │ ▾ 1CBS                 👁 … │
│ ▸ Measurements (2)        👁     │      │ ▾ 1CBS (2) · Assembly 1 👁 … │
├──────────────────────────────────┤
│ Polymer         Representation 👁│      long names cut: "Cellular retinoic…"
│ Type  Cartoon                    │      with the full name as the tooltip
│ [▣ | ▢ | ▢ | ▢ | ▢ ]             │      the inspector: visual-language.md, Defaults
│ Color  Chain ID                  │
│ ▓▓ ▓▓ ▓▓ ▓▓ ◙                    │
│ Opacity  ━━━━━━━━━━━━●     100 % │
│ Size     ━━━━━●━━━━━━     1.00 × │
│ Type          Cartoon     ▾  ⚙   │
│ Color theme   Chain ID    ▾  ⚙   │
│ Size theme    Uniform     ▾  ⚙   │
└──────────────────────────────────┘
```

**The structure menu** ("…" on a structure row): Preset (the preset registry, the menu's captions the presets' groups,
each row with a schematic thumbnail (one per preset, presets.md) and its description, whole in the menu's detail line
under the list while its row shows a count or cuts it (never a tooltip over the canvas, where the preview draws); a
pure preset previews on hover after the preset manager's browse delay, built as applying builds it (the type's look at
the quality applied; coarse only past a size gate, never a cartoon's trace), a wrapped one (an engine preset, presets.md, A3) shows its thumbnail and description only; one mode for every row,
`keep-mine` by default, its toggle always shown (a group's shared args are static); a preset with params applies
at its defaults and its form opens in the inspector, with Apply again), the hierarchy presets as rows of their own (All
models, Unit cell, …: they change what is built, not the look, so they are not in Preset), Assembly, Crystal symmetry,
Stream density, extensions' offers, Save look as preset (its description lists what it keeps, as written), Move…,
Reset transform, Remove (F-STRUCT-1, F-STRUCT-5). Saved presets are removed and exported in Settings › Storage. **Story**:
`Viewer/Looks`.

**Defaults**: empty: "Nothing loaded. Open Home or drop a file here." with the Home command; a search with no match:
"Nothing matches 'xyz'." with Clear. Loading lazy contents: a Loading row in place (EC-36). Crowded: first eight
(configurable: `viewerSpec.scene.showAllAfter`) children and Show all (N) (EC-35), which stays open after a search;
the tree is virtual (`@molstar/ui`'s `Tree`: one chevron, 12 px a level). Same names (EC-32, EC-33)
and long names (EC-31) as sketched. A type change re-renders the form in place, focus on the type strip (EC-38). An
inspector edit is never overwritten mid-edit (EC-42); a picked node that goes closes the inspector (EC-37). Narrow: the
inspector becomes a section under the row in the sheet. Dark: the color tiles keep their colors on a raised surface.
**Mock**: `Viewer/Scene` (the mock retired) (one structure; mesoscale; same names; lazy expand; type change; an extension row with a fetch).

#### The inspector's form

The inspector edits the picked node with the one form and editor registry ([commands.md](commands.md), Parameter UI
everywhere); it draws no control of its own. From the top:

- **Identity**: the title names the node the inspector is for (a representation: its component, "Polymer"), its kind
  muted on the header's right ("Representation"), then the eye; the current type and theme are named once, by their
  captions below (visual-language.md, B3).
- **The quick section**, from the node's providers' quick views: a representation's type strip (the common types,
  `viewerSpec.inspector.commonTypes`, a full-width strip of equal segments, large icons, the current one raised) under a
  caption naming the current type ("Type **Cartoon**"); its color theme's swatches (the common themes,
  `viewerSpec.inspector.commonThemes`, the picked one ringed, a single-color theme dotted; each painted with what it
  applies to what the node draws: a table's categories as bands, Element symbol its present elements' colors, a
  scale as a gradient) under "Color **Chain ID**";
  then opacity and size as sliders with their value and unit on the trailing column (visual-language.md, B1). The strip
  and the swatches are shortcuts: a type or theme without one is still named by its caption and picked in the full form.
  An extension's theme or representation shows its own quick view here (the confidence theme: its fixed bands as a
  legend); one without shows its name and the generic summary. With several structures, a type or theme that applies
  to some of them is listed and marked "Applies to some" (its tooltip names them); one that applies to none is absent
  (themes.md; the form's per-choice `when`).
- **The full form**, the regular params form: a select per choice (Type, Color theme, Size theme) listing every type or
  theme, a params button beside each that opens that choice's own params in place under its row (drawn by its provider's
  editor if it has one, else the generic form); no fold of its own, no "N changed". Nested groups fold inline two levels
  deep; past two levels a group opens as a page within the fold with a back row (EC-251). A param no editor claims shows
  its value read-only with "Edit in …" naming where it is edited (EC-248).
- **Contributed sections** (the Inspector section place, [extensions.md](extensions.md)).

Every change runs the node kind's update command with the changed path: a slider coalesces to one undo step at release,
a mapped switch (type, theme) keeps what carries over and re-renders in place with the focus on the switch (EC-38,
EC-249). An edit in flight wins over a change from elsewhere until it is applied or dropped (EC-42).

```
┌ Polymer ────── Representation 👁 ┐    a theme from an extension, with its own quick view
│ Type  Cartoon                     │    ┌──────────────────────────────────┐
│ [▣ | ▢ | ▢ | ▢ | ▢ ]              │    │ Polymer        Representation 👁 │
│ Color  Chain ID                   │    │ Color  Confidence                │
│ ▓▓ ▓▓ ▓▓ ▓▓ ◙                     │    │ ▓▓ ▓▓ ▓▓ ▓▓ ◙                    │
│ Opacity  ━━━━━━━━━━━━●     100 %  │    │ ▇ >90 ▇ 70–90 ▇ 50–70 ▇ <50      │
│ Type         Cartoon      ▾  ⚙̲    │    │ Color theme   Confidence ▾  ⚙    │
│   Quality      Auto ▾             │    │   (fixed bands, no params)       │
│   Aspect ratio ●──────── 5.0      │    └──────────────────────────────────┘
│ Color theme  Chain ID     ▾  ⚙̲    │    no editor claims a param: its value, read-only,
│   Palette      Many distinct ▾    │    "Edit in Measurements ›"
│ Size theme   Uniform      ▾  ⚙    │
└───────────────────────────────────┘
```

**Mock**: `Viewer/Scene` (the mock retired) (its inspector: a cartoon's full options, switching type, an extension theme, deep nesting at the
narrow width) and `Struct*/Viewer/Design/Patterns/Inspector` (the order, a level's color tile opening the picker).

### Selection (optional): the selection and what you do with it

The author (playing the mocks): "combine the "selections" with the actions on them". One panel: what is selected on top,
then what to do with it, each action acting on the selection as its target (F-SEL-11, F-REPR-5, F-MEAS-_, F-SUP-_,
F-CLIP-2, F-MOVE-1, F-SEL-17).

- **The summary** (the head block): what is selected in Mol\* words by kind ("8 residues · 64 atoms", "REA 200 | A", "2
  residues · 14 volume cells · 1 shape"), a line per structure, then per node of another kind (the first three named, the rest counted; `viewerSpec.selection.summary.namedStructures`), Focus and Clear. Its menu
  (…) holds the history ("Previous selection", the earlier ones by summary: `selection.previous`, `selection.restore
  { index }`), the named selections (Apply, Save as…, Remove; saving under a name already used replaces it, a commit
  Undo takes back) and Subtract from every component; the common actions (Select all, Invert, Expand to, Around) are
  a row of buttons under the summary (SELECTION-2, 2026-11-26: the "…" carried too much), so the body stays the
  sections. Named
  selections are offered in three places: this menu, the target field's completions and the command menu's Select
  group. Empty: the hint by mode, in Interact mode "Clicks on the canvas focus now. Switch to Select to pick atoms and
  residues, or pick residues in the sequence." with **Select on the canvas** (switches the mode), in Select mode one
  line, "Click to add, click again to remove, Shift+click a range; or type a target (⌘K)." (SELECT-3, 2026-11-27: Select
  mode adds and toggles, v5's). A color applied to the selection shows at once: the status says what was colored
  ("Colored 8 residues", Undo) and the selection's mark turns to an outline so the color reads; the mark's tint takes a
  hue apart from what the selection is drawn in (plugin › Selection › Marks).
- **The actions**, folded sections in this order, each with its form and one Apply (its command with
  `target: selection`), shown greyed with the reason when nothing is selected or the need is unmet:
  - **Color, transparency, glow**: a strip of words, Color | Transparency | Glow | Material (no caption: the section's
    title names it, visual-language.md B1), the value, Apply; below, the style layers already applied
    (`plugin.models.looks.layers(structure)`: swatch, where, value, remove; Clear all). Color runs `representation.color { target,
    color }`, the same sentence as the bar's, compiled into a color layer; the other kinds run `representation.add-layer
    { kind }`. A second value of one kind on the same place replaces that layer; layers of other kinds stack.
  - **Show as**: the representation types as the type strip, Add or Replace on the selection.
  - **Make a component**: a name (from the selection's words), a type (none allowed), Add.
  - **Measure and label**: Prism's, iterated (SELECTION-2, 2026-11-26, the author: "click the type of measurement and
    it directly adds it"; "i should be able to edit it (its properties)"): the points (the atoms or parts picked, in the
    order added, F-SEL-12), numbered, each the residue's name with its numbers and chain and its structure, dragged by
    a grip, with the measure tool's toggle in their header (no button in the body); a row per kind saying what it takes
    ("points 2–3", "needs 4 points", "of the selection"), greyed with why, a click adds it (one step; no Add); the
    measurements made with their value and points, each its "…" (its own options: label text, colors, line width, text
    size, the unit; Hide, Focus, Remove); the options for every measurement in a fold.
  - **Clipping**: Prism's (CLIPPING, 2026-11-26), rebuilt from the core tasks (CLIPPING-2, 2026-11-27: the author kept
    it as built, provisional, "we will be iterating on this anyway with the volumes"; CLIPPING-3, 2026-11-29):
    - **Cut: the kinds, a row each, a press adds** (Measure's shape, no + Add): Front away (a plane through the
      selection facing you), Slab (a box 12 Å deep keeping its inside, `clipping.add { place: 'slab' }`), Around it (a
      sphere keeping what is within 6 Å, `place: 'around'`; needs a selection). Why: a ligand's pocket, a slab through
      an assembly and the front half off for a figure were four to six presses each (add, shape, flip, sizes); now one
      after the selection. `place` is a small amendment to the frozen `clipping.add` (`config.clipping.placement.slab`,
      `.around`).
    - **Slab is one box**, not two planes. Why: one cut, one row, its depth one knob; two planes would be two rows that
      move apart (still reachable: Front away twice, one flipped).
    - **New cuts** (a fold while something is selected): Representations, what they go through (the types the
      selection is drawn as), and Keep whole, on by default only for a small selection (up to
      `config.clipping.keepWholeMaxAtoms`, 300: a ligand, a few residues), never for Around it. Why: a chain kept whole
      leaves the cut nothing to cut, and Around keeps its inside already; the kinds' hints say when it is on.
    - **One representations field** wherever a list of representations is picked (New cuts, a cut's own, Color's):
      closed, a summary ("Cartoon, Ball & Stick", "3 of 7", "All representations"); open, a checklist with All and None
      (two buttons), a search past five, the options by their names, never ids: New cuts' and Color's types by the
      registry's names, a cut's own representations by theirs ("Ball & Stick of Ligand").
      Why: the author (2026-11-27, of Through's chips): they "might not work very well if there are many
      representations; and also missing select none/all options".
    - **The handles live with the section**: shown only while it is (open, its panel showing, its tab on) with an active
      cut; folded, another section, another tab, the panel closed: the clip tool ends, the cut stays; shown again, the
      cut active before gets its handles back. Esc, Done or another tool ends it for good. Why: handles left over a
      canvas whose editor is closed claim its clicks with nothing saying why.
    - **The editor**: the shape strip, the flip, its one size unfolded (a sphere's or cylinder's diameter, a box's
      depth, a cone's half-angle; a plane none), its Representations, then folds: Kept whole, Position and size, In the
      scene. Why the size unfolded: a size by number without opening Position and size; the drag is the handles'.
    - **Settings › Ghost stays a look** (saved, undone, exported, shown with the section closed); the handles' own
      translucent body and a drag's ghosts go with the handles. Why: a ghost shown only while editing would make a
      figure with it impossible.
    - Clip this… and Slab through this… in Scene's row menus.
  - **Move**: Prism's (MOVE, 2026-11-26: "the move section also needs the same treatment"): the models that can be
    moved, the one shown with Move by hand (its handles: Blender's gizmo at a fixed size on screen, a drag previewed
    and committed once), its pose as numbers (position, turn axis and angle: v5's transform), Reset, Done; Move… in
    Scene's row menus.
  - **Superpose** (two or more structures): the methods (each greyed with why), what each structure contributes picked
    per method (by chains and TM-align a chain of its list, by ligands a ligand, each with the selection or Leave out;
    by atoms the atom picks paired in order, shown as pairs, with "3 atoms in 1CBS, 2 in 1TQN" while they differ; by
    database its SIFTS mapping) and its reason; the reference is a select over the structures taking part, the first by
    default (`viewerSpec.selection.superposeReference`); past five structures the list scrolls inside the section.
  - **Focus**: Focus, Keep this view (`focus.keep`).
  - Extensions' sections (the "Selection section" place).
- **The selection bar** over the canvas stays the quick subset (Color, Show as, Hide, Clear, the summary as a menu); its
  Color opens this panel with the Color section expanded (`view.show-section`), Show as the command menu at its group,
  the summary menu's "Make a component…", "Measure…" and "Clip…" their sections here, and "More in Selection" this
  panel.

Binds `plugin.models.selection` (the summary, mode, last picked, `history`, `named`), `plugin.models.focus`,
`plugin.models.looks`, commands `selection.*`, `representation.color`, `representation.add-layer`,
`representation.set`, `component.add`, `measurement.*`, `clipping.*`, `superposition.*`, `focus.*`.

```
┌ Selection ─────────────────────── … ┐   empty, Interact mode
│ 8 residues · 64 atoms               │   ┌──────────────────────────────────┐
│ 1CBS  A 10–17                       │   │ Nothing selected                 │
│ Focus   Clear                       │   │ Clicks on the canvas focus now.  │
├─────────────────────────────────────┤   │ Switch to Select to pick atoms   │
│ ▾ Color, transparency, glow         │   │ and residues, or pick residues   │
│   [Color | Transp. | Glow | Mat.]   │   │ in the sequence.                 │
│   Color    ■ 224 82 58              │   │ ⌖ Select on the canvas           │
│                             Apply   │   └──────────────────────────────────┘
│   ■ A 10–17        red          ✕   │
│ ▸ Show as                           │
│ ▸ Make a component                  │
│ ▸ Measure and label                 │
│ ▸ Clipping                          │
│ ▸ Superpose                         │
│ ▸ Focus                             │
└─────────────────────────────────────┘
```

**Defaults**: as sketched; sections flat with a chevron, one open at a time by default (`viewerSpec.selection.oneOpen`);
a section whose need is unmet says what to select ("A distance needs 2 atoms, 1 picked", EC-90; "5 chains: select one",
EC-93); across structures the first three named, the rest counted ("and 4 more structures", EC-72); lists past the section's height scroll inside; Restore after a
clear (A5, EC-340 and the bar). **Mock**: `Viewer/Selection` (the mock retired) (empty in both modes, selected with Color applied, the
summary's menu with history and named selections, measure flow, superpose reasons, many layers, cleared and restored,
narrow).

### Focus and measurements

Focus is a Scene group beside the measurements' (the author, 2026-11-26: "the focus should be part of the 'scene' ...
to have a 'focus' category there"; it replaces "Focus has no panel"). It holds the focused part and nothing else by
default (the author, 2026-11-26: "the focus menu is prolly too overcomplicated"): present while something is focused or
was, the focused part its first row (named by what focused it; Frame again on a click, Keep this view, Unfocus), picked,
Scene's inspector holds the focus's options (radius, interactions, framing: `focus.set` of the same target) and the
surroundings' drawing; under it a closed **Recent** fold of a few recent foci, same names told apart as copies are (Focus again). What is
focused is picked where it is listed (the author: "focusing should happen from the 'entities' subtree"): an Entities
row's Focus or a double-click (an entity, a chain, a ligand's or glycan's residue; Add to the focus while focused), and
the canvas. Unfocus is also on the bar,
Focus again… in the palette (F-FOCUS-1 to F-FOCUS-3); the Selection panel's Focus section stays the action on the
selection and says where the options are. Focus is transient, so the bar offers **Keep this view** while focused (`focus.keep`): the focused residue and its surroundings
become a component with the focus look, a commit a session keeps (F-FOCUS-8; EC-186). Saving a session while focused
says once that focus is not saved, with Keep this view as the action. Measurements are made with the Measure tool (Stage
chrome, Tools) or from the selection's Measure section, and live in Scene (their group: eye, style, remove) (F-MEAS-1 to
F-MEAS-4); the labels in 3D follow the measurement options. **Mock**: part of `Viewer/Selection` (the mock retired).

### Trajectory (optional with the trajectory feature)

The frame row first under a structure with frames ("Model 3 of 10", scrubber, previous, next, play), its inspector
(mode: `trajectory.set-options { mode }`, seconds per pass, the periodic box menu), the bar in the stage's bottom row
(F-TRAJ-1 to F-TRAJ-5). Binds `trajectory.*`. One frame request in flight, the latest wins (EC-111). An ensemble shown
whole (the structure menu's All models, EC-349) is one group row; the sequence band's hover lights the shown model only.
**Defaults**: one frame: no row (EC-110); a hundred thousand frames: the scrubber by fraction, the label exact.
**Mock**: `Viewer/Sequence` (the mock retired: its Trajectory and NMR models stories, the row on screen and off,
playing). The bar's mode and periodic box menu sit in `TimelineRow`'s `actions`; the frame row's inspector holds
Mode, Seconds per pass and the periodic box.

### Volume controls (optional with the volume feature)

A volume is a node of the scene tree and each of its representations a node under it (the author: "different volume
should just be different nodes in the scene tree"): a representation row is its type, its level in the shared unit, its
color as a mark, the eye and "…"; a volume's "…" adds a representation (Isosurface, Direct volume, Slice, Dot). A
streamed density is its structure's Density node with a node a channel under it (2Fo-Fc, Fo-Fc(+ve), Fo-Fc(−ve), as
v5's channels; EM); the Density row stays while streaming is offered, off or failed, so its eye can turn it on again. The picked
volume's inspector: its facts as one muted line (grid, voxel size, σ), and for a streamed channel where it streams from.
The picked representation's inspector follows the inspector's pattern (visual-language.md, B3: the often used controls
up, the form below): the title is its type (a representation has no name of its own) and its kind with the eye; the
**quick section**, as a structure's representation has it: Show as (a type strip with icons: Isosurface, Direct volume,
Slice, Dot; a type change keeps the focus on the strip, EC-38), the color swatches and Opacity; for a slice its plane,
Axis (X | Y | Z, a strip of words under its caption) and Position (a slider and a field, of the grid's planes along that
axis: the author, "volume slice should get controls to select the axis and a slider for the axis position"; grid mode
only, a frame or plane slice is placed by its form); then its level (the histogram with its marker and the volume's
other levels as quiet markers, σ | map units, and the level row: the color tile, which opens the color picker in place,
the name, the value in the other unit and a field in this one; negative levels enclose below), or for a direct volume
the transfer function editor with its palettes: once set, its colors color the volume (Volume Value until then), its
points kept inline in the session; then the full form (Type, Color theme, Size theme, each with its params button: the
author, "i am again missing the full params"). `volume.add-representation { volume, type }` is the volume's "…".
Density's inspector is the streaming form (F-VOL-1 to F-VOL-6): the Density row's eye turns streaming on and off
(`volume.set-streaming { on }`, Retry after a failure is `{ retry: true }`); a changed request (a radius, a detail, a
channel) keeps the shown density until the new one arrives. Its defaults: X-ray two channels, 2Fo-Fc one isosurface at
1.5 σ and Fo-Fc two at ±3 σ (green, red); EM one channel at the entry's recommended level (the engine's default when
the entry gives none); radius 5 Å (0 to 50) and detail 3 (0 to the server's levels), each a
`config.volume.streaming.*` item. Binds `volume.*`.

```
│ ▾ EMD-1832  80 × 100 × 144 · 0.96 Å   │
│   ◎ Isosurface 1.50 σ             ■   │
│   ▤ Slice 1.79 σ                  ■   │
│ Slice                Volume rep.  👁   │
│ [ ◎ | ▣ | ▤ | ∴ ]   Show as, icons    │
│ ▓▓ ▓▓ ▓▓ ◙          Color             │
│ Opacity  ━━━━━━━━━━━●         100 %   │
│ Axis X   [ X | Y | Z ]                 │
│ Position ━━━●━━━━━━━  [ 40 ] of 80     │
│ ▁▂▅█▇▅▃▂▁▁▁ ¦ ¦ histogram (log) σ | abs │
│ ■ Slice 0.572             [ 1.79 ] σ   │
│ Type [Slice ▾] ⚙  Color theme [Uniform ▾] ⚙ │
```

**Defaults**: streamed density before it arrives: the histogram's place says "Waiting for density" (EC-116); a stream
that fails marks the Density row (its facts say why) and posts once to the status line with Retry; a drag is one step
(EC-134). **Story**: `Viewer/Volume` (the mock retired) (a map with an isosurface and a slice, a direct volume, streamed
X-ray density, an EM map, narrow).

### Particles (optional with the particles feature)

A particle list is a root row of the scene tree after the volumes (scene-model.md, Particle lists): its icon, its label
(the file's name, renamable), its facts on the label's line ("12,480 particles · 1 target"; a list drawn by tiles "1.2 M
drawn of 48 M": the tile count is a fact in its inspector, not on the row), the eye and "…" (Add representation ›
Spacefill, Orientation (only for a list with orientations), Fibers, Target (greyed with why: no fibers; no targets, or
none set yet); Focus; Move; Remove).
Under it, in order: the frame row when it has frames (as a structure's trajectory row: "Frame 3 of 40", scrubber,
previous, next, play: F-PART-4), each representation as a row (its type as the label, its color theme as the facts, its
uniform color as a mark, the eye, "…" with Remove; a Target row carries the warning mark of a failed target, EC-373), and the Unit cell row when it has a cell (eye; its inspector color
and opacity; a list without a box has none). Binds `models.particles`, `particles.*`.

**The list's inspector** follows the inspector's pattern (visual-language.md, B3): identity (the list's name, its kind
"Particles", the eye); its facts as plain rows (Particles, Format, Orientations, Entities, Compartments, Fibers, each
only when it has some, each attribute's range, Cell; F-PART-8); the quick section: **Targets**, each target a row (its
name, its source muted: "from the file", "4V4Q · PDB", "ribosome.pdb"; a spinner while it loads, a warning mark when it
failed and its line why, "Not read from 4V4Q · PDB", the issue in the tooltip) and under them the picked target's source: a field for a PDB id or a URL with Set, and Open
file… (`particles.set-targets`; F-PART-2): the control a person reaches for first. The targets are facts of the list,
never scene rows (rows would crowd the tree; a target is acted on through its list). A list with one target shows only
the source field, and names the target by its source once set ("4V4Q"), since a list of picks is drawn as
spheres until its target is set; then the full form: the **source form** (the format's read params, the one form:
`particles.set-source`, a change reads the list again as one step; F-PART-7), and for a list read by tiles its
**tiles** (follow the camera, particles per step, the cap drawn, occlusion: `particles.set-tiles`; F-PART-10); for a
list with frames its **playback** (mode, seconds per pass: `particles.set-options`), as a structure's.

**A representation's inspector** is a structure representation's (B3): the title is its list's name (a representation
has no name of its own), its kind "Particle representation" with the eye; the quick section: the type strip (Spacefill,
Orientation, Fibers, Target, with icons; Orientation is listed only for a list with orientations, a list without does
not list it, not greyed; another type the list cannot have is disabled with why: "No fibers in this list", EC-375), the color swatches (the common particle themes, `viewerSpec.inspector.particles.commonThemes`: a
single-color theme dotted, opening the picker in place), Opacity and Size (the size theme's scale); then the full form
(Type, Color theme, Size theme, each with its params button: the engine's params, a Target's structure, volume and
shape groups among them). An attribute theme's quick view is its column and its range as a legend.

```
│ ▾ run_data.star  12,480 particles · 1 t 👁 … │
│     ⦿ Spacefill  Particle index      👁  … │
│     ⦿ Target  Entity                 👁  … │
│     ▢ Unit cell                      👁    │
│ run_data.star             Particles 👁 │
│ Particles      12,480                  │
│ Orientations   yes                     │
│ class          1 – 4                   │
│ Target                                 │
│ 4V4Q  [ PDB id or URL ] Set  Open file…│
│ Tomograms   [TS_01 ▾]                  │
│ Pixel size  [ 0 ] Å   (from the file)  │
│ Particle radius [ 0 ] Å                │
```

**Defaults**: a list's representations at load are the format's: tomogram picks Spacefill and the unit cell;
assemblies, Simularium and packs Target where targets resolve, Spacefill for the rest, and Fibers; colored by what the
list carries (hierarchy, entity, compartment, else index; F-PART-6). Loading: the row's Loading state until the list is
read, a target's spinner on its line until it is. A huge list (EC-374): the row's facts say what is drawn of how many,
coarse first; the inspector's facts hold the tile count and the tiles' form shows what is in view, loaded and drawn. A
failed target (EC-373): its line says why with a warning mark (the issue in the tooltip), the list's row and its Target
representation's row carry the mark too, its particles stay spheres, and the failure is posted once to the
status line with Retry and Show. Frames: the row and the canvas bar as a trajectory's (F-TRAJ-3: a chip while the row is
on screen, the full bar otherwise). Narrow: the strip steps down to `md`, the target's field takes the row and its
buttons wrap under it. **Story**: `Viewer/Particles` (the mock retired) (a list of picks with its target, a failed target, a
trajectory's frames, a list read by tiles, narrow). A target given a source has "Back to the file's" on its line. A
list's name is not yet renamable: the engine's list has no label param to write.

### Snapshots (optional) and the Story card

Snapshots tab (F-SNAP-1 to F-SNAP-6): Add, with what it includes as a standing choice beside it (a menu on the button:
data, scene, camera by default, `config.snapshot.include`, session.md), numbered rows in two views (styles section 8.5), switched
by an icon-only `Segmented` at the toolbar's end and kept in the viewer's `layout` store (never in a session or a
snapshot): **compact** (the default) one line a snapshot, its name, `#key` and first line of the description, no
picture, the slot kept empty so every name starts on one column; **expanded** `ViewRow` `lg`, the thumbnail 64 × 44 in
the media slot, the name over `#key` · first line (a picture is optional: a snapshot without one keeps its space, the
names still on one column). Why: at 16 px a thumbnail cannot be read; a list of pictures is read by its pictures. In
both, click or Enter applies, a Retake snapshot button (the current scene replaces the snapshot's; on hover, as every
row action) and "…" (Retake snapshot, Move up, Move down, Remove), drag to reorder (`@molstar/ui`'s `reorderRows`:
the whole row is the handle past the click slop, the drop line where it lands, Alt+↑/↓ by keyboard), play when two or
more, the current one's editor below (name, key: `snapshot.set-key`, description in Markdown full width and taller by
default, show for: `snapshot.set-duration`). A renamed key renames the `#key` links to it in every description (the
same edit). The editor's preview renders links but never runs them (no click, no hover highlight): a description being
written runs nothing. Remove is not an undo step (the list keeps its own last removal): it says "Removed View 3 ·
Restore" for `viewerSpec.restoreMs`, as every Restore. Clear all is in the command menu only (`snapshot.clear`), never a
button in the list. In a description a `#key` to no snapshot is inert and muted, and a blocked link carries its reason
in its tooltip ([markdown.md](markdown.md)). Story card: titled by the current step in its header (one
title, not "Story" over the step's title); a description whose first heading repeats the title (trimmed, case and
whitespace aside, either a prefix of the other) drops the title and keeps the heading (the author, 2026-11-26), the description rendered with its command links (the engine's dialect, hover
highlights, inline swatches: [markdown.md](markdown.md)), under the title the playback bar as its step row (step and
play, the animation's control and its folded scrubber; with `viewerSpec.playback.place` `auto` or `card`, Playback bar
above: while the card is open the stage's corner has no bar), the audio bar in its footer. Binds
`plugin.models.snapshots`, `snapshot.*`.

**Defaults**: empty: "No snapshots. Add the current scene as one." with Add (EC-180); a duplicate key is refused at the
field, a check on what is typed (EC-181); after an MVS load with snapshots the Story card opens on its own (EC-58).
**Stories**: `Viewer/Snapshots` (empty, eight snapshots, expanded, editor, story with links, unsafe and unknown
links, narrow; the mock retired). As built: the Story card button and More (Save session, Save state, Open session…,
Share a link: `session.upload`, then the page's `?snapshot-url=`) in the toolbar; "Removed … · Restore" a row under
the toolbar, in the panel the person acted in.

### Export (optional): one frame, an image or an animation; the camera, the session, the models

The author (playing the mocks): "the video/image toggle should be on top, as they both share the "viewport" ... so this
will be specialized UI"; then, showing an earlier viewer's export (2026-11-24): "the export animation tab etc"; then,
with Prism's Export panel beside it (2026-11-26): "the screenshot tab is wider than the rest.... i think it should be
accessible via the 'export' tab on the left like it is in prism and the export tab should have all the options". A
**tab** in the panel's place, the panels' width (F-EXPORT-1 to F-EXPORT-12, F-EXT-VIDEO-1): the rail's Export, the
toolbar's export button, the canvas menu's Screenshot and mod+E run `view.export`. Its sections, Prism's, as wells:

1. **Image & animation**, open first: a two-tab segmented control at full width, icon and word, **Image | Animation**
   (Animation only when an exporter for it is composed, the video export extension's viewer part: an `export-output`
   part; with none the section is Image, no switch). The choice is kept.
2. **The frame**, shared by both, **previewed in the section**: the picture on its surface at the panel's width (the
   same path, small, again after the view rests), a dashed crop box over it with the outside dimmed, and an "Auto-crop"
   button at its corner (the render's own content box with a margin, a few percent of it, inside the frame), on for a
   new export; Crop gives a box to edit, Reset crop returns to Auto-crop; Auto-crop and Crop show which is on (pressed
   and marked). The first preview renders when the section opens. A drag on the preview outside the box draws one, inside moves it, on a handle (each edge and
   corner) resizes it; arrows move it (shift: further), Delete clears it. The preview's renders are quiet: no status
   message, no task, no busy overlay (only Copy, Download and a long export report; the overlay after a wait). A size change keeps the crop as fractions of the
   frame.
3. **The output's options**, one form: Resolution (Viewport, HD, Full HD, 4K, 8K, Custom, Print; Custom shows width ×
   height in px, Print width × height in mm or in at a DPI; switching mm and in converts the numbers), Format (PNG,
   JPEG, WebP; quality, v5's 0.9), Transparent (not for JPEG), Axes, Scale, Legend (the color themes in use), Name.
   Animation (the extension): the animation and its params, duration, frame rate, format, quality, Name.
4. **The footer**, one row: the output line, muted ("867 × 1290 px · PNG"; "up to" with Auto-crop), then Copy (plain)
   and Download (the accent, the one primary action); Animation: Render, then progress and Cancel. A request that
   cannot run disables Download with the reason in its tooltip, checked by the command itself (`export.image`'s rules,
   and its dry run where a view is attached). Copy and Download say what they did in the status line (B9).
5. **Camera**: information, never a setting: position, its FoV-normalized position, target, direction, up, distance,
   radius, field of view as read-only facts, live (v5's); Copy MVS camera (MolViewSpec's) (F-EXPORT-8). No Save or
   Load viewport (the author, 2026-11-27: "we don't need load/save viewport for the camera").
6. **Session & state**: Name, Include (v5's Save options: the session's levels), Save session (an archive with its
   data, `.molsx`) and Save state (a tree, `.molsj`): `session.save`. Its keys stay: Save (mod+S), Open (mod+O) in the
   command menu and on their keys (F-SESS-2, EC-144, EC-145).
7. **Upload to the state server**: Name, Description, Upload (`session.upload`, v5's remote states), greyed with the
   reason when no server is set.
8. **Geometry**: v5's geometry export (glTF, STL, OBJ) when the geo-export extension is composed; else it says so.
9. **Models**: a Format select (mmCIF, BinaryCIF) and a Selection switch (the selection only), Prism's
   (`export.models`, v5's model export; the author: "going with dropdowns for these is better").

Extensions add sections after (the `export-section` slot).

```
┌ Export ─────────────────────────── ✕ ┐
│ ▾ Image & animation                  │
│ [ ▣ Image  |  ▶ Animation ]          │      the full width, icon and word
│ ┌──────────────────────────────────┐ │
│ │      ┌ ─ ─ ─ ─ ─ ─ ─ ─┐ Auto-crop │ │      the preview: the frame on its surface,
│ │      ╎  the structure  ╎          │ │      the dashed crop box, the button at its corner
│ │      └ ─ ─ ─ ─ ─ ─ ─ ─┘           │ │
│ └──────────────────────────────────┘ │
│ Resolution   Viewport            ▾   │
│ Format       PNG                 ▾   │
│ Transparent                     ( )  │
│ 867 × 1290 px · PNG    Copy Download │      Download: the one accent
│ ▸ Camera                             │
│ ▸ Session & state                    │
│ ▸ Upload to the state server         │
│ ▸ Geometry                           │
│ ▸ Models                             │
└──────────────────────────────────────┘
```

Binds `export.image` (`size`, `print: { width, height, unit, dpi }`, `crop`, `overlays`), `camera.snapshot`,
`camera.set`, `session.save`, `session.upload`, `export.models`, the animation exporter's `video.export`; the frame is
the image path's frame (canvas.md), so what the preview shows is what renders. A print size is converted to pixels at
its DPI and follows the pixel rules; one bound, `config.export.image.maxPixels` ([canvas.md](canvas.md)): any size
within it renders off screen (EC-190), tiled past the device's texture limit (EC-305; the device's limit is not a
bound), and out of range is refused with the range (EC-191). Copy without a clipboard says "Download instead"
(EC-192). One export at a time (EC-194). An export is not a step (F-EXPORT-7).

**Defaults**: as sketched; the tab at the panels' width (the author: a crop at the panel's width is enough), the preview
at its width in the frame's aspect; dark: the preview keeps the picture's own background, the dimmed outside follows
the theme; narrow: the sheet. **Story**: `Viewer/Export` (Image, Camera, Files, Narrow).

### Settings (optional) and Canvas settings

Settings (foot tab, F-SET-1 to F-SET-3, F-STORE-3): one search over everything (rows by label and description, the
sections that match open), then grouped forms by intent over the `settings.set` areas (Appearance: the viewer's theme
and legends; Camera, Performance, Advanced: the device's; a group of one row draws no heading) and Behaviors (every behavior of `models.behaviors`: its label and
description, a switch, its params' form folded, what it runs on, Reset; a failed one says why, its switch turns it on
again; `behavior.*`), extensions' settings sections, then the Storage view
(what this browser keeps, its saved presets with Remove and Export, Forget, Forget everything: `storage.list`,
`storage.forget`, `storage.clear`). Only Forget everything asks (inline, once); forgetting Settings resets the running
values to their defaults. Representation quality is not a device setting: it is the scene's look (Scene's Component
options); the device's lever is Pixel scale. The plugin keeps nothing by default; the Storage view
shows only when the composition passes a store (the app's `browserStorage()`, persistence.md), else it says "This viewer
keeps nothing between visits". Canvas settings card (F-CANVAS-5, F-CANVAS-6): Background, Lighting & effects, Camera,
Clipping, XR, Advanced, Graphics backend (only when there are two). The look's edits are `canvas.set` commits (undone,
saved); device settings are marked "This device" and are neither undone nor saved in a session ([canvas.md](canvas.md)).
Edits debounce into one step (`viewerSpec.settings.debounceMs`); a form follows the canvas when it changes elsewhere,
never mid-edit (EC-42). Binds `plugin.models.settings`, `settings.set`, `canvas.*`. **Mock**: `Viewer/Settings` (the mock retired) (both, an
extension section, storage empty and full).

### Command menu (core)

`@molstar/ui`'s command menu (F-CMD-1 to F-CMD-13), centred over the stage as a modal wherever it is opened from (a
family's button opens it at its group): Recent, groups, commands; search; the sentence with completions, its own form
or the non-flat params' form in its fold, Run and Open where it lives (Alt+Enter); prefixes; the Select group's shared
mode. A group is drawn only for three or more commands (fewer list under their area); a group's caption is its area's
title ("Representation"). A target that resolves in two structures is offered as one completion row per structure; run
as typed, it fails with a hint naming them. Binds `plugin.commands`. Rules for forms and edge cases are [ux-principles.md](ux-principles.md), section 7
(EC-1 to EC-13).

```
┌──────────────────────────────────────────────┐
│ ⌕ show as                                    │
│ Show  [Polymer ▾]  of [1CBS ▾]  as  ▸        │
│ ▢  ▢  ▣  ▢  …                                │  its own form: the type strip, no label (visual-language B1)
│ Size     ━━●━━━━━━━━━━━━━━━━━━━━━━━━   0.2   │
│ Opacity  ━━━━━━━━━━━━━━━━━━━━━━━━━━━●  1.00  │
│ Options                          ›  Run ⏎    │  non-flat params unfold here; meta only when something changed
└──────────────────────────────────────────────┘
```

**Defaults**: nothing loaded: structure commands listed greyed "Nothing is loaded." (EC-6); a failed run keeps the
sentence with the error (EC-8). Narrow: full width, the form below. **Mock**: `Viewer/Command menu` (the mock retired) (a flat sentence, its own
form, non-flat params, a blocked command, a failed run, a prefix).

### Help (optional)

Basics (load, select, focus, commands, undo), the command keys by area and scope with Change keys mode (record, add a
key, clear, reset, give a key, conflicts listed first; several keys per command), the canvas bindings as a table by mode (F-CMD-12 to F-CMD-14). A search in
the view's toolbar (a fill view with `ViewToolbar` over its scroll) matches the keys and the Basics (titles, aliases,
keys as shown). A conflict names the command that runs ("only the first that can run takes it"). A remap is
`behavior.update` of the keys behavior's table and the keymap follows it, so a remap is kept like any preference. The
canvas's camera gestures are read from the engine, never written by hand, and are not remappable; what a click does,
by mode, is listed from the active gesture behaviors' `explain` (the bindings behavior's table, or a replacement's own
lines), never from the table alone; a host changes them, Help does not. **Stories**: `Viewer/Help` (keys, a search, a
conflict, remapping, the canvas bindings; the mock retired).

### History and Log (optional)

History (F-HIST-1 to F-HIST-5), `@molstar/ui`'s `HistoryView`: steps oldest first, Start at the top and the current
position at the foot (the list opens scrolled there), each with its origin icon, what it targeted and changed and who
ran it; undone steps muted after the position, each with "Redo to" on hover; "Undo to" a step (`history.go { step }`);
Undo and Redo with what they do; "Too old to undo" and the large-scene notice ("History marks where undo now stops").
The **Log** (F-LOG-1) is History's lower part, a divider the person moves between the steps and it (its height and the
person's filter kept), opened at its problems from the status line; `core.card.log` resolves to History (the author:
"the log we should show together with history"; "few icons for the most important stuff, rest a popover"):
every message with its detail and code, filters (All, Errors, Warnings, Info with their counts; More filters: Success,
Debug, Messages and a source each), a text filter; a repeated warning is one entry with its count. Both virtual, over `plugin.models.history`,
`plugin.models.log`. Every control a command (`history.undo`, `history.redo`, `history.go { step }`, Start
`step: 0`; an entry's action its command); History's head lists the running tasks with their parts and Cancel.
**Defaults**: empty: "Nothing has happened yet.". **Mock**: `Viewer/History`
(the mock retired: after work and an undo, the Log with problems and a repeat, a running task with parts, empty).

### Sequence band (optional with the sequence feature)

The Seq\* viewer as a pane of the split stage above the canvas (resizable by its edge, never over the structure): the
followed structure's sequence in Tracks or Text, linked to hover, selection and focus (F-SEQ-1 to F-SEQ-7); the
Sequence node in Scene and its inspector; the toolbar's Sequence item opens the command menu at its group. The band is only the sequences, on the canvas's background and ink (no card, wells or frame of its own): the
complex as a SeqViewSpec lays it out (every chain the inspector's Chains shows on one row, one block a chain, named by
its chain id), Prism's tracks (the ruler with residue numbers on top, the residues as boxes, the secondary structure;
named Ruler, Residues, Secondary structure in the inspector, no label column), the ruler's rail its range brush, the legend a row under the tracks, no
head and no controls of its own (the author, 2026-11-27: Prism's band, in a section of its own); a floating stage pane
opens below it, over its divider; what it shows (style, letters, chains, tracks) is set in the Sequence node's
inspector, so the canvas stays clean (the author: "perhaps should have the sequence section in scene instead for these
controls to keep the view as clean as possible"). The **Sequence node**: its facts on its row ("3 tracks · auto"), its
eye shows or hides the band; its inspector up top the style, letters and chains, then follow and the legend, then the
tracks ("2 hidden" counts the tracks turned off). Chains are one command, `sequence.set-chains { structure, chains,
apart }`, behind a chain checklist with a search by chain id (and a pick on the canvas) so a structure of 1,000 chains
is usable. Tracks are listed in the composition's order (the built-ins, then the extensions' by order). An ensemble has
one Sequence node for the group, showing the shown model. Binds Seq\*'s viewer through the plugin's sequence adapter;
its edits on the one undo stack (F-HIST-2). **Defaults**: no polymer: no band (EC-44); chains set to none: no band until
one is shown (EC-124); past the size gate (`config.sequence.syncLimits`, its `residues` field) whole chains light and the inspector says
so in a muted "whole chains" line (EC-125). The band's text and tracks are two views of one description, the style a
view's choice (never a document change). **Mock**: `Viewer/Sequence` (the mock retired: the band, tracks, a big
structure, a trajectory, NMR models).

### State tree (optional, expert, a page)

The plugin's cells as a virtual tree (`@molstar/ui`'s `Tree`, 12 px a level, the cell's label and kind icon, no
transformer id on a row) beside the picked cell's column: its label and kind, the eye, "…" (what can be added under it,
Retry when failed, Remove), its parameters (F-TREE-1). Off the default rail; opened by its command, at the cell of the
node picked in Scene. The folds follow `cell:collapsed` (saved with the session); the search is a plain filter on label,
transformer and ref, keeping the matches and the cells above them open; the toolbar counts failed cells. A cell's
parameters are a draft: edits commit with **Update**, one `state.update` with the changed paths, one undo step; a
failed Update is refused and the cell keeps its values (the reason in the status line). A failed load leaves a failed
cell (its mark, its error in its column); **Retry** is `state.update { ref, force: true }`, not a step. A transformer
with a custom editor gets it through the editor registry, as every form does; params no editor claims, the generic
form. "…" holds v5's actions (each with its form at v5's defaults, Apply) and Add (every transformer that applies). The
page reads the read-only tree model (`plugin.models.stateTree`, the one the selectors read). Below
`viewerSpec.stateTree.splitBelowPx` (560 px of the page) the cell's column becomes a sheet over the tree. **Mock**:
`Viewer/StateTree` (the mock retired: the page, a cell's form, an update, a failed cell with Retry, a long tree,
narrow).

### Extensions' places

Where an extension's UI goes is [extensions.md](extensions.md)'s one place list; the views above offer them: Home
import, Scene other rows, inspector sections, the **stage pane** (in the panel's place, or floating), cards (in the panel's
place), the **canvas overlay** (corners), **tool modes** (the toolbar), the **atom menu**'s rows, Selection and Export
sections, Settings sections, conditional rail tabs, toolbar items, command prefixes, sequence tracks, editors and label
lines.

Built in slice 2 (the viewer's `_spec` › Places): the rail's tabs (a conditional one giving way, EC-209), cards, the
stage pane (docked, floating, the sheet when compact; its chrome a chunk), the canvas overlay (a corner's stack past
`viewerSpec.overlay.maxPerCorner` behind "N more", one on a narrow stage), the menus' rows (atom, the selection
summary's, a node's), the toolbar's items, the view sections, Scene row parts, editors (the viewer's one registry),
sequence tracks, and the plugin's prefixes, label lines and load options. Not yet: Scene other rows, a lazy viewer
part's placeholder.

### Parts a custom UI can mount alone

A host that builds its own UI still wants some of ours: each of these is an export of `@molstar/struct-viewer`, mounted
on any element with the plugin and its own small context, no shell needed.

| Part                                             | Export                                                   | Mounts with             |
| ------------------------------------------------ | -------------------------------------------------------- | ----------------------- |
| the scene tree (rows, eyes, menus)               | `mountSceneTree(plugin, element, { filter? })`           | the scene model         |
| the inspector's form for a node                  | `mountInspector(plugin, element, { node })`              | the editor registry     |
| the theme picker ("Color by" with painted tiles) | `mountThemePicker(plugin, element, { target, onPick? })` | themes, previews        |
| the type strip ("Show as")                       | `mountTypeStrip(plugin, element, { target })`            | representation registry |
| the sequence band                                | `mountSequenceBand(plugin, element)`                     | the `sequence` feature  |
| the command menu                                 | `mountCommandMenu(plugin, element)`                      | `@molstar/ui`'s menu    |
| the image export section                         | `mountImageExport(plugin, element, { view? })`           | the image path          |

Each takes the viewer's editor registry and theme from `createStructViewer`'s spec when there is one, else the defaults;
each returns `dispose()`.

### A custom panel in 50 lines

The mock a host writes against the public surface only (models as `ReadonlyState`, one `Target` shape, typed results):

```ts
import {
  createStructPlugin,
  DefaultStructPluginSpec,
  domCanvasHost,
  domPorts,
  mountThemePicker,
  type Ref,
  type Target,
} from '../api/index.js';

declare const canvasEl: HTMLElement;
declare const list: HTMLElement;
declare const ligands: HTMLElement;
declare const summary: HTMLElement;
declare const pickerEl: HTMLElement;
declare function showError(message: string): void;

export async function exampleCustomPanel() {
  const plugin = await createStructPlugin(DefaultStructPluginSpec(), domPorts());
  await plugin.attachCanvas(domCanvasHost(canvasEl)); // before the first load (plugin-context.md)
  const r = await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] });
  if (!r.ok) return showError(r.message); // typed: r.value.structures on success

  // One way to read state: a model is a ReadonlyState; `subscribe` calls back now and on change.
  const structure = r.value?.structures[0];
  if (!structure) return;
  plugin.models.scene.facts(structure).subscribe((facts) => {
    // chains, ligands, entities (scene-model.md); 'pending' while computed
    if (facts === 'pending') return;
    list.replaceChildren(...facts.chains.map((c) => row(c.label, structure, { address: c.id })));
    ligands.replaceChildren(
      ...facts.ligands.map((l) => row(l.label, structure, { query: `resn ${l.name}`, language: 'pymol' })),
    );
  });

  // One target shape everywhere: commands, events and models take the same `Target`.
  function row(label: string, structure: Ref, select: Target['select']) {
    const el = document.createElement('button');
    el.textContent = label;
    const target: Target = { structures: [structure], select };
    el.onclick = () => plugin.commands.run('selection.set', { target });
    el.onmouseenter = () => plugin.commands.run('hover.set', { target });
    el.onmouseleave = () => plugin.commands.run('hover.clear');
    return el;
  }
  plugin.models.selection.summary.subscribe((s) => {
    summary.textContent = s.label;
  });
  plugin.on('click', (e) => e.target && plugin.commands.run('focus.set', { target: e.target }), { surface: 'canvas' });

  // One default part, alone.
  mountThemePicker(plugin, pickerEl, { target: { select: { selection: true } } });
}
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/views-custom-panel.ts`.

**Story**: `Struct*/Viewer/Viewer/Custom UI` (this panel beside the canvas, with the theme picker; its twin runs it
headless with `testStructPlugin()`), written with the plugin's first slice.

## Defaults

Each view above has its Defaults (empty, crowded, narrow, dark) and its mock. Every mock is played at 1440 × 900 and
1280 × 800 desktop, 390 × 844 compact, 844 × 390 landscape phone, light and dark, with fake data (1CBS, 4HHB, a
mesoscale summary, an NMR ensemble, a map with two levels).

**Mock**: `Struct*/Viewer/Design/Viewer/Viewer` (the whole layout with the views as stand-ins: rail, sheet, cards in the
panel's place, the stage pane in the panel's place and floating, compact, landscape phone, embedded) and one mock per
view, each in a `Docked` place on the right as the shell docks it: Scene (with its inspector), Selection, Commands,
Export, StagePane, State tree, Home, Presets, Snapshots, Settings, History (with the Log), Help, Sequence (with the
trajectory), Volume, Particles; the extensions' places in `Struct*/Extensions/Model Archive/Mock` and
`Struct*/Extensions/Command language/Mock`. A mock composes the component patterns (`Struct*/Viewer/Design/Patterns`)
and is reviewed against their checklist; a mock is a reference, and where it differs from this design the mock is wrong.
Every mock follows [visual-language.md](visual-language.md) and its Visual checks. **Precedent**: `@molstar/ui`'s shell
stories for the layout.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `viewerSpec.tabs` | ids: Home, Scene, Selection, Snapshots, `'...'` (extensions' tabs); History, Settings, Help in the foot | the work at the top, the app at the bottom; a stable rail (they stay with nothing loaded) | any subset and order of ids; a dock by `layout.tabs` |
| `viewerSpec.cards` | ids: Export, Canvas, Story, Animation, `'...'` | every card a feature or an extension brings, the built-ins first | any subset and order of ids |
| `viewerSpec.toolbar` | ids: one pill: spin, mode (with the picking level) · camera, expand · illumination, canvas settings · more (export, Measure, XR (auto), `'...'`: features' and extensions' items) | the tools a person reaches for over the canvas, compact | any subset and order of ids; an item's `where` moves it between the pill and More |
| `viewerSpec.places` | the one list of contributions: the built-ins, then extensions' by order (tabs, cards and toolbar items ordered by the three lists above) | one place per kind of task | any subset |
| `viewerSpec.home.atStart` | when nothing is loaded and the host loads nothing | an empty viewer says what to do | never, always |
| `viewerSpec.layout.mode` | `auto`: desktop, or compact under the widths below | size gives compact; embedded is a host's choice, never a size's | `desktop`, `compact`, `embedded` |
| `viewerSpec.layout.compactBelowPx` | 720 (of the viewer's own width) | the shell's rule for the sheet; cards and panes follow it | any |
| `viewerSpec.layout.compactBelowHeightPx` | 480 (of the viewer's height) | a landscape phone is compact too: a side sheet | any |
| `viewerSpec.layout.cornerRowBelowPx` | 560 (stage width) | under it the corner takes its own row | any |
| `viewerSpec.layout.sheet.height` | min(45 %, 420 px) | the canvas stays visible over the sheet | any |
| `viewerSpec.stagePane.open` | in the panel's place | the canvas keeps its width | floating |
| `viewerSpec.stagePane.floating` | 420 × 480 px, the stage's top right, 12 px in | a square plot with its scale and strips under the header; the person's move and resize are kept per pane | any |
| `viewerSpec.restoreMs` | 8,000 ms | one restore time for every Restore (a cleared selection, a removed snapshot, a layer) | any |
| `viewerSpec.stateTree.onRail` | off (a page by its command) | expert words | on |
| `viewerSpec.stateTree.splitBelowPx` | 560 (of the main area) | under it the cell's column would cut the tree: the cell becomes a sheet over it | any; 0: always side by side |
| `viewerSpec.sequence.style` | Tracks, when the followed structure has polymers | the most-used view of a protein | Text, none |
| `viewerSpec.scene.showAllAfter` | 8 children | a long list shows its first eight and "Show all (N)" | any count |
| `viewerSpec.inspector.commonTypes` | cartoon, ball & stick, spacefill, molecular surface, putty | the type strip's shortcuts: the types most picked; every type stays in the Type select | any list (an extension's type too); empty: no strip |
| `viewerSpec.inspector.commonThemes` | chain ID, element symbol, secondary structure, hydrophobicity, uniform | the swatches' shortcuts; every theme stays in the Color theme select | any list; empty: no swatches |
| `viewerSpec.selection.summary.namedStructures` | 3 | the summary names the first three structures, counts the rest | any |
| `viewerSpec.selection.oneOpen` | on (one action section open at a time) | the panel stays short | off |
| `viewerSpec.selection.superposeReference` | the first of the selection's structures | predictable; the section's select changes it | `most-atoms` |
| `viewerSpec.snapshots.view` | compact (the person's choice kept in the `layout` store) | names read at 16 px, pictures do not | expanded |
| `viewerSpec.export.frame.restMs` | 250 ms | the frame overlay and Auto crop wait for a rest | any |
| `viewerSpec.export.frame.maxWaitMs` | 2,000 ms | Download with Auto crop waits for the settle, never for ever (a spinning scene) | any |
| `viewerSpec.export.output` | Image (the last choice kept) | the common case | Animation when composed |
| `viewerSpec.export.image.default` | Viewport, PNG, auto-crop | what is on screen | any preset |
| `config.export.image.maxPixels` ([canvas.md](canvas.md)) | canvas.md's | memory; tiled past the device's limit, which is not a bound | a host's; per call |
| `config.export.image.dpi` | 300 | a print size's default resolution | any; per call |
| `config.volume.streaming.radius` | 5 Å (0 to 50) | the density around a residue, not the cell | any |
| `config.volume.streaming.detail` | 3 (0 to the server's levels) | readable and quick | any |
| `config.volume.streaming.levels` | X-ray: 2Fo-Fc 1.5 σ; Fo-Fc ±3 σ (green, red). EM: the entry's recommended level | the levels a crystallographer and a microscopist start from | any per channel |
| `viewerSpec.inspector.particles.commonThemes` | particle index, entity, compartment, attribute, uniform | a particle list's swatches: what a list carries; every theme stays in the Color theme select | any list; empty: no swatches |
| `config.particles.visuals` | by format: picks (STAR, TBL, NDJSON, EM) Spacefill and the unit cell; assemblies, Simularium and packs Target, Spacefill for untargeted particles, Fibers | picks have no target until a person sets one; an assembly is drawn by its targets | per format |
| `config.particles.tiles.fromCount` | 2,000,000 particles | past it a plain (whole-loaded) list is drawn by tiles, so a frame draws what the camera sees; a pack is always drawn by tiles, whatever this is | any; 0: never |
| `config.particles.star.tomograms` | `first` | a STAR file with several tomograms opens the first (the engine's default: one tomogram's picks, not a heap of tomograms); `all` reads every one; `ask` shows the tomograms at load, in Open files | `first`, `all`, `ask`; the source form's tomograms after the load |
| `config.particles.tiles.budget` | 1,000,000 particles per step | the engine's; a step stays within a frame's time | any |
| `config.particles.tiles.maxParticles` | 0 (no cap) | the budget bounds the work per step; a host on a weak device sets a cap | any |
| `particles.behavior.tiles-follow-camera` | on | tiles follow the camera (each list whose own `follow` is on: `particles.set-tiles`); off keeps what is drawn | off |
| `config.particles.playback` | loop, 5 s per pass | as a trajectory's (F-TRAJ-2) | any mode and seconds |
| `viewerSpec.settings.debounceMs` | 150 ms | a settings edit is one step, not one per keystroke | any |
| `config.snapshot.playDelayMs` | 1,500 ms | a story reads at that pace (F-SNAP-3) | per list or per snapshot; per call (`snapshot.play`) |
| `viewerSpec.hoverLabel` | `bottom-right`: above the toolbar's pill, never covering it (v5's) | the author: "bottom right the default, cursor optional"; a corner label never sits on what is hovered | `top-right` (below the band), `cursor` (beside the pointer, never under it, kept inside the stage), `auto` (beside the pointer on a small stage) |
| `viewerSpec.playback.place` | `auto`: the Story card's step row while the card is open, else the stage's top-left corner | the step buttons beside the text they step; the canvas clear while reading; a closed card still playable; one bar at a time | `card` (the card only), `stage` (the corner only), `off` (a host's own) |
| `viewerSpec.playback.expanded` | off: the scrubber folded behind the animation's control (the person's choice kept per viewer in `layout`, `playback.expanded`); a one-step story unfolded | most read step by step; a corner over the canvas covers little | on |
| `viewerSpec.playback.layout` | `full`; `compact` under `layout.compactBelowPx` | every part where there is room | `compact` always |
| `viewerSpec.playback.keepClip` | off: a step without an animation shows nothing of one | the author: "should prolly not show it at all"; the bar grows from its left edge, so the step buttons stay put | on: the animation's control stays, disabled, with why |
| `viewerSpec.playback.loopToggle` | off: the loop is the story's, a mark | how a step plays is the story author's | on: a viewing override (with `snapshot.set-loop`) |
| `viewerSpec.playback.autoplayReducedMotion` | off | an animation that starts on its own is motion the person asked to avoid | on |
| `--msui-playback-width`, `--msui-playback-compact-width`, `--msui-playback-scrubber-min` | 448, 320, 64 px | the scrubber long enough to aim at a tenth of a 2 s animation | any |
| the bar's narrow steps (its own width; container queries, fixed in the CSS) | under 360 px the time goes; under 280 px the position and the loop mark | the buttons and the scrubber keep their room; the scrubber's value text and tooltip still say them | other steps (a host's CSS) |

## Rejected alternatives

- **A left panel for the tree and a right one for settings** (two columns): rejected; one panel at a time with the
  inspector below the tree keeps the canvas wide, and the shell can still dock a second group where a host wants it.
- **Scene and Selection in one panel**: rejected; Selection is its own panel, the selection plus the actions on it (the
  author: "just need to combine the "selections" with the actions on them"); the bar's Color and the summary menu reach
  it in one press, and a host can dock Selection as its own group.
- **A stage pane as a third column**: rejected (the author: "these should either replace the rightmost panel or be
  floating"); the canvas keeps its width.
- **Rail presses as the shell's own state**: rejected for `view.*` commands, so a host's rail, a key and ours do the
  same.
- **The selection tools as a floating toolbox on the canvas**: rejected; the selection bar holds the frequent few, the
  rest are sections in Selection.
- **A modal export dialog**: rejected; the export card keeps the canvas live so the preview follows the scene.
- **History newest first, undone struck through**: rejected for `HistoryView`'s order (oldest first, the position at
  the foot, undone muted after it): one history view for every `@molstar/ui` app.
- **Inline errors in forms**: rejected (visual-language.md, B9): every failure is in the status line.
- **The playback bar in the stage's bottom row, every part shown** (its first iteration): rejected by the author ("make
  it more compact (with the 'scrubber' being expandable) and use the top left corner instead"); the bottom row stays the
  selection bar's and the trajectory's chip.
- **The scrubber in both the Story card and the stage at once**: rejected; one bar at a time (`viewerSpec.playback.place`).
- **A key behavior of the snapshots feature's own** for the story's keys: rejected; it would take its keys before the
  keymap and be reported as shadowing it (EC-383), and Help lists the keymap. The keys are its commands' (commands.md).

## Consequences

- `@molstar/ui` (packages.md, the additions table): built and used as is: the tree, `ViewRow`'s sizes and row states,
  `ColorTile`, `Swatches`, captions, the status line's actions and countdown (the toast host), a checklist row,
  `ViewToolbar` with a growing field. Added now: Back in a card's title bar, a reactive view title, `ActionFooter`'s
  disabled reason, the params form's field error. Added with their slice: a card's own width (export), a compact height
  rule and side sheet (shell), a focused view claiming Escape, a floating window's corner kept per pane, the stage's
  bottom-row slots, `HistoryView`'s go-to and notice, tasks with children, `LogEntry`'s code and count, the per-element
  drop target (Home), the command menu's row pictures, the context menu's title row, `StepCard` and `TimelineRow`
  slots, a number field with its unit, Help's keys by area and search. Not added: a grouped list (rows and
  `reorderRows`), tabs, a preview card, the crop box (the export view's own), a view head slot (`ViewToolbar` in a
  fill view).
- `@molstar/struct-plugin` exposes every model these views bind (`scene`, `selection` with mode, last picked and
  `named`, `focus`, `hover`, `layers`, `camera`, `snapshots`, `session`, `history`, `log`, `tasks`, `settings`,
  `presets`, `volumes`, `formats`, the export model, the read-only `cells`) and every command they run (commands.md),
  among them `view.*` for moving between views and `history.go`.
- `storybook.md`: the mocks under `Struct*/Viewer/Design/Mocks/`, the patterns under `Struct*/Viewer/Design/Patterns/`.
- The edge cases cited per view are each named by a test of that view when built.

## Tensions

- **One panel at a time** means editing a component from the selection switches tabs; the bar's Color and the summary
  menu's rows reach the Selection sections in one press, and a host can dock Selection as its own group. Revisited at
  the novice pass.
- **The export card's width**: 640 px leaves a small canvas on a narrow laptop; capped at half the viewer, so the
  preview shrinks before the canvas does.

## Self-check

The claim: every view is thin, so a host's UI over the same plugin behaves the same. Negated: a view holds state the
plugin lacks. The negated world explains what must move into the plugin: the export preview's settings (kept by
`export.image`'s params, the preview is view-only), the tree's expanded nodes and search (view state, deliberately not
the plugin's), the inspector's in-flight edit (view state), the state tree's draft (view state, one Update). Each is
listed as view state in its view's spec section; everything else is a model, and moving between views is a command.

## In the specs

| Decision | Where |
|---|---|
| the shell layout and the views' places | viewer/frame › Layout |
| moving between views as `view.*` commands | viewer › Layout; plugin › Commands |
| each view's models and commands | viewer › Views |
| views as spec entries | viewer/frame › Composition |
| the models the views bind | plugin/commands › Models |
| Selection › Clipping: the kinds, New cuts, the handles' lifetime, the editor, one representations field | viewer/selection › Selection › Panel › Clipping |

## Open

- **Task, touch and keyboard-only mocks** (review 1: `Mocks/Tasks/*`, `Mocks/Touch`, `Mocks/Keyboard only`) were not
  built, and the sheet does not settle them. Recommended: not mocks; the core tasks are timed, and touch and keyboard-only
  played, on the built viewer's `Struct*/Viewer/Viewer/Default` story at the novice pass.
