# Feedback: slice-5's input

The one place for what slice-5 fixes (the author, 2026-11-30: "maybe we aggregate all the feedback in a separate file
first and then prepare the plan from that?"). Three parts: what is already known (Carried), the author's walk, and the
categories the plan is written from. Nothing is planned until the walk is done and every entry is in a category.

## How to add an entry

One line, under its area in "The author's walk":

`- <where> — saw: <what happened> — expected: <what should> — <blocker | major | minor | polish> [— <screenshot path>]`

- **where**: the area and the control ("Selection › Clipping › New cuts, the Representations field").
- **blocker**: a core task can't be done; **major**: done badly or wrongly; **minor**: works, looks or reads wrong;
  **polish**: a nicety.
- A screenshot path anywhere the session can read (a pasted image in chat is fine: the orchestrator files it).
- A design question is an entry too ("should Focus live in Scene?"); mark it `question`.

## Carried, known

Gathered at slice-4's close from the work's own records; each line names its source. Done items are not listed.

### From slice-2's `fixes.md` (still open after slice-4)

- A click on a Scene row once closed the panel (twice, right after a load): never reproduced in SCENE-FIX's attempts; a
  guard test added. — fixes.md › Slice-4; slice-4 SCENE-FIX item 1
- `state.run-action`/`state.apply` with bad params before the extension's part loads report `failed` (the code in the
  detail), not `invalid`: a `@molstar/ui` change to let a run report `invalid`, or keep it (`question`). — fixes.md ›
  Slice-4; slice-4 DATA-FIX item 3
- The export test that failed once in a shuffled run: not reproduced (ORDER-FIX, many seeds); watched. — fixes.md ›
  Slice-4
- Seq\*'s `pairs-filter-bins` in one shuffled order: not reproduced (ORDER-FIX); watched. — fixes.md › Slice-4

### From slice-3's close (the PAE)

- The box's secondary (scored) tone reads light olive over pLDDT's blues in 3D, close to the select green. — slice-3
  record
- The scored range's diagonal segment is faint on light cells. — slice-3 record
- Opening Settings closes the PAE pane and clears its box. — slice-3 record
- The band's legend rows read "Marked (primary/secondary)"; the owner's range names ("Aligned range") need a name on
  `highlight.mark`. — slice-3 record
- The PAE glyph: kept as a 2×2 matrix with its diagonal, or redrawn as a heat map (`question`). — slice-3 record,
  slice-4 Gate 0

### From slice-4's lanes

- Select mode squeezes Scene's panel to 180 px with Assembly symmetry and the band (seen 3 times in layout runs, never in
  probes; cause not found). — SCENE-FIX item 2; `packages/extensions/assembly-symmetry/TODO.md`
- Scene's tree fills the panel with an empty band under a short tree: hug its rows like Snapshots' list (`question`). —
  UI-FIX
- An open overlay takes Escape before a canvas tool (a menu open while measuring: the first Escape closes the menu, the
  second cancels the tool) (`question`). — UI-FIX
- The multi-select's dialog (the representations field) loads at the app's start: move it to a lazy part. — CLIPPING-3
- `scene-view.test.tsx` › "the inspector's representative" failed once under load; a settle added, cause unverified. —
  ORDER-FIX
- The flaky `webgpu-bundle-frag-depth`: not reproduced; hardened to wait on state. — ORDER-FIX
- Help's stories once showed text spills under load, none on a rerun. — the orchestrator's RTL fix run

### From `packages/struct/TODO.md` (open; many are later work, the walk decides which belong here)

- Run ids in `plugin.events.command`: a group's inner runs report their own ids until ui's `CommandRun` has a parent
  link.
- Tasks and ui's runs: a task's Cancel finds its ui run by lookup; a parent link would replace it.
- Keys in ui's keymap: ui reads one `shortcut` per command; the viewer feeds the plugin's keymap or ui takes several.
- ui's `LogEntry` gains `code`, `context`, `action`, `count`.
- `struct.command.confirm-required` back in the catalog once a destructive command raises it.
- Per-args `coalesce` keys (`representation.update`: one undo step per ref and path).
- ui's commands pull 72 kB of `@molstar/core` through `param-definition`.
- Selection followups (EC-261, EC-277, EC-272; a dev assertion; faster slow keywords).
- Behaviors followups (EC-390 for keys; the code mocks' removed configs).
- Canvas followups (`framePadding` not applied; a lost context's restore; device options).
- Hover and events followups (session and snapshot events; drag and input models; a particle's hover).
- Volume streaming's in-flight abort (an engine change, for the author).
- `check:workspace` in a fresh worktree reads built `lib/` (a build step or a source mode).
- Loading followups (other hierarchy presets; a load's label; AlphaFold DB's pinned version; the MolViewSpec runtime's
  chunk).
- Tools followups (a failed cell's retry; the cut math).
- Extension host followups (a MolViewSpec runtime extension; a lazy extension's settings, labels, presets, load
  actions).
- Places, the rest (lazy viewer parts past Scene's other rows; the shell on the places model).
- A particle list can't be renamed (no label param in the engine's list cell).
- `LazyStructExtension.preload` not built.
- `models.session.summary` with Home (slice-6 by the plan).
- `selection.set-granularity`'s other gestures.
- Markdown link hover (enter, leave).
- A root-only probe outside the package's program.
- A loop override while viewing (`snapshot.set-loop`; the author: "maybe can add it later").
- The playback bar's host pieces live in the Storybook.
- v5's state actions without a command (AddTrajectory, Boxify, Explode, Unwind, bounding box, theme strength).
- Focus: dim the rest (an engine mode).
- Snapshots' gaps against v5 (a thumbnail on Add, play on load, the state server, a transition editor).
- Sequence's gaps (one node for an ensemble; v5's Everything mode).
- `packages/sequences` to be deleted with Prism (slice-6 by the plan).

### From the extensions' TODOs

- Model Archive: the stubs' declarations at the start (allowance raised to 3.2 kB at slice-4). —
  `packages/extensions/model-archive/TODO.md`
- Command language: readable targets (an atom set written back as addresses). — its TODO
- Command language: a key for the console. — its TODO
- Command language: the console's history and default dialect kept with the preferences. — its TODO
- Command language: MolViewSpec export of a script's result. — its TODO
- Command language: per-representation colours, sizes and transparency in PyMOL. — its TODO
- Command language: a theme on part of a component. — its TODO
- Command language: element lists in PyMOL selections (`elem N+O`). — its TODO
- Command language: more PyMOL and VMD commands (`set_view`, `scene`, maps, `iterate`; `mol addfile`…). — its TODO
- Command language: Jmol or ChimeraX commands. — its TODO

## The author's walk

Add entries under each area as you go (format above). The areas follow the core tasks, then each extension, then the
hosts.

### Home and loading

- Home's actions (Download structure, Open files, Download density, …) — saw: each header carries a long description,
  cut off with an ellipsis ("From PDB, PDB-IHM, SWI…", "Structures, sessions, MolViewSpec a…") — expected: much shorter
  descriptions, or none, or behind a `?` icon's tooltip (`question`: which) — minor —
  shots/home-action-descriptions.png

### Scene

- Scene › Entities, an entity's eye (1TQN, the heme) — saw: the whole tree flashes; the Ligand's "Ball & Stick" row
  turns into "3D Representation loading" with a spinner, then back (the toggle seems to rebuild the representation, not
  hide it) — expected: only the eye changes; visibility toggled without a rebuild, the rows kept — major —
  shots/scene-entity-visible.png, shots/scene-entity-hidden-flash.png
- Scene, the Ligand's representation after hiding its only entity (1TQN, the heme) — saw: the row stays "3D
  Representation loading" with a spinner for good; the inspector shows "Ligand Representation" with no body —
  expected: the representation keeps its name and settles (empty, or hidden with its entity) — major (likely the same
  cause as the flash above: the toggle rebuilds the component, and an empty one never resolves) —
  shots/scene-rep-stuck-loading.webp
- Scene, a selected row — saw: clicking it again keeps it selected — expected: a second click unselects it (the
  inspector back to "Pick a row") — minor — shots/scene-row-selected.png
- Scene › Other (1TQN, a crystal structure) — saw: only Density; no Unit cell row (Prism's tree had it) — expected: a
  Unit cell row for a structure with a cell, off by default, as v5 — major — shots/scene-other-no-unit-cell.png
- Scene › Other: renamed "Extras" and open by default (decided by the author, 2026-11-30: "go with Extras, open by
  default"; "features" already means sequence features) — minor
- Scene, a representation's inspector, the quick Type choices — saw: three (Cartoon, Ball & Stick, Spacefill) —
  expected: Gaussian surface and Molecular surface among them too — minor — shots/rep-inspector-quick-types.png
- Scene, an inspector's header, a "reset to default" button: beside the eye, shown only when a param differs from its
  default, one shared header pattern for every inspector (decided by the author, 2026-11-30: "yes, add reset as you
  suggest") — minor —
  shots/rep-inspector-header.png

### Selection: the header

- Selection's header (Focus, Clear, Select all, Invert, Expand to, Around) — saw: the actions read as plain text, not
  controls; the rows break the vertical lines (the actions row starts left of the summary rows' edge); "8 residues"
  said twice — expected: the selection's management at a higher UX fidelity: icon buttons (with labels where room) in
  one shared action-bar pattern, every row on the panel's start edge, the count said once; mocked in Storybook first,
  the author approves the look before the fix (the author, 2026-11-30: "yes, mock it in storybook first") — major —
  shots/selection-header.png

### Selection: Color

- Selection › Color, "Clear all" — saw: off the card's padding, flush left under the list — expected: the card's
  padding; better in the footer at the start, opposite Apply — minor — shots/color-32.png
- Selection › Color, Kind (Color, Transparency, Glow) — saw: a dropdown — expected: a segmented control with icons and
  labels — minor — shots/color-32.png
- Selection › Color, Reset — saw: it resets only the latest entry's selection, and adds an entry ("1TQN A:178-185 color
  reset") instead of removing one; it reads redundant beside Clear all (it applies v5's "reset on the selection") —
  expected: drop the footer's Reset; each entry gets its own ✕ (remove one), Clear all removes every one; v5's erase on
  the selection stays reachable as its own clear action, named so (decided by the author, 2026-11-30: "yes, go with
  your suggestion") — major — shots/color-33.png,
  shots/color-35.png, shots/color-36.png

### Selection: Show as

- Selection › Show as — saw: Type and Replace, no word on removing a representation — expected: a hint that a
  representation is removed from Scene (a link to it) — minor — shots/show-as.png
- Selection › Make a component, Name — saw: "Nothing selected" as the default name with residues selected — expected:
  the name filled from the selection's short description, as Scene's rows already label nodes — major —
  shots/make-component-name.webp
- The canvas's selection bar › Show as — saw: opens the command menu's Show as form — expected: opens the Selection
  panel at its Show as card (the merged card below), as Color already opens its card — minor —
  shots/selection-bar-show-as.png
- The canvas's selection bar › Hide — saw: the selection disappears with no word of what happened — expected: the
  status toast says what was done ("Hidden: 1 residue, transparency 100 %"), with Undo, as Move's "Placed" toast —
  minor — shots/selection-bar-show-as.png
- Selection › Show as and Make a component as one panel: one "Show as" card: Type, then where it goes as a segmented
  choice (Add, Replace, New component; New component shows the Name field, its Type may be None as v5's Add
  component); one Apply (decided by the author, 2026-11-30: "yes, go with your suggestion") — minor — shots/show-as.png, shots/make-component-name.webp

### Selection: Clipping

- Selection › Clipping, a cut's shape — saw: the Cut presets (Front away, Slab, Around it) and then a
  Plane/Sphere/Box/Cylinder/Cone switch on every added cut; the presets only pre-pick a shape — expected: the shape
  chosen once, in Cut, when the cut is made; an added cut keeps its shape (decided by the author, 2026-11-30: "yes,
  merge the clipping shape into Cut") — major —
  shots/clipping-45.png
- Selection › Clipping, drawing a cut in the scene — saw: not intuitive — expected: a designed gesture (what to press,
  what the drag does, what is shown while drawing), mocked before it is built — major — shots/clipping-46.png
- Selection › Clipping, "Cut away the outside instead" — saw: a full-width button past the card's padding — expected:
  inside the padding, as an action (Anywhere else › actions vs content) — minor — shots/clipping-45.png,
  shots/clipping-47.png
- Selection › Clipping, Depth and the other sliders — saw: a drag loses focus after one move, scrubbing breaks —
  expected: a drag runs to its end (the same cause as Density's inspector: the form redrawn on each change) — major —
  shots/clipping-47.png
- Selection › Clipping, Representations › None — saw: refused ("that is all in the cut, use remove instead"), so one of
  many can't be picked by None, then the one — expected: None is a valid step while choosing; the empty set is judged
  at apply (or a cut with none is allowed and does nothing) — major — shots/clipping-48.png
- Selection › Clipping, Representations' list (seen in the shot by the orchestrator) — saw: "Distance of Distance" —
  expected: a measurement named once ("Distance 15.97 Å") — polish — shots/clipping-48.png
- Selection › Clipping, Kept whole, Position and size, Settings — saw: an unfolded child's content flush with the card's
  edge ("Keep the selection whole") — expected: the expander rule (Anywhere else) insets a child's content — minor —
  shots/clipping-49.png

### Selection: Measure

- Selection › Measure and label, an added measurement's options — saw: they unfold in place, but only through the
  row's ⋯ menu › Options (two clicks); unfolded, they sit flush with the panel, not grouped under their row — expected:
  an options icon on the row beside the eye (one click, pressed while open), the menu keeps Hide, Focus, Select its
  points, Remove; the unfolded options grouped under the row (a well or an indent); one shared row pattern (rows with
  an eye, options and ⋯ anywhere) — minor — shots/measure.png, shots/measure-options.png
- Selection › Measure and label, the actions (Distance, Angle, Dihedral, Label, Orientation, Plane) — saw: drawn like
  the points and the Added rows; nothing says which is a button — expected: actions look like actions (see Anywhere
  else › actions vs content) — major — shots/measure.png

### Selection: Move

- Selection › Move, moving by hand — saw: the handles are a small unlabelled icon at the row's end ("where it is"); very
  well hidden — expected: an evident action (an icon and a label, as Anywhere else › actions vs content) — major —
  shots/move-50.png, shots/move-51.png
- Selection › Move, what moves — saw: with only the ligand selected, the whole structure moves — expected: the closest
  component holding the selection moves (v5's transform applies to any structure node, a component's included; decided
  by the author, 2026-11-30: "yes, move the closest component") — major — shots/move-52.webp, shots/move-53.webp
- Selection › Move, the structure list — saw: one row per loaded structure above the fields; breaks with many loaded —
  expected: a compact picker (a searchable select) or the target taken from the selection — minor — shots/move-54.png
- Selection › Move, Turn and the other sliders — saw: scrubbing breaks (the shared cause: the form redrawn on each
  change; Density, Clipping) — major — shots/move-52.webp
- Selection › Move, Position's fields (seen in the shots by the orchestrator) — saw: values cut mid-digit
  ("-19.057", "-23.9288") — expected: a fixed precision that fits (2–3 decimals), the full value on focus — polish —
  shots/move-50.png

### Selection: Superpose

### Focus

- Selection › Focus, the card — saw: a sentence cut off and two actions, Focus and "Keep this view" (the
  focus made a component); both already elsewhere: Focus in the selection's header, Keep this view on Scene's Focus row
  and its inspector — expected: the card removed; the header's Focus is the way in, Scene's Focus row the place to keep
  or unfocus it (decided by the author, 2026-11-30: "yes, remove the focus card") — minor — shots/focus-card.png

### The sequence band

- The band's join to the canvas — saw: a top border marks the band as the active panel, a visible seam — expected: a
  seamless transition as mocked in `@molstar/ui`'s Stage › Split › Sequence Overlay story; panels may still resize, no
  active-panel border — minor — shots/seq-band-border-1tqn.webp, shots/seq-band-border-1tqn-close.webp,
  shots/seq-overlay-story.webp
- The navigation bar (chains and indices) — saw: two rows, chain names over the index ticks (1JJ2) — expected: a much
  more compact bar, chains and indices in one row (as the Prism version) — major — shots/seq-nav-two-rows-1jj2.webp,
  shots/seq-nav-prism-1jj2.webp
- The zoom rail — saw: not visible at the default zoom (a dot and a faint line), and hovering it does nothing; a little
  zoom shows it well — expected: a rail option where it is always shown as when zoomed; hover works — major —
  shots/seq-rail-hidden.png, shots/seq-rail-zoomed.webp, shots/seq-rail-zoomed-end.png
- The band's scrolling (`question`) — saw: the area scrolls, and Seq\*'s default blocks the page's vertical scroll —
  expected: maybe scroll only past a certain height; Seq\*'s wheel handling customised for the band — minor
- Seq\*'s tracks in wells — saw: tracks drawn bare — expected: Seq\*'s wells (rounded track backgrounds); they look
  better and give the controls a visible place — polish — shots/seq-wells.webp
- Hover on a residue in the band — saw: no tooltip — expected: the hover label, at the bottom right or over the cursor
  per the settings — major
- Large assemblies (1RB8, 60 copies of A) — saw: the band repeats "A" sixty times with tick rows, reads wrong — expected
  a band that reads right for many copies of one chain (design it) — major — shots/seq-1rb8-band.webp
- Hover in a large assembly — saw: hovering a secondary-structure element highlights it in all 60 instances; a residue
  highlights one (one is right) — expected: one instance for both — major — shots/seq-1rb8-ss-hover.webp,
  shots/seq-1rb8-residue-hover.webp
- Text mode — saw: rows taller than the tracks, two scrollbars (the band's and the text's) — expected: the text at the
  tracks' default height, one scrollbar; the text's rendering iterated — minor — shots/seq-text-scrollbars.webp
  - SEQUENCE built it as a fixed 80 px text area (about 1.5 lines; dragging the band taller shows no more). The author,
    2026-11-30: "i think the text move should wrap around the lines, no? and perhaps have a 'compact mode' as well with
    not as tall rows?" — so: the text wraps into lines across the band's width, filling the band's height as it is
    resized (one scrollbar past it); a compact density with shorter rows as an option. The author, 2026-11-30: "and i
    think the 'column' should be alined to center .. since it wraps at 40 (? or 20? or ??) residue segments, no?" — so:
    a line holds a whole number of fixed segments (the segment length Seq*'s text uses), and the column of lines is
    centred in the band's width. To SEQUENCE's fix round.
  - Built (`9609a05a6`): each line carried two numberings at one height (every 5, and each 10-group's end: "40 42").
    The author, 2026-11-30: "Yes, one numbering" — the group ends only. To SEQUENCE.
- Shift+click on the band — saw: replaces the selection — expected: extends it — major

### Volume and density

- Scene › Extras › Density, the inspector's params (levels, opacity) — saw: changing a param scrolls the inspector to
  another place; a slider can't be scrubbed (opacity), the view jumps under the pointer — expected: the view stays put
  while editing, a drag runs to its end; likely the inspector redrawn on each change (a shared cause: fix it in the
  inspector's form, every view gains) — major — shots/density-scroll-23.png … shots/density-scroll-27.png
- The same inspector, its per-level settings (seen in the shots by the orchestrator) — saw: three runs of Shown, Level,
  Color, Opacity, Wireframe with no heading saying which level each is — expected: each group under its level's name
  (2Fo-Fc, Fo-Fc(+ve), Fo-Fc(−ve)) — minor — shots/density-scroll-25.png
- Scene, moving the selection from one row to another (the density channels) — saw: the inspector flashes its empty
  state between the two bodies — expected: the old body stays until the new one is ready, then swaps; no empty frame
  (a shared cause with the scroll above: the inspector's body replaced, not updated) — minor —
  shots/inspector-switch-a.png, shots/inspector-switch-b.png
- Scene › Extras › Density, a channel's inspector (2Fo-Fc, Fo-Fc(±ve)) — saw: only the source line and "Edit streaming
  in Density"; its level, colour, opacity and wireframe live only in Density's own inspector — expected: the channel's
  own settings edited in its inspector (the author, 2026-11-30: "yes, log that too") — major —
  shots/inspector-switch-a.png

### State tree

- The state tree (`Viewer/StateTree/The page`) — saw: a wide panel on the canvas's start side, its form beside the
  tree, no rail icon — expected: a docked side panel with its own rail icon, split as Scene (the tree above, the
  picked node's form and its actions below), as Prism's — major — shots/state-tree-story.webp,
  shots/state-tree-prism.png

### Animation

- The Animation tab — saw: missing — expected: a docked panel with its rail icon: Play (the animation, its params, Play
  and Stop) and Wiggle (mode, amplitude, Clear and Apply), every v5 animation and option reachable, as Prism's — major
  — shots/animation-prism.png

### Snapshots and Story

- Snapshots, the layout — saw: the list and the editor stacked without Scene's split — expected: split as Scene is (the
  list above, the picked snapshot's editor below, the shared `ViewSplit`) — major — shots/snapshots-panel.png
- Snapshots, picking a snapshot — saw: impossible to select one — expected: a click picks it (its editor below; a
  second click unpicks, as Scene) — blocker — shots/snapshots-list.png
- Snapshots, the toolbar's ⋯ (More) — saw: does nothing — expected: its menu opens — major — shots/snapshots-list.png
- Snapshots, Play — saw: no camera transition between snapshots, the view jumps — expected: the camera eases from one
  to the next (v5's transition, its duration a setting) — major
- Snapshots, Preview — saw: a Preview card, "Nothing to preview yet."; redundant — expected: removed (the snapshot is
  shown by picking it) — minor — shots/snapshots-preview.png
- Story (the book button) — saw: opens as a panel on top of Snapshots, not docked: it can't be resized, the panel under
  it can be hidden and the shell ends in a broken state; the Story shows only the arrows and "1 / 3", no title body or
  description (seen in the shot) — expected: docked as every panel (Anywhere else › panels docked); the snapshot's
  description shown — major — shots/story-button.png, shots/story-overlay.png, shots/story-over-canvas.webp

### Export: image

- Export › Image & animation, the Image/Animation switch — saw: labels only — expected: an icon and a label on each, as
  the other segmented controls — polish — shots/export-tabs.png

### Export: animation

- Export › Image & animation, Legend — saw: the switch changes nothing (no legend in the preview or the output) —
  expected: the legends drawn into the exported image and video — major — shots/export-legend.png
- Export › Image & animation, toggling Legend or Axes — saw: the whole UI flickers, as if unmounted and mounted again —
  expected: only the switch and the preview change (maybe the shared cause behind Density's scroll, Clipping's and
  Move's scrubbing, Scene's flash: a change redraws far more than it touches; one investigation) — major —
  shots/export-legend.png

### Export: files

- Export › Session & state, "mod+S" in the footer — saw: an unresolved shortcut name — expected: no shortcut shown
  here, the save has none; wherever a shortcut is shown, the shared key pattern resolves "mod" to ⌘ or Ctrl (decided
  by the author, 2026-11-30: "remove the shortcut, and point to snapshots") — minor — shots/export-session.png
- Export › Session & state, Duration (ms) — saw: a snapshot's display time among the save options — expected: removed;
  a line pointing to Snapshots to prepare the session, saying a snapshot with the default settings is made otherwise
  (decided by the author, 2026-11-30, as above) — minor — shots/export-session.png
- Export › Session & state, the first field (seen in the shot by the orchestrator) — saw: an unlabelled field showing
  "From the loaded entries" — expected: a labelled field (the file's name?), as the rest of the form — polish —
  shots/export-session.png

### History and the Log

- History, a step's actions — saw: every action listed under its step (ten under one VMD command): chatty — expected:
  the first 2–3 shown, the rest behind "+N more"; repeats merged ("Remove component ×3"); the first action not
  repeating the step's title ("VMD: mol pdbload 1cbs" twice) (decided by the author, 2026-11-30: "yes, collapse history
  steps as you suggest") — minor —
  shots/history-chatty.png
- The Log, the filters button's menu (Success, Debug) — saw: a wide popover hanging off the panel over the canvas, its
  items centred, no sign of which are on — expected: the shared menu pattern: anchored to its button inside the panel,
  items on the start edge, each a checkable item showing its state — minor — shots/log-filters-menu.png

### Help

### Settings

- Settings › Theme — saw: the choice (Auto, Light, Dark, Blue, High contrast) is forgotten on reload — expected: kept in
  `localStorage`, every read and write in try/catch (the default when unavailable); `apps/struct-viewer`'s HTML page
  reads it in an inline script before the app loads and sets the theme and background on the root, so a dark theme
  never blinks white (the author, 2026-11-30) — major — shots/theme-menu.png

- Settings and Canvas settings as one tab — saw: two panels, two searches (Settings: Appearance, Camera,
  Performance, Advanced, Behaviors, Storage; Canvas settings: Background, Lighting and effects, …) — expected: one
  Settings panel, one search over both; the canvas groups first, marked as part of the scene (saved in snapshots and
  sessions), the app's preferences after (kept per person); the canvas toolbar's button opens it at the canvas groups
  (decided by the author, 2026-11-30: "yes, merge them into one settings tab") — minor — shots/settings-panel.png, shots/canvas-settings-overlay.png

### The command menu

- The command menu on an empty plugin — saw: Browse (Preset, Styles, Sequence, Select), History, Behaviors; nothing to
  load — expected: loading first (Download structure, Open files, …) when nothing is loaded; commands ranked by a
  declared priority and the plugin's state (`question`: a priority field on a command) — major — shots/cmd-empty.webp
- The command menu, aliases — saw: "fetch" finds only the extensions' Fetch commands — expected: a command declares
  aliases ("fetch", "load", "open" find Download structure) — minor — shots/cmd-72.png
- The command menu, Download structure's form, Enter — saw: sometimes the field loses focus and nothing runs —
  expected: Enter runs from any field, focus kept — major — shots/cmd-73.png
- The command menu, a form's chips — saw: bare values ("off", "on", "Label", "Default", "Frames"): which param is
  "off" is not said — expected: each chip names its param (a label, or the name on hover and focus) — major —
  shots/cmd-73.png, shots/cmd-74.png, shots/cmd-75.png
- The command menu, a form's params — saw: every param inline as chips, too complicated — expected: the defaults
  (the few a person sets: source, ID) inline, the extras under Options — major — shots/cmd-73.png
- The command menu, the Download commands — saw: Download, Download density, Download file, Download structure, Export
  side by side with no word on which to use — expected: each result with a short description of what it loads; the
  data commands' names reviewed — minor — shots/cmd-76.png
- The command menu › Preset — saw: opening the group previews its first preset at once (the menu fades, "Preview:
  Automatic") before any choice — expected: preview only once the person moves through the list (an arrow key or a
  hover) — major — shots/cmd-preset-preview.webp

### The PyMOL / VMD console

### Assembly symmetry

- Scene › Extras › Assembly symmetry on a structure without it (a Model Archive entry, ma-bak-cepc-0003) — saw: a click
  ("Loads when opened") makes the row disappear, no message — expected (decided by the author, 2026-11-30: "yes, go
  with that rule"; built by SHELL, the rule in the ui `_spec`): one rule for every lazily checked row or action: (1) what can be known cheaply
  before (the stub's applicability on the entry's source and kind) is never offered; (2) an answer found only by running
  never removes the row under the person's hand: the row stays, muted, its reason as its description ("Not available:
  RCSB PDB has no symmetry for this entry"), its actions disabled with that reason, and the status line says it once;
  (3) the row can be dismissed (its ⋯ › Hide), and a later load re-checks it — major — shots/symmetry-row-before.webp,
  shots/symmetry-row-gone.png
- Scene › Extras › PAE's compact body (seen in the shot by the orchestrator) — saw: a child line "N..  Fetch PAE (Model
  Archive (modelarchive.org))": a cut label "N.." before the action and the source named twice — expected: the
  compact body's action alone ("Fetch PAE"), the source once on the row — minor — shots/symmetry-row-gone.png

### Model Archive and the PAE

### Video export

### Embedded, compact and phone

- The Mol* button that brings the hidden panels back — saw: labelled "Show the views" (its tooltip and accessible name)
  — expected: "Show controls" (v5's `showControls` says the same), the hiding one "Hide controls" (decided by the
  author, 2026-11-30: "yes, rename it to show controls") — polish — shots/show-controls.png

- The canvas toolbar's Expand menu, Fullscreen — saw: disabled by default — expected: enabled where the browser allows
  it (disabled only with its reason) — major — shots/canvas-fullscreen.png
- The layout's modes — saw: Expand viewport and Fullscreen only — expected: v5's layout reachable: expanded (the
  window), expanded to the browser's fullscreen (`expandToFullscreen`), controls shown or hidden, the controls' display
  (outside, portrait, landscape, reactive), each region full, collapsed or hidden (`regionState`) — major —
  shots/canvas-fullscreen.png
- The canvas toolbar's view menu — saw: a "View options" header (redundant: the button says it); a divider between
  every item; the shortcut in the label ("Measure (M)"); Spin with no on/off state (seen in the shot by the
  orchestrator) — expected: no header; dividers between groups only; the shortcut as the shared key hint at the end;
  Spin a checkable item (decided by the author, 2026-11-30: "yes, drop the view options header") — minor —
  shots/canvas-view-menu.png
- The view menu › Sequence — saw: opens the command menu's Sequence group; the view menu stays open behind it (seen in
  the shot by the orchestrator) — expected: opens Scene with the Sequence row picked, its inspector below; a menu
  closes when its item runs (decided by the author, 2026-11-30: "yes, open scene with the sequence row") — minor —
  shots/canvas-view-menu-sequence.webp
- The view menu, Illumination and XR — saw: missing (v5's viewport has both toggles) — expected: both in the view menu
  (the author): Illumination a checkable item; XR shown when the browser offers it, entering and leaving the session
  — major — shots/v5-illumination-xr.png
- The canvas toolbar's Expand button and its menu — the button stays a one-click toggle (Expand viewport, used often),
  its menu removed; Fullscreen and the layout's modes (above) move into the view menu as a Layout group (decided by
  the author, 2026-11-30: "yes, keep expand button, move modes to view menu") — minor — shots/canvas-expand-menu.png

### Anywhere else

- Every panel, actions vs content (the author, 2026-11-30: the UI feels like "all text", it is not clear which is an
  action) — saw: actions drawn as text rows beside content rows (Selection's header, Measure's actions, Color's Clear
  all and Reset) — expected: one shared `@molstar/ui` rule: an action is a button (icon and label, a hover and a press
  state, disabled with its reason), content is a row; mocked in Storybook with the selection header, approved before
  the views change — major — shots/selection-header.png, shots/measure.png
- Every panel, a sub-panel's expander (Measure's "Options for every measurement", Clipping's "Settings", and more) —
  saw: the full-width expander, its title in the accent colour and the chevron at the far end, the same weight as a
  card's header — expected: the concise expander (a label and a chevron beside it, as Download structure's Provider and
  Options) for every sub-panel and options group; an unfolded child's content inset from the card's edge (Clipping's
  Kept whole, Position and size, Settings show it flush); a rule in the ui `_spec`, every view swept — minor —
  shots/expander-full-measure.png, shots/expander-full-clipping.png, shots/expander-concise.png
- The canvas, selecting with Shift held — saw: no preview; only the hovered residue highlights — expected: v5's
  behaviour: with Shift held, the hover highlights everything a Shift+click would add (the range from the last
  selected element to the hovered one), then the click extends to it; one shared selection gesture, the same
  everywhere a selection is made (the canvas, the sequence band and its Shift+click entry above, any list of residues)
  (the author, 2026-11-30: "it should be consistent across everything") — major — shots/canvas-shift-preview.webp
- Every toast that closes by itself ("Selection cleared · Restore", "Placed '1TQN' · Undo") — saw: no sign it will go
  — expected: one shared toast pattern: a thin timer band draining to its close, paused while hovered or focused
  (and the timer with it), a still band under reduced motion; its action (Restore, Undo) drawn as an action, not text
  (decided by the author, 2026-11-30: "yes, add the timer band") — minor — shots/toast-restore.png
- Every edit, an optimistic transaction (`question`, the author, 2026-11-30: "some concept of an 'optimistic
  transaction' which we use consistently across the entire app where appropriate … combined with 'transaction
  manager' on the root reactive model") — saw: a family of symptoms where an edit's round trip through the plugin's
  state shows through: Scene's flash and the representation stuck "loading" after an entity's eye; Density's
  inspector jumping and its empty frame between rows; scrubbing broken in Density, Clipping, Move; Clipping refusing
  None mid-choice; the whole UI flickering on Export's Axes and Legend. Measured by the orchestrator on Export's Axes
  (a mutation and resize observer, the app built at `b24b4ad38`): 12 DOM mutations, no subtree replaced, no resize; so
  that flicker is not a view remount (the views' reactive use looks right there) but likely the preview's render or
  the state's round trip — expected: one design, mocked and specified before any fix: an edit shows at once in the UI
  (the optimistic value), a drag is one transaction (begun on press, updated live, committed on release: one history
  step), a failure rolls back with its reason; a transaction manager on the root model keys pending transactions
  (the latest per key wins), tells views pending vs committed, and serialises them against the state; then each
  symptom above re-checked against it — major — the design: `design-transactions.md` (drafted 2026-11-30; its six
  questions answered as recommended, the author, 2026-11-30: "yes, answer the questions as recommended"; revised so
  the optimistic value is the whole UI's source of truth: "the 'optimistic part' should become the source of truth for
  the entire UI")
- Every side panel docked (Story, Canvas settings, and any panel opened on top of another) — saw: some open as a layer
  over the current panel: no resize, the panel under them can be hidden, the shell left in a weird state — expected:
  one rule: every panel docks in the side slot as Scene does (resizable, one at a time, the rail's state true) — major
  — shots/story-over-canvas.webp, shots/canvas-settings-overlay.png

## Categories

Sorted by the orchestrator, 2026-11-30, after the walk ("i think this is everything for now"). Every entry above lands
in one bucket, named by its area and a few words; each bucket names its lane in `plan.md`. Entries the author already
decided are marked (d); `question`s go to the review gate (Gate 1) unless answered.

### Shared patterns (`@molstar/ui`): one rule, every view

- **Transactions and stable identity** (TX): Every edit, an optimistic transaction (d, the design); the symptoms it
  names are fixed in the views by STATE.
- **Mocked first** (MOCKS, then PATTERNS): actions vs content (d: mock first); Selection's header (d: mock first);
  Measure's actions; the row pattern (eye, options, ⋯; Measure's options); the concise expander with its child inset
  (Clipping's Kept whole and the rest); the toast's timer band (d); the inspector header's reset (d).
- **Without a mock** (PATTERNS): menus (the Log's filters, the view menu: no header (d), group dividers, checkable
  items, key hints, a menu closes when its item runs); "mod" resolved in every key hint; Select's segmented controls with
  icons (Color's Kind, Export's Image/Animation); the multi-select's dialog lazy (slice-4, carried); the docking rule
  (every side panel docked: Story, Canvas settings, the panel under them; Settings closing the PAE pane, slice-3,
  carried); numbers at a fixed precision (Move's Position); Home's descriptions (`question`).

### Views: one view's bugs

- **State and edits** (STATE, after TX): Scene's eye flash and the representation stuck "loading"; Density's
  inspector (scroll, scrubbing, the empty frame between rows, a channel's own settings, the levels' headings); Clipping's
  and Move's scrubbing; Clipping's None (d: refused at close); Export's Axes/Legend flicker and Legend doing nothing;
  History's steps collapsed (d); Scene's second click unpicks; Selection bar › Hide's toast.
- **Selection** (SELECTION): Color (Reset dropped, ✕ per entry, Clear all in the footer; d); Show as and Make a
  component one card (d), its Name from the selection, its hint, the bar's Show as opening the card; Clipping (the
  shape in Cut (d), the draw gesture (mocked), the outside button, "Distance of Distance"); Measure's actions and
  options (on PATTERNS' rules); Move (the closest component (d), the handles' action, the structure picker, Position's
  precision); Focus's card removed (d); the Shift preview and extend, one gesture everywhere (d) — the band's
  Shift+click with it.
- **The shell** (SHELL): Settings merged with Canvas settings (d); the theme kept and read before load (d); the state
  tree a docked panel; the Animation panel; Snapshots (the split, picking, ⋯ More, the camera's transition, Preview
  removed, Story docked with its description); the view menu (Illumination, XR, the layout's modes, Expand kept as
  one click (d), Sequence opening Scene (d)); Fullscreen enabled; Show controls (d); Scene's Extras (d) and its Unit
  cell; the quick Types with the surfaces; Export's session form (no shortcut, Snapshots' pointer (d), the unlabelled
  field); the command menu (loading first by a declared priority, aliases, Enter keeping focus, chips naming their
  param, defaults inline and extras under Options, the Download commands described, Preset's preview after a move);
  Select mode squeezing Scene's panel (slice-4, carried); an unavailable async row stays with its reason (the rule,
  decided), Assembly symmetry's applicability, PAE's compact body's label; the docking rule (PATTERNS' item 6, moved 2026-11-30:
  cards a shell layer, stage panes persistent cards; the fix: hidden docked views); the "Density streaming" command's
  Structure field taking a ref, not a name (STATE's look).
- **The sequence band** (SEQUENCE): the seamless join; one-row navigation; the always-shown rail and its hover; the
  wells; the hover label; large assemblies (mocked); a secondary element's hover in one instance; Text mode; the band's
  scrolling (`question`).

### Design questions for the author (Gate 1, the review; answered 2026-11-30: "Yes, as recommended")

- **The mocks approved** (the author, 2026-11-30: "otherwise i think the mocks are fine"), with the notes below; the
  mocks' own open questions keep MOCKS' recommendations (New component in an Action select, Draw off after one cut, one
  block per entity, the band's well as text at 8 %, the toast band's colour, the command chips' inline params, the
  toolbar in the control fill, Focus and Clear first in the toolbar, the node's actions under one heading, the filter
  by labels).

- MOCKS › actions vs content, Selection's action grid (the author, 2026-11-30: "i wonder if this is taking too much
  space just using an icon toolbar wouldn't be better?") — the orchestrator's take: one row, the shared toolbar
  pattern: Focus, Clear, Select all, Invert as icon buttons (tooltip and accessible name, the verb), Expand to and
  Around as short labelled menu buttons with their chevron (their icons say too little alone); labels shown on the
  icon buttons only when the panel is wide enough. `shots/mock-action-grid.png`
- MOCKS › Clipping's Cut and the draw gesture (`clipping-cut--cut`, `--draw`): approved (the author, 2026-11-30: "ok
  that looks good, let's try that"). Built by SELECTION: a draw mode on the clip tool (armed by Draw, off after one cut,
  Escape cancels); the press's depth from the point under the pointer, or a camera-facing plane through what is drawn;
  box a dragged rectangle extruded, sphere a centre and radius, plane the dragged screen line with the view direction,
  cylinder along the view; the preview on the live representations as the handles' drag does; the release one
  `clipping.add` as one transaction (one step); the handles after. Checked first: the depth under the pointer in the
  engine (the measurements' picking).
- MOCKS › rows and folds (`rows-and-folds--measure`): a row's unfolded options in a well, not indented (the author,
  2026-11-30: "i think the 'in a well' option is better"); the well offset on the start side (its edge on the row's
  text column, under the row's label, not the panel's edge) instead of a full-width well with extra inner padding
  ("maybe the well should be 'offset' on the left instead of having the extra padding inside?"); the well becomes the
  shared row pattern's.
- MOCKS-2 › rows and folds: the well's start margin smaller (the author, 2026-11-30: "i think the margin of the well could
  be smaller"): about one spacing step in from the row's start (under the row's icon), not the full text column; applied
  by PATTERNS when it builds the row pattern, the story updated with it. `shots/mock-well-margin.png`
- MOCKS-2 › the state tree's +: dropped, and no root row; the root's actions are loading, and loading is Home's
  (decided by the author, 2026-11-30: "i dont think we need that, since the root will always get populated from
  Home?"); an empty tree points to Home. `shots/state-tree-plus.png`
- MOCKS › Show as (`show-as--card`): the Add / Replace / Component control gets a row label, "Action" (the author,
  2026-11-30: "maybe the add / replace / component needs a header? something like 'Action'?"), a form row like Type's;
  seen with it by the orchestrator: Type said twice (the strip's "Type Cartoon" and the Type select's row): one of the
  two labels goes.
- MOCKS › the toast (`toast-and-reset--toasts`): 5 s by default, not 8 (the author, 2026-11-30: "8s too much by default
  for these? maybe 5?"); a setting; hover and focus still hold it; an error keeps no band and stays until closed;
  Restore and Undo stay reachable in History after the toast goes.
- MOCKS, missing: the state tree (the author, 2026-11-30: "also missing a mock for the state tree"): a docked panel with
  its rail icon, split as Scene (the tree above with its filter and +; the picked node's form and its actions below:
  Update, then the node's actions folded), the panel's states (empty, a long tree, a failed cell with Retry, narrow,
  dark, RTL), Prism's as the precedent (`shots/state-tree-prism.png`); added in the bulk update.

- Home's descriptions: on the header's tooltip, a short line inside when open (recommended).
- The band's scrolling: scroll past a height only, the page's wheel passing through otherwise (recommended).
- A command's declared priority (recommended: yes, loading first while nothing is loaded).
- Scene's tree hugging its rows (slice-4; recommended: yes, as Snapshots' list).
- Escape: an open overlay before a canvas tool (slice-4; recommended: as now).
- A run's `invalid` before an extension's part loads (slice-4; recommended: keep `failed` with the code).
- The PAE glyph (slice-3): with the PAE items, slice-6.

### Engine

- An entity's hidden state a cell flag without a version (d, TX's question 3; built by STATE).
- Export's preview through the main canvas (suspected cause of the flicker; measured first by STATE).
- A secondary element's hover in one instance of a large assembly (SEQUENCE asks if it is the engine's loci).

### Later (slice-6 or after)

- The PAE items (the secondary tone, the faint diagonal, the legend's names, the glyph): with the extensions' pass.
- `packages/struct/TODO.md`'s list and the extensions' TODOs (above): slice-6's plan picks them.
- `move.set` drops a structure's streamed density channels; moving it back and turning streaming on again does not
  restore them (found by TX, 2026-11-30; older behaviour, the move command untouched): to STATE's Move item.
- Watched, no lane (B6, each with its seed): `video-export/src/_test/struct-viewer.test.tsx` › "the stub adds the
  output only…" red at the base with `--sequence.shuffle --sequence.seed=4711` (`expected 'loaded' to be 'stub'`: an
  earlier file loads the extension; found by TX, confirmed by the orchestrator, 2026-11-30); the export test, `pairs-filter-bins`, the representative test under load, `webgpu-bundle-frag-
  depth`, Help's spills under load; a Scene row's click closing the panel (a guard test stands).
