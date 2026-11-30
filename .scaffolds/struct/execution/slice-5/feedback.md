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

### Scene

### Selection: Color

### Selection: Show as

### Selection: Clipping

### Selection: Measure

### Selection: Superpose

### Focus

### The sequence band

### Volume and density

### Snapshots and Story

### Export: image

### Export: animation

### Export: files

### History and the Log

### Help

### Settings

### The command menu

### The PyMOL / VMD console

### Assembly symmetry

### Model Archive and the PAE

### Video export

### Embedded, compact and phone

### Anywhere else

## Categories

Filled by the orchestrator once the walk is done; every entry above (the carried ones included) lands in exactly one,
with its line kept as written. The plan is written from this section: the shared patterns first (one fix closes many
entries), then the views, with the design questions answered at Gate 0 and the engine items asked one by one.

### Shared `@molstar/ui` patterns

### One view's bugs

### Design questions for the author

### Engine

### Later (slice-6 or after)
</content>
</invoke>
