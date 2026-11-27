# Checklist: slice-2

<!-- Stage 0: the plan -->
- [x] GATE 0: `plan.md` agreed, its five questions answered (the author's words in the tick's commit); the briefs written

<!-- Stage A: the surface and the shell (waves 1–2) -->
- [x] **PUBLIC** (`51980a6e8`) (`briefs/public.md`, strong) the root's public surface and its names sheet (G-11); stock formats and presets as values, `loci`; the root-only probe (B9); the origin sweep test (B2); examples on the root only; G-6's answer
- [x] **CMDS** (`0bfc24a30`) (`briefs/cmds.md`, strong) the commands two or more views need: measurements, `representation.show`/`hide`, `scene.pick`, `camera.save-view`, the `sequence.*` family; probes and conformance
- [x] **FORMS** (`da83c50d4`) (`briefs/forms.md`, fast) every params-form row (slicing plan)
- [x] **SHELL** (`90fe383a8`) (`briefs/shell.md`, strong) the shell, the stage, `domPorts()`, `domCanvasHost` (replacing the Storybook's), `apps/struct-viewer`
- [x] **HOME** (`913e46207`) (`briefs/home.md`, fast) Home, its load actions and drop
- [x] **ENGINE2** (`2b94d6366`) (`briefs/engine2.md`, strong) the engine asks Gate 0 agrees (G2-2): click slop, streaming without a canvas, a state retry; each measured
- [x] **FIX** (`28f25d29f`) (`briefs/fix.md`) `fixes.md`'s open items (slice-1's three carried) after stage A
- [x] GATE 1 (`gate-1.md`; the author: G1-5 to a common library, "rest as recommended")

<!-- Stage B: the views (waves 3–6); each deletes its mock at merge -->
- [x] **FIDELITY** (`1c417d861`) (`briefs/fidelity.md`, strong; the author's look, 2026-11-26) v5's load actions in full through the plugin's commands and Home; the panel header as one ui pattern
- [x] **SCENE** (`61aa8fbfb`)
- [x] **MENU** (`a9cadefd8`)
- [x] **SELECTION** (`29a4d7813`)
- [x] **HOVER** (`briefs/hover.md`, strong; the author's look, 2026-11-26) the hover drawn on the canvas; the label's place configurable (v5's bottom right)
- [x] **LAYERS** (`briefs/layers.md`, fast; the author's look, 2026-11-26) an applied layer's row as one ui pattern: its swatch drawn, its value editable, reorder and remove
- [x] **QA-LAYOUT** (`briefs/qa-layout.md`, strong; the quality pass, the author, 2026-11-26) layout rules, a Chrome check over every story, the shared fixes
- [x] **QA-FIDELITY** (`briefs/qa-fidelity.md`, strong; the quality pass) v5's actions run with their defaults and URLs; the stories' security; Allow once
- [x] **FOCUS** (`briefs/focus.md`, fast; the author's word, 2026-11-26) Focus as a Scene group, v5's focus options in the inspector
- [x] **CLIPPING** (`briefs/clipping.md`, strong; the author's look, 2026-11-26) Prism's clipping in Struct*: cuts, editor, settings, 3D handles, drawings
- [x] **SUPERPOSE** (`briefs/superpose.md`, fast; the author's word, 2026-11-26) each structure's contribution picked per method, as v5
- [x] **INTERACT** (`briefs/interact.md`, strong, HOVER's agent; the author's batch, 2026-11-26) empty-canvas clicks, granularity highlight, All instances, the toolbar's mode and More, Spacefill, stale refs
- [x] **HOME-2** (`briefs/home-2.md`, strong, QA-FIDELITY's agent; the author's look, 2026-11-26) Download as v5's, params per source, the help's padding, right-aligned descriptions
- [x] **SCENE-2** (`briefs/scene-2.md`, SCENE's agent; the author's batch) a simpler Focus, focus from Entities, Entities' ligand residues and ids
- [x] **LOOKS-2** (`briefs/looks-2.md`, LOOKS' agent after SETTINGS; the author's batch) element-symbol carbon colors, the preview at scale, quick rows first, theme ↔ background
- [x] **SELECTION-2** (`briefs/selection-2.md`, SELECTION's agent, between CLIPPING and MOVE; the author's look, 2026-11-26) the summary's "…" unloaded; Measure as Prism's (a click adds), measurements editable
- [x] **MOVE** (`briefs/move.md`, strong; the author's word, 2026-11-26) Prism's move and v5's transform: handles, section, Reset
- [x] **SINGLE** (fast; the author's question, 2026-11-26) a single-file `struct-viewer.js` with every lazy part inlined, built with the app, a Chrome smoke check
- [x] **LOOKS**
- [x] **SUPERPOSE-2** (fast; the orchestrator's look) the method strip, the reference's label, the closed section's stray button, the options folded
- [x] **HIST-LOG** (`briefs/hist-log.md`, a fresh agent; the slicing plan's B, 3) History, the Log, tasks with parts
- [x] **SETTINGS** (`briefs/settings.md`, LOOKS' agent) — with a Behaviors section listing every optional behavior with its toggle and params through the plugin's generic behavior commands, the focus surroundings first (the author, 2026-11-26: "add the focus behavior toggle to the settings panel too"); the canvas settings searchable, no heading over a one-item section (the author's batch, 2026-11-26: "the canvas settings sucks")
- [x] **HELP** (`briefs/help.md`, a fresh agent; the slicing plan's B, 4) Help, Change keys, the canvas's bindings read
- [x] **SNAPSHOTS** (`briefs/snapshots.md`, a fresh agent; with slice-1's playback bar) the list, the editor, the Story card, Save, Open, share
- [x] **EXPORT**
- [x] **EXPORT-2** (`briefs/export-2.md`, `616ca33a7`; the author's look, 2026-11-27) a resizable crop, Auto-crop by default, a quiet preview, the busy overlay's threshold, a slot for Animation
- [x] **ORDER-FIX-3** (`1e9f7d3c1`; in-file shuffle of the chained Snapshots tests out of scope by design) SNAPSHOTS' tests in shuffled orders (snapshots-view, story-card, story-open) and an unshuffled cross-file failure
- [x] **SELECT-3** (`briefs/select-3.md`, `eb0239b2c`; the author, 2026-11-27) Select mode additive, a click toggles (v5's); the color picker's lost swatches
- [x] **CLIPPING-2** (`briefs/clipping-2.md`, `db75b4936`; the author, 2026-11-27) the handles end with the section; the section redone from the core tasks
- [x] **SEQ-BAND-2** (`briefs/seq-band-2.md`, `e08a04055`; the author, 2026-11-27) Prism's band on the canvas's ink in its own section
- [x] **SEQ-BAND-3** (SEQ-BAND-2's agent, `1a1e494e9`; the orchestrator's look, 2026-11-27) the band opens at its content's height, capped, a drag kept; its legend off by default
- [x] **TOOLBAR** (`briefs/toolbar.md`, `8bc9f017d`; the author, 2026-11-27) Clear focus on the toolbar while focused; Esc clears the focus and the selection; Expand on the toolbar; a telling icon for More
- [x] **LOOKS-3** (`briefs/looks-3.md`, `7f632c11a`; the author, 2026-11-27) preset previews at the applied quality; the tooltip off the preview
- [x] **HIST-LOG-2** (the author's look, 2026-11-27) the Log with History in one panel, its filters a few icons and a popover — carried to slice-4 (the re-plan, 2026-11-27)
- [x] **FORMS-2** (`briefs/forms-2.md`, `642c5bd67`; the author's look, 2026-11-27) a rule for segmented controls applied in every view; Settings' row hover (an unregistered icon)
- [x] **LEGENDS** (`briefs/legends.md`, `1c35e33da`; the author's look, 2026-11-27) legends out of the quick section, in the params form; Show legend in Scene's row menu; no empty legend
- [x] **SEQ-BAND** (`briefs/seq-band.md`, a fresh agent) the band, the Sequence node's inspector, trajectory frames
- [x] **VOLUME** (`briefs/volume.md`, a fresh agent; `f3966d5c5`) volumes and their representations in Scene, the inspectors, Density's streaming form
- [x] **ORDER-FIX-3** (fast; `1e9f7d3c1`) story-card's layout timer idle, volume-view waits for the level
- [x] **PARTICLES** (`briefs/particles.md`, a fresh agent; `12ea18efd`) particle lists in Scene: rows, targets, inspectors, frames
- [x] **STATE-TREE** (`briefs/state-tree.md`, a fresh agent; `1bd875fbb`) the state tree page, the cell's column, v5's actions, node selectors
- [x] **PLACES** (`briefs/places.md`, a fresh agent; `f00e10f4d`) the stage pane, overlays, menu rows, conditional tabs, row parts, editors, sequence tracks, a stand-in in every place; the fake plugin deleted
- [x] **VOLUME-2** (`briefs/volume-2.md`, `423179b1b`; the author's look, 2026-11-27) the level rows show and take their value; streamed density's histogram; scrubbing a map's level
- [x] **PROGRESS** (`briefs/progress.md`, `4d97a1ed9`; the author, 2026-11-27) a download's pill shows its progress (bytes, a bar) from its parts; legends off by default; no blink on a panel resize (the canvas sized and drawn in one callback)
- [x] **SEQ-LEAK** (SEQ-BAND-2's agent, `0724eedd2`; two lanes' runs) seqx's failed mount left its theme observer, erroring in ui's tests
- [x] **PROGRESS-2** (PROGRESS's agent, `9987fc743`, with PROGRESS-3 `f95dc8fb9`; the orchestrator's look, 2026-11-27) the pill never under the scale bar; no engine part names
- [x] **SELECTION-ANY-2** (SELECTION-ANY's agent, `b3a3b810b`; the orchestrator's look, 2026-11-27) structure-only actions greyed with their reason in the app on a selection of other kinds; Expand to and Around from any part
- [x] **CLIPPING-3** (the author, 2026-11-27; with `clipping/index.ts` split, 810 lines) one representations field (a summary, a checklist with All and None, labels, search) for Through, Cuts through and Selection's Representations — carried to slice-4 (the re-plan, 2026-11-27)
- [x] **SELECTION-ANY** (`briefs/selection-any.md`, `4c2f1d3cb`; the author, 2026-11-27: "our 'selection manager/model' should be able to persist any kind of selection") a selection of any kind by node, consumers filtering, granularities per kind (`drafts/selection-any.md`, for the author's word)
- [x] **SCENE-OTHER** (PLACES' leftover) Scene's other rows: a row kind with its body, Open with Enter or double-click, busy, the inspector's primary action, EC-222, EC-40 (a refresh on outside state), EC-224 — carried to slice-3 (the re-plan, 2026-11-27)
- [x] GATE 2 — carried to slice-4 (the re-plan, 2026-11-27)
- [x] **FIX** `fixes.md`'s open items after stage B — carried to slice-4 (the re-plan, 2026-11-27)

<!-- Last -->
- [x] NOVICE over the app (desktop and phone, light and dark) — carried to slice-4 (the re-plan, 2026-11-27)
- [x] MEASURE (the slicing plan's slice-2 rows; minimal +140 kB; the viewer's bound from SHELL) — carried to slice-4 (the re-plan, 2026-11-27)
- [x] GATE 3: the author uses `apps/struct-viewer` — carried to slice-4 (the re-plan, 2026-11-27)
- [x] FINALIZE (2026-11-27, the record `records/slice-2/2026-11-27-slice-2.md`): the unticked items carried; reconcile (`ff963ef42`); `foldback.md` with the author's decision, applied (`c1704e738`); the gate carried to slice-4 (GATE 3); the record; slice-3's plan and loop; clean up (no worktree or branch left)
