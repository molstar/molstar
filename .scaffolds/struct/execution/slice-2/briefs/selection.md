# Lane SELECTION: the selection, what you do with it, the measure tool

**Model**: strong (a view that designs a mechanism: `tool.set`, G1-1). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/selection`. Beside you: FIDELITY (the plugin's load commands, Home, ui's shell header and a
header-and-body pattern, Scene's structure row and the quick section's swatches).

**Why**: slice-2, stage B ([plan](../plan.md); the slicing plan's SELECTION row: the atom and canvas menus, the
selection bar, the Selection panel (layers, show as, components, measure and label, focus, clipping, superposition,
move), the measure tool; ui rows: the context menu's title row and per-item picture; mock retired `Mocks/Selection`).
GATE 1 (the author, 2026-11-26, "as recommended"): G1-1, a `tool.set` mechanism in the core feature so a tool claims
the canvas's clicks; SCENE placed the measurement inspector here; MENU left EC-13 (a command's count) here. The
author's rules (loop.md › What this slice adds): v5's fidelity kept; panel chrome one pattern; a look bug is a shared
`@molstar/ui` pattern.

**Read first**: `.scaffolds/struct/design/` views.md › Selection (optional), Focus and measurements; selection.md;
interaction.md (pointer bindings, modes, tools); ux-principles.md (the interaction matrix: the selection summary,
canvas and atom menus; Core tasks "Measure a distance", "Show a ligand's surroundings", "Hide the solvent"); themes.md
(layers); commands.md (selection, representation, component, measurement, clipping, superposition, focus, move);
edge-cases.md (EC-13 and the selection's); v5's controls this replaces, field by field: `packages/plugin/ui/src/structure/`
(`selection.tsx`, `measurements.tsx`, `superposition.tsx`, `focus.tsx`, `quick-styles.tsx`) and the actions they run;
the mock `packages/struct/storybook/src/_stories/mocks/Selection/`; the viewer as built (`_spec`: Scene's quick section,
the command menu's `viewer.menu.open`, the stage's overlays); the plugin's measure tool (`features/measurement/`).

**Items**, a commit at each:

1. **`tool.set`** (G1-1): the core feature's mechanism by which a tool claims the canvas's clicks while active
   (Escape and another tool release it; the pointer bindings yield to it); the measure tool on it, its picks from canvas
   clicks at `config.interaction.granularity.measure`; designed in interaction.md's and commands.md's lines and the
   plugin's spec. Proof: plugin tests (a click picks while the tool is on; Escape releases; the bindings act again).
2. **The Selection panel** (headless model and view): the summary block and its menu (history, named selections,
   Invert, Expand, Around), the empty hints by mode with Select on the canvas, the action sections in order with one
   Apply each and the reason when greyed (Color/Transparency/Glow/Material and the applied layers, Show as, Make a
   component, Measure and label with the measurements made and their inspector, Clipping, Superpose, Focus, extension
   sections). Proof: Node and jsdom tests per section, F-SEL/F-MEAS/F-SUP/F-CLIP rows in titles.
3. **The selection bar** over the canvas (Color, Show as, Hide, Clear, the summary as a menu) and the **atom and canvas
   menus** (ui's context menu with its title row and per-item picture); each entry through its command. Proof: tests.
4. **v5's fidelity**: every control of v5's Selection, Measurements, Superposition, Focus and quick styles reachable
   (a table in your report: v5's control → where now); a missing command argument added to the plugin's command.
   Proof: the table and tests for what you added.
5. **EC-13** (a command's count): the selection's count in its commands' completions as the edge case says. Proof: a
   test naming it.
6. **The mock retired**: `Mocks/Selection` deleted, a `Viewer/Selection` story over the real plugin. Proof: the
   Storybook's type check. **Spec**: the viewer's `_spec` › Selection, the plugin's for `tool.set`.

**How**: headless first; commands for every action; swatches with a Uniform choice open ui's picker on a second press
(FIDELITY makes it the swatches' common behaviour: reuse it once merged, else coordinate through the report); minimal
code (a file past 800 lines is a question, past 1500 a failure); code and specs cite spec sections, never `.scaffolds`
design files.

**Where**: a worktree on `struct/selection`. Touches `packages/struct/viewer/src/views/selection/`, the stage's overlay
for the bar, the plugin's core feature (`tool.set`) and `features/measurement/`, `selection/`, their tests, specs,
commands.md's lines, interaction.md's tool line, `packages/ui/src/components/context-menu/` (the two rows),
`Mocks/Selection` and its story. Out of scope: FIDELITY's files. Headers: the repository's rule (`@author` of the git
user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`,
`packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space. Never touch the
network. Don't use the browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
the scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or `tool.set` needs an engine change.

**Report** (under 600 words): commits; each item with its proof; checks with exit codes and counts; `tool.set`'s design
lines; the v5 table; changed expectations with why; drift and followups; the changelog text; what to look at in the
pane (story ids, gestures: Measure a distance on the canvas, Color a selection, Hide the solvent).
