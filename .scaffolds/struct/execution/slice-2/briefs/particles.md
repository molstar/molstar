# Lane PARTICLES: particle lists in Scene, their inspector, targets and frames

**Model**: strong. **Owner**: a fresh agent. The plugin's particles feature exists from slice-1
(`features/particles/`); the viewer's rows and inspector are to build. **Base**: `struct-viewer`, in the worktree given
at launch (already reset and installed). Branch `struct/particles`. Beside you: the lane named at launch.

**Why**: the slicing plan's PARTICLES row (B, 5): the F-PART-\* views (list rows, targets, frames on the canvas bar, the
inspector's quick section and source form). `Mocks/Particles` shows the design. The author's order, 2026-11-27: first
versions of VOLUME, PARTICLES, STATE-TREE and PLACES, then the fix stage. So this is a first version that works end to
end in the app, not a polish pass. [loop.md](../loop.md) › v5's fidelity, Layout is checked.

**Read first**:
- `.scaffolds/struct/design/views.md` › Particles (optional with the particles feature), in full: the row, its facts,
  "…", the frame row, representations, the unit cell, the list's inspector (identity, facts, Targets, the quick
  section, the source form), EC-373.
- `.scaffolds/struct/design/scene-model.md` › Particle lists.
- The plugin's `features/particles/` (`particles.*`, `models.particles`, targets, tiles) and `features/trajectory/`'s
  `models.frames`, which SEQ-BAND added for frame rows.
- Scene's tree and inspector as merged. SEQ-BAND and VOLUME moved groups into `views/sequence/`, `views/trajectory/`
  and `views/volume/`. Follow that: particles in `views/particles/`, with Scene's files keeping only the hook.
- `Mocks/Particles` (to retire).
- The playback bar and the frames chip.

**Items**, a commit at each, a test each that fails on the parent:

1. **Audit**: what slice-1 left against views.md's Particles lines (a short table), then build the gaps.
2. **Rows**: the list as a root row after the volumes, with its icon, label (renamable), facts, eye and "…" (Add
   representation, Focus, Move, Remove). Under it, the frame row when it has frames (the shared frame row), each
   representation as a row, and the unit cell row. Proof: Scene model and view tests.
3. **The list's inspector**: identity; facts as plain rows; the quick section with Targets (each target's name, its
   source muted, a spinner while it loads, a warning when it failed, EC-373); and the source form. Each edit is one
   undo step. Proof: tests.
4. **Frames on the canvas bar**: as structures' frames are (SEQ-BAND's chip and bar). Proof: tests.
5. **The mock retired**: `Mocks/Particles` deleted, with `Viewer/Particles` stories (a list with targets, a failed
   target, frames, a tiled list, narrow). **Specs**: the viewer's `_spec` › Particles; views.md where it changed.
   Proof: the Storybook's type check; the sections.

**Tests and memory (important)**: the plugin's particle test suite needs tens of GB, so every routine run excludes
`**/*particle*`. Your new tests must use small fixtures (a few hundred particles, built in code) and run in the quick
lane. Name them so they're not excluded (for example `views/particles/_test/list-rows.test.ts`: the folder matches
`*particle*`, so put them under `viewer/src/_test/` with names like `swarm-rows.test.ts`), or run them by explicit
path and say which. Never run the plugin's particle suite.

**How**:
- Headless first, with commands for every action.
- Follow the layout rules (`pnpm check:layout`).
- Lazy chunks: nothing new in the plugin's minimal spec (+144.4 of +145 kB, so measure it). The app's start budget is
  4,910,000: measure it and say what you added.
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/particles`. Touches the viewer's `views/particles/` and Scene's hook for it, the
plugin's particles feature (for a missing argument), their tests and specs, `Mocks/Particles` and the stories.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), plus your own test files by path. Run `pnpm check:layout --filter struct-viewer-particles`
(your stories only; the full run is the orchestrator's at the merge), never beside a test run.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 350 words): commits; the audit table; each item with its proof; where your tests live and how they
run; checks; the changelog text; what to look at in the pane.
