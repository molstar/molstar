# Lane MOVE: moving models by hand, at Prism's level

**Model**: strong (handles in 3D over the transform decorators, a section, v5's transform). **Owner**: SELECTION-2's
agent, resumed while warm (the Selection panel's sections as merged). **Base**: `struct-viewer`
(`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a
later one; stop otherwise). Branch `struct/move`. CLIPPING merged: reuse its gizmo binding's pattern (`features/clipping/handles.ts`, the clip tool, `tool.escape`) (the
handles' clicks through `tool.set`, a drag one step), never a second copy.

**Why**: the author, 2026-11-26, after clipping and superposition: "the move section also needs the same treatment".
Prism's move (`packages/prism/viewer/_spec/move.md`, `src/features/move/`, `src/sources/move/gizmos.ts`) is the bar;
v5's transform (`TransformStructureConformation`'s params: matrix, axis and angle, translation) stays reachable. The
plugin's move feature has only `move.start` and `move.end`. [fixes.md](../fixes.md) Open; [loop.md](../loop.md) ›
v5's fidelity.

**Read first**: Prism's move spec in full and its code; Struct*'s `features/move/` and the plugin's spec › Move; the
viewer's Selection panel (Move, if listed) and Scene's row menu (Move); `@molstar/graphics/util/gizmo` (`transformHandles`,
`gestures.ts`); CLIPPING's merged binding; v5's transform UI in `packages/plugin/ui` and the transform transformers in
`packages/plugin/core` (structure, volume, shape).

**Items**, a commit at each, a test each that fails on the parent:

1. **The plugin's area**: `move.*` for structures, volumes loaded on their own, shapes loaded on their own (particles
   if the feature has them; a streamed volume refused, naming the structure's move): set by translation and rotation
   (axis-angle and a matrix, v5's), nudge, reset to as loaded, through the model's transform decorator (one step a
   gesture); the center and pose as Prism reads them. Proof: plugin tests per rule.
2. **The handles**: Blender's move and rotate gizmo at a fixed screen size on the moved model, a drag previewed on the
   GPU and committed once, its clicks claimed through `tool.set` while moving (Escape ends). If it needs an engine
   change, stop at the binding's design and report. Proof: binding tests headless.
3. **The section and entries**: Move in the Selection panel (its own file) for the selection's structures and Move… in
   Scene's row menus; the pose as numbers (position, turn), Reset, Done; the models listed when several. Proof: Node
   model and jsdom view tests.
4. **Specs**: the plugin's › Move; the viewer's › Selection › Move and Scene's row menu; views.md's Move line. Proof:
   the sections, a table in your report (Prism's and v5's control → where now).

**How**: headless first; commands for every action; port Prism's rules and their reasons into Struct*'s features and
ports (never Prism's sources imported); minimal code; the move feature's code in its lazy chunk or the default spec,
nothing new in the minimal (check the minimal row); code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/move`. Touches the plugin's `features/move/`, the viewer's Move section (its own file,
one import in `selection-view.tsx`), Scene's row menu entry, their tests and specs, stories. Headers: the repository's
rule (`@author` of the git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work
folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space.
Never touch the network. Don't use the browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`; the scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or the handles need an engine change.

**Report** (under 500 words): commits; each item with its proof; checks with exit codes and counts; the table; the
changelog text; what to look at in the pane (story ids, gestures: move one of two structures by hand, type a turn,
Reset).
