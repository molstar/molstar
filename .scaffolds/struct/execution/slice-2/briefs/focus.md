# Lane FOCUS: Focus as a group in Scene

**Model**: fast (a Scene group over the plugin's focus model, v5's controls placed). **Base**: `struct-viewer` (`git
reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later
one; stop otherwise). Branch `struct/focus`. Beside you: QA-LAYOUT (layout rules, ui's patterns, views' CSS: keep your CSS to the shared patterns).

**Why**: the author's look, 2026-11-26, at the Selection panel's Focus section: "the focus should be part of the
'scene' ... to have a 'focus' category there." The design said "Focus has no panel" (views.md › Focus and
measurements); the author's word changes it: Focus is a Scene group beside the measurements' group, as v5 has its
Focus controls in the structure tools. [fixes.md](../fixes.md) Open; [loop.md](../loop.md) › v5's fidelity.

**Read first**: `.scaffolds/struct/design/views.md` (Scene; Selection › Focus; Focus and measurements; the selection
bar), ux-principles.md (F-FOCUS-1…8), interaction.md (a click focuses in Interact mode); the viewer's
`views/scene/` (`scene-tree.ts`, `scene-view.tsx`; the measurements' group as the model to follow) and its `_spec` ›
Scene; the plugin's `features/focus/` (`focus.set`, `focus.clear`, `focus.keep`, the focus model, its look params);
v5's `packages/plugin/ui/src/structure/focus.tsx` (the focus list of entities, chains, ligands; Reset; the focus
representation's options: surroundings radius, what is shown, interactions) and the focus behavior's params in
`packages/plugin/core`.

**Items**, a commit at each, a test each that fails on the parent:

1. **A Focus group in the scene tree**: present while something is focused (and, as v5, offering what can be focused:
   the structure's entities, chains, ligands as rows that run `focus.set`); the focused part as its row with Unfocus,
   Keep this view (`focus.keep`), and a click to frame it again. Headless in `scene-tree.ts`, drawn by the view. Proof:
   Node tests of the tree's group (empty, focused, after `focus.clear`), jsdom of the view.
2. **The focus look's options** in Scene's inspector when the Focus row is picked: every v5 option of the focus
   representation (surroundings radius, components shown, interactions, …) reachable, each through the focus
   feature's command (a missing argument added). Proof: a table in your report (v5's option → where now) and tests.
3. **Selection's Focus section**: stays the action on the selection (Focus, Keep this view) and says where the options
   live. Make that change in `views/selection/` (LAYERS merged; QA-LAYOUT may touch its CSS only).
4. **Specs and design**: views.md › Focus and measurements amended (Focus is a Scene group; the author's word, date);
   the viewer's `_spec` › Scene. Proof: the sections.

**How**: headless first; commands for every action; reuse Scene's group and row patterns and the inspector's form; one
header pattern (`PinnedHeader`); minimal code; the minimal bundle is at about +138.6 of +140 kB: the group lives in the
viewer, nothing new in the plugin's minimal spec (check it); code and specs cite spec sections, never `.scaffolds`
design files.

**Where**: a worktree on `struct/focus`. Touches the viewer's `views/scene/`, the plugin's `features/focus/` for a
missing argument, their tests and specs, views.md's Focus lines, `Viewer/Scene` stories (a Focused story). Out of
scope: `views/looks/`, ui's components (QA-LAYOUT's), the Selection panel beyond its Focus section. Headers: the repository's rule (`@author` of the git user,
year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`,
`packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space. Never touch the
network. Don't use the browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`; the scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof; checks with exit codes and counts; the v5 table; the
Selection section's change; the changelog text; what to look at in the pane (story ids, gestures: click a residue, see
the Focus group, change the radius, Unfocus, Keep this view).
