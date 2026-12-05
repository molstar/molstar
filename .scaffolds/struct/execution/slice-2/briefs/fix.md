# Lane FIX (stage A): `fixes.md`'s open items

**Model**: fast (a closed item list, each with its test). **Base**: `struct-viewer` (`git reset --hard struct-viewer`
first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop otherwise). Branch
`struct/fix-a`. Beside you: HOME (`packages/struct/viewer` views, `packages/ui` drop target; disjoint files).

**Why**: slice-2's stage A fix point ([plan](../plan.md), [checklist](../checklist.md) › FIX): slice-2's `fixes.md`
open item and the three carried from slice-1 (`../slice-1/fixes.md`, Open). The orchestrator decided each item's rule
below; a design question past it stops the lane.

**Read first**: [fixes.md](../fixes.md) and `../slice-1/fixes.md` (Open); the plugin's `_spec/README.md` (Look ›
presets; Settle); `.scaffolds/struct/design/plugin-context.md` › Settle; the engine's `auto` preset (find it by
`git grep` in `packages/plugin/core`); `packages/struct/storybook/src/_stories/viewer/` (the MolViewSpec stories);
`scripts/workspace/check.mjs` (the export check).

**Items**, a commit at each, a test each that fails on the parent:

1. **The `auto` preset's medium branch** (`packages/struct/plugin/src/features/look/presets.ts` ~249): polymer-and-ligand
   exactly where the engine picks it (no gaps, or residues ÷ gaps above the ratio). Proof: a test that 1CBS's auto
   preset is polymer-and-ligand, and the rule's both sides of the ratio against the engine's.
2. **Settle in a page that draws no frames** (slice-1's carried item): the rule, decided: a page whose clock is paused
   (hidden) settles without waiting for a frame and reports a paused clock once (one log entry or issue, not one per
   settle); the plugin's `_spec` › Settle says so, and `plugin-context.md` › Settle gets the same line. Proof: a test on
   a manual clock that never ticks: settle resolves, one report.
3. **MolViewSpec stories at phone width** (carried): the structure is a sliver because the text panel takes ~95 %. Now
   that the stories run on the viewer, the panel stacks under the canvas below 600 px (or uses the viewer's compact
   sheet). Proof: a test of the stacked layout's rule; the orchestrator looks in the pane.
4. **`check:workspace` in a fresh worktree** (carried): it stops on `@molstar/plugin-ui`'s `./*.css` export with no
   built `lib/*.css`. Decided: the export check reads a pattern's source files where `lib/` is unbuilt (as it does for
   `.ts` through `molstar-src`), so a fresh worktree passes without a build; never loosen it to skip the pattern.
   Proof: the check green in your fresh worktree before any build, and still failing a pattern with no source either.

**How**:
- **fixes fit the architecture**: through the preset registry, the settle counters and the clock port, the viewer's
  compact rule; no local patches.
- **minimal code**; a file past 800 lines is a question, past 1500 a failure.

**Where**: a worktree on `struct/fix-a`. Touches `packages/struct/plugin/src/features/look/`, the plugin's settle
(`src/engine/settle.ts` and its spec), `packages/struct/storybook/src/_stories/viewer/` (the MolViewSpec stories only),
`scripts/workspace/check.mjs` and its test, `.scaffolds/struct/design/plugin-context.md` (the Settle line only). Out of
scope: `packages/struct/viewer/src/views/` and `packages/ui` (HOME). Headers: the repository's rule (`@author` of the
git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`,
`packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space. Never touch the
network. Don't use the browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct scripts/workspace <excludes>` (the plugin's three times, one with
`--sequence.shuffle`); `npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`;
`pnpm format:check`; `pnpm check:workspace` (now expected green); `node packages/struct/_measure/sizes.mjs`. If
`tsc -b` shows errors in files you never touched, run `npx tsc -b <that package> --force` first.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or an item needs a design past the rule given.

**Report** (under 400 words): commits; each item with its test and how it failed on the parent; each check with its exit
code and test count; changed expectations with why; the changelog text; the stories the orchestrator should look at.
