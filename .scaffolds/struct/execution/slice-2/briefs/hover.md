# Lane HOVER: the hover drawn on the canvas; the label's place

**Model**: strong (a bug across the plugin's bridge and the viewer's canvas host). **Base**: `struct-viewer` (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/hover`. Beside you: LOOKS (looks views, the plugin's look and canvas features, the canvas
card, overlay legends).

**Why**: the author's look, 2026-11-26: "btw the 'hover' isn't applied yet, is that by design?" (it isn't: the design
draws it) and "for the hover card location: we should support position at cursor and at bottom right like it was in
V5, configurable." [fixes.md](../fixes.md) Open, both items; [loop.md](../loop.md) › v5's fidelity.

**Read first**: `.scaffolds/struct/design/interaction.md` (the pipeline; Highlight channels: one highlight mark in 3D,
the channel of highest priority), views.md (Over the canvas; Hover label, F-FOCUS-6); the plugin's
`features/hover/index.ts` (the highlight scheduler: what is drawn, the engine's mark once a microtask),
`src/engine/bridge.ts` and the canvas host; the viewer's `dom-canvas-host.ts`, the stage's hover label view and its
`_spec`; v5's highlight info and its placement (`packages/plugin/ui/src/viewport/` and the plugin config that places it).

**Items**, a commit at each, a test each that fails on the parent:

1. **The hover lit on the canvas, and a click that resolves** (the author, 2026-11-26: clicking a residue posts "The
   target selects nothing in the structure" with Retry; "is that a bug or the behavior/model is not implemented yet?"
   — a bug: in Interact mode a click focuses, interaction.md): find why the hovered target isn't drawn and why a
   clicked residue's target resolves to nothing in the browser viewer — likely one cause (the canvas pick's loci
   turned into a target that doesn't map onto the scene's structure: a component's or representation's substructure,
   a stale ref, the granularity), or the scheduler's mark not reaching the engine; and the selection isn't marked on the canvas either (the
   orchestrator's look at SELECTION's merge: 8 residues selected, nothing marked), likely the same path; fix each at its cause through the
   bridge and ports. Proof: a test through the
   engine's highlight state (the marked loci after a hover through the canvas host), the selection's mark after `selection.set`, and a click on a residue of 1CBS
   that runs the click's command with a target resolving to that residue, headless where the engine allows; the
   orchestrator looks in the pane.
2. **The label's place, configurable**: a viewer spec option for the hover label: beside the pointer (never under it,
   kept inside the stage), the bottom right corner (v5's; above the toolbar pill, never covering it), the top right
   (the design's corner); the default is the bottom right (the author, 2026-11-26: "bottom right the default, cursor
   optional"). views.md's Over the canvas line amended; the viewer spec. Proof: tests per place (the model
   computes the rect from the stage's and the pointer's; jsdom has no layout).
3. **Specs**: the plugin's Hover section if the cause was there; the viewer's Stage › Hover label. Proof: the sections.

**How**: fixes fit the architecture (bridge, ports, the highlight scheduler; no view writing the engine); host neutral;
the hover path allocates nothing new per move (the plugin's hover allocation case before and after); minimal code;
code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/hover`. Touches the plugin's `features/hover/`, `src/engine/` (the bridge and canvas
host), the viewer's `dom-canvas-host.ts` and the stage's hover label, their tests and specs, views.md's Over the canvas
line. Out of scope: LOOKS' files. Headers: the repository's rule (`@author` of the git user, year range to 2026). Hot
files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`. Never
`git stash`. Write only in your worktree and your own temporary space. Never touch the network. Don't use the browser
pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/struct/_measure/sizes.mjs`; the plugin's `test:perf` hover case; `pnpm -C apps/struct-viewer build`; the
scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or the fix needs an engine change.

**Report** (under 400 words): commits; the cause of item 1; each item with its proof; checks with exit codes and
counts; the hover allocation numbers; the changelog text; what to look at in the pane.
