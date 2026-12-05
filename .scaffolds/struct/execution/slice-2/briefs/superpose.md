# Lane SUPERPOSE: what each structure contributes, picked as v5 picks it

**Model**: fast (a section over the plugin's methods, v5's pickers placed). **Base**: `struct-viewer` (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/superpose`. Beside you: the lane named at launch (CLIPPING works in the same panel: keep to
your own section file).

**Why**: the author, 2026-11-26: "also the superposition will require multiple selections too". The plugin has every
method (`superposition.by-chains`, `by-atoms`, `by-ligands`, `by-tm-align`, `by-database`); the Selection panel's
Superpose section reads one selection's per-structure parts only. v5's Superposition panel picks per entry: by chains,
a chain per structure from its list; by atoms, the selection history's entries paired in order across structures;
the reference chosen. [fixes.md](../fixes.md) Open; [loop.md](../loop.md) › v5's fidelity.

**Read first**: v5's `packages/plugin/ui/src/structure/superposition.tsx` (its entries, the chain and atom pickers,
the reference, the options) and its actions in `packages/plugin/core`; the plugin's `features/superposition/`
(`config.ts`: what each method needs) and its spec; the viewer's `views/selection/` Superpose section and the model
(`picked`, the additions in order, F-SEL-12; LAYERS' picks list for Measure, merged before you); views.md › Selection ›
Superpose; edge-cases.md's superpose rows.

**Items**, a commit at each, a test each that fails on the parent:

1. **The section in its own file** (`views/selection/superpose-section.tsx` and its model part), so the panel's other
   sections are not touched again. Proof: the existing tests still pass.
2. **Per method, what each structure contributes, pickable there**: by chains, a chain picker per structure (its
   chains listed, the selection's chain preselected); by ligands, a ligand per structure; by atoms, the picks list
   (LAYERS') paired in order per structure, the pairs shown and the reason while unequal ("3 atoms in 1CBS, 2 in
   1TQN"); TM-align and database as the plugin needs. The reference a select. Each greyed method says why. Every v5
   option reachable. Proof: Node model tests per method, jsdom view tests; a table in your report (v5's control →
   where now).
3. **Specs**: the viewer's `_spec` › Selection › Superpose; views.md's Superpose line. Proof: the sections.

**How**: headless first; commands for every action (a missing argument added to the plugin's command); reuse ui's
Select, rows and the picks list; one section-body pattern (LAYERS'); minimal code; nothing new in the plugin's minimal
spec (check the minimal row); code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/superpose`. Touches the viewer's Superpose section (its new file, the one import in
`selection-view.tsx`), the plugin's `features/superposition/` for a missing argument, their tests and specs, a
`Viewer/Selection` Superpose story (two structures). Headers: the repository's rule (`@author` of the git user, year
range to 2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`,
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
changelog text; what to look at in the pane (story ids, gestures: superpose two structures by chains, then by three
atom pairs).
