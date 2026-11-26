# Lane LAYERS: an applied layer's row, one pattern

**Model**: fast (a scoped look fix over a ui pattern). **Base**: `struct-viewer` (`git reset --hard struct-viewer`
first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop otherwise). Branch
`struct/layers`. Beside you: LOOKS in its fix round (the look views, Styles' layers group in the command menu, the
canvas card, legends).

**Why**: the author's look, 2026-11-26, at Selection › Color, transparency, glow after Apply: the applied layer reads
"1CBS A:7 #edc948" as bare text, its swatch not drawn (an unstyled `data-swatch` span), nothing to change: "the UI for
the 'currently selected item' should look well, allow to change the color etc." [fixes.md](../fixes.md) Open;
[loop.md](../loop.md) › a look bug is a shared `@molstar/ui` pattern; v5's fidelity (v5's overpaint and transparency
layers are editable in place).

**Read first**: the viewer's `src/views/selection/selection-view.tsx` (`ColorSection`, `Swatch`, `layerWords`) and
`selection-model.ts` (`layers`, `removeLayer`, `clearLayers`); the plugin's `features/look/layers.ts`
(`representation.update-layer`, `move-layer`, `remove-layer`); `@molstar/ui`'s `components/color/` (the picker),
`components/swatches/` (the Uniform tile's second press), `ViewRow`, `reorder/`; visual-language.md (rows, data colors);
v5's overpaint and transparency controls (`packages/plugin/ui/src/structure/` and the overpaint/transparency layers in
`packages/plugin/core`).

**Items**, a commit at each, a test each that fails on the parent:

1. **A layer row in `@molstar/ui`**: one component for an applied style layer: its value as a picture (a color as
   ui's swatch chip that opens the color picker; transparency, glow and material as their amount or name with an inline
   control), the target as the label with its structure, remove always visible (not hover-only), reorder by drag and
   keys (`reorder/`), the list's Clear all. Headless model first (DOM-free), a view over it. Proof: ui tests (model in
   Node, view in jsdom), a ui story.
2. **Edit in place**: a pick in the row's picker or a change of its amount runs `representation.update-layer` with the
   new value, one undo step a gesture (a drag of a slider one step); reorder runs `move-layer`. A missing argument goes
   into the plugin's command. Proof: viewer tests through the commands.
3. **The Selection panel uses it**: `ColorSection`'s list and every section listing layers (Transparency, Glow,
   Material share the list) take the row; the private `Swatch` removed. Styles' layers in the command menu are LOOKS':
   name in your report what it must change to adopt the row; don't edit LOOKS' files. Proof: `selection-view` tests;
   `Viewer/Selection/Selected` shows a drawn swatch.
4. **Specs**: ui's component spec for the row; the viewer's `_spec` › Selection. Proof: the sections.

**How**: headless first; commands for every action; reuse ui's picker, swatch and reorder (no second copy); minimal
code; the minimal bundle is at +138.0 of +140 kB: the row lives in the viewer's chunks and ui, never the plugin's minimal
spec (check it); code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/layers`. Touches `packages/ui/src/components/` (the new row, its story), the viewer's
`views/selection/`, the plugin's `features/look/layers.ts` only for a missing argument, their tests and specs. Out of
scope: LOOKS' files (`views/looks/`, the command menu's Styles group, `features/canvas/`). Headers: the repository's rule
(`@author` of the git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work
folder, `.v6/`, `packages/struct/TODO.md`; a new ui export goes into your report for the orchestrator. Never
`git stash`. Write only in your worktree and your own temporary space. Never touch the network. Don't use the browser
pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
the scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof; checks with exit codes and counts; the ui export to
add; what LOOKS' Styles layers must change; the changelog text; what to look at in the pane (story ids, gestures: apply
a color, change it from the row, reorder two layers, remove one).
