# Lane FIDELITY: v5's load actions in full; the panel header as one pattern

**Model**: strong (plugin command arguments and a shared ui pattern). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/fidelity`. Beside you: the lane the launch names (disjoint files).

**Why**: the author's look at Home and Scene, 2026-11-26: "there is an error in the alignment of the header row. I would
expect the header and x button to be centered with the icon on the right. this should be a common pattern in the
packages/ui and applied consistently"; and "the 'download' action provides defaults for examples for the ID; and the
options are missing the 'provider' field. we should stay faithful to the options provided by the v5's viewer 'actions'
… we should not loose 'fidelity' of the details that already worked well in V5." [fixes.md](../fixes.md) Open, both
items; [loop.md](../loop.md) › What this slice adds (v5's fidelity; panel chrome).

**Read first**: v5's load actions: `packages/plugin/core/src/state/actions/structure.ts` (`DownloadStructure`: per
source an example id, the labelled id field with its description and `pivot`, `server` as a `MappedStatic` with its
variant, encodings, SWISS-MODEL, AlphaFold DB, Model Archive, PubChem, URL with format, the `options` group),
`volume.ts` (Download density), and the others Home lists (open files, download file, load trajectory, download data);
v5's UI for them (`packages/plugin/ui/src/`, the actions' controls); the plugin's `features/data-loads/` and
`load/` (`data.load-entry` and its siblings' args); the viewer's Home (`src/views/home/home-forms.ts`, the viewer's
`_spec` › Home); `@molstar/ui`'s shell (`src/shell/`: the panel header, the rail) and its `_spec`.

**Items**, a commit at each, a test each that fails on the parent:

1. **The plugin's load commands carry v5's arguments**: `data.load-entry` (and the density, file, trajectory, data
   loads) accept every v5 parameter: the server's variant (PDBe: Updated (bcif), Updated, Archival; RCSB: encoding;
   PDBj), PDB-IHM and AlphaFold DB encodings, SWISS-MODEL, PubChem, URL with format and binary, and v5's `options`
   (as trajectory, and the rest it has); each source's example id as the default; v5's labels and descriptions. Their
   types, probes in `src/_test/api-types.ts`, conformance rows; commands.md's data rows. Proof: a test per source
   building the same URL v5 builds (offline: the URL, not the fetch).
2. **Home's wells faithful to v5**: each well's form shows v5's params (the source select, the id with its example
   default and description, the server with its variant inside Provider, encodings, Options), behind folds where v5's
   are, with the design's look (no bold sub-folds). Proof: a test per well comparing its params' paths and defaults
   with v5's action, field by field.
3. **The panel header as one ui pattern**: the header row (title, close and any actions) has the rail item's row
   height and is centred on the rail's first row; a shared token, used by every view through the shell, not per view.
   Proof: a ui test of the tokens and the header's structure; the orchestrator looks in the pane.
4. **v5's structure source controls** (SCENE placed them here): the structure's hierarchy preset, its type (model,
   assembly, symmetry), the model index and the custom properties, as v5's Source panel offers them
   (`packages/plugin/ui/src/structure/source.tsx` and its actions), reachable from Scene's structure row (its "…"
   menu or the inspector), through plugin commands (existing or added). Proof: a test per control.
5. **Home's glass wordmark** reads in dark (the orchestrator's look: nearly invisible on the dark header) and sits on
   the header pattern of item 3. Proof: the token's contrast in both themes.
6. **Specs**: the plugin's spec (data loads' arguments), the viewer's Home section (fidelity to v5's actions), ui's
   shell `_spec` (the header). Proof: the sections.

**How**: fixes fit the architecture (the command's params definition is the one source of truth; Home's forms read
it, not a copy); host neutral; headless first; minimal code (a file past 800 lines is a question, past 1500 a failure);
code and specs cite spec sections, never `.scaffolds` design files; never touch the network (tests build URLs).

**Where**: a worktree on `struct/fidelity`. Touches `packages/struct/plugin/src/features/data-loads/`, `src/load/`,
`src/_test/api-types.ts`, commands.md's data rows, `packages/struct/viewer/src/views/home/`, `packages/struct/viewer/src/views/scene/` (the structure row only), `packages/ui/src/shell/`
(the header only), their specs and tests. Out of scope: other views. Headers: the repository's rule (`@author` of the
git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`,
`packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space. Don't use the
browser pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
the scaffold's citation check.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or a v5 parameter can't be carried without a design change.

**Report** (under 500 words): commits; each item with its proof; checks with exit codes and counts; v5's params, each
with where it is now (a table); changed expectations with why; the changelog text; what to look at in the pane.
