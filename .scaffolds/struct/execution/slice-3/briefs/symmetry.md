# Lane SYMMETRY: Assembly symmetry on Struct*'s places

**Model**: strong (the first real extension on the places: its two entries set the pattern). **Owner**: a fresh agent.
**Base**: `struct/symmetry` in the worktree given at launch: `struct-viewer` plus the orchestrator's wiring commit (the
package's `./struct-plugin` and `./struct-viewer` entries as stubs, its dependencies, the Biome rule, the app's
dependency). Beside you: CMDLANG.

**Why**: slice-3's plan › Stage 2; the author, 2026-11-27: "make video export, assembly-symmetry, command-language,
model-archive (for the PAE stuff) a priority". [loop.md](../loop.md) › v5's fidelity, Layout is checked, B9.

**Read first**:
- extensions.md › Two entries, › Lazy loading, › The engine hook, › Commands, › The places (Scene other row), › Assembly
  symmetry (F-EXT-SYMM-1); features.md's F-EXT-SYMM-1; EC-222, EC-223, EC-344.
- SCENE-OTHER's result: the plugin `_spec` › Extensions › Places and the viewer's › Scene (the other row), and the
  Storybook stand-in extension (the pattern your entries follow).
- The engine package `packages/extensions/assembly-symmetry/src` (behavior, prop, representation, color, transforms;
  its Prism entry `prism-viewer.ts` for what the UI did), and v5's UI (`ui.tsx`) for every option to keep reachable.
- `packages/extensions/geo-export/src/struct.ts`: the one extension already on `@molstar/struct-plugin`.

**Items**, a commit at each, each test shown failing on the parent:

1. **The plugin part** (`src/struct-plugin.ts`, a `StructExtension`, lazy): the symmetry fetch on the asset manager (no
   read outside it, EC-344 lifted for this package), commands `assembly-symmetry.show`, `.hide`, `.set { symmetry,
   colorByCluster }` (each a step, undoable), a model with the row's state (applies, fetching, symmetries, the chosen
   one, error), the cluster color theme and the axes representation registered through the engine hook. Proof: plugin
   tests on a recorded response (no network): 4HHB's C2, an entry with only C1, a fetch failure naming RCSB PDB.
2. **The viewer part** (`src/struct-viewer.tsx`): Scene's other row "Assembly symmetry" under a PDB assembly (not
   shown otherwise, EC-222): the eye shows the axes; the line "C2 axes" / "3 symmetries" / "From RCSB PDB"; the body a
   symmetry select (C1 left out, `D3 · global · A3B3`) and Color by cluster; a hint before the fetch; empty "RCSB PDB
   lists no symmetry but C1"; busy while fetching and an error naming the service with Retry (EC-223). Proof: jsdom
   tests through the app's composition; a `Viewer/Extensions/Assembly symmetry` story with each state.
3. **The app composes it**: `apps/struct-viewer`'s spec lists both parts; the chunk is lazy (the start unchanged: report
   the chunk's size). Proof: the app's test; the build's budget.
4. **v5's options reachable**: every option of v5's assembly symmetry UI and params mapped in the report (kept, where,
   or dropped with the author's word). Proof: the mapping, a test per kept option.
5. **Specs**: the package's `_spec` (new: the two entries, the commands, the fetch); extensions.md's entry status.

**How**: headless first; commands for every action; the stand-in's pattern; the layout rules
(`pnpm check:layout --filter struct-viewer-extensions` and Scene's stories, never beside a test run). Nothing new in the
plugin's minimal spec (+145.9 of +147 kB) or the app's start (4,914,127 of 4,930,000): the extension is lazy, its start
delta 0 B. Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/symmetry`. Touches `packages/extensions/assembly-symmetry/src` (the two new entries,
their `_test`), the app's composition and test, the Storybook's extension stories. Not the engine package's Prism or v5
entries (kept until slice-4), not CMDLANG's files. Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range
to 2026. Hot files never staged (the lockfile, manifests, configs, `biome.json`, the work folder, `.v6/`,
`packages/struct/TODO.md`): a dependency or a Biome change you need, declare in the report and stop if it blocks. Never
`git stash`. No network. No browser pane. Leave nothing running; wait for background work before ending your turn.

**Checks**, each its own command, green only on exit 0 with a non-zero test count:
- `pnpm test:unit packages/extensions/assembly-symmetry packages/struct apps/struct-viewer --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`
  three times, one with `--sequence.shuffle.files`; any unhandled error fails it;
- `npx tsc -b`; the Storybook's `tsc`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
- `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
- `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct` and `no-design-citations`;
- the layout filters above.
`file-size`, the workspace check and lint before you report.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 300 words): commits; each item with its proof and parent-red evidence; each check with its exit code
and count; sizes and the chunk; v5's options mapped; the changelog text; what to look at in the app (4HHB's assembly:
the row, the fetch, C2 axes, Color by cluster; 1TQN: no row).
