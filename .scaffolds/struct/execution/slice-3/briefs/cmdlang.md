# Lane CMDLANG: the PyMOL and VMD console on Struct*

**Model**: strong (a language compiled to the plugin's commands; a view with many states). **Owner**: a fresh agent.
**Base**: `struct/cmdlang` in the worktree given at launch: `struct-viewer` plus the orchestrator's wiring commit (the
package's `./struct-plugin` and `./struct-viewer` entries as stubs, its dependencies, the Biome rule, the app's
dependency). Beside you: SYMMETRY.

**Why**: slice-3's plan › Stage 2; the author, 2026-11-27: "make video export, assembly-symmetry, command-language,
model-archive (for the PAE stuff) a priority", and of the deleted mock's details: "Keep them". [loop.md](../loop.md) ›
v5's fidelity, Layout is checked, B9.

**Read first**:
- extensions.md › Two entries, › Lazy loading, › Commands, › The places (rail tab, command menu prefixes, load option),
  › Command language (F-EXT-CMDL-1 … 3), its **Details** in full; features.md's F-EXT-CMDL-1 … 3; EC-228, EC-289.
- The package: `packages/extensions/command-language/_spec/` (README, pymol, vmd), `TODO.md`, `src/language` (the
  dialects and their IR), `src/plugin` (what the IR runs on today), `src/prism-viewer` (Prism's console, to port, not
  re-invent).
- The plugin's commands and `group` (one submission one step), the command menu's prefix contribution, Open files'
  format registry, the viewer's rail tabs; SCENE-OTHER's places result (the plugin `_spec` › Extensions › Places).

**Items**, a commit at each, each test shown failing on the parent:

1. **The plugin part** (`src/struct-plugin.ts`, lazy): the dialects' IR compiled to Struct*'s commands (never the v5
   plugin's state); `script.run { dialect, source }` as one step, all or nothing: every parse error said before
   anything runs, a runtime failure naming its line with the lines before undone (EC-228); the VMD look preset; the
   script formats `.pml`, `.tcl`, `.vmd` registered (a load opens the Console with the script, runs nothing, EC-289).
   Proof: plugin tests per dialect over the package's examples; a failing line's rollback; a parse of several errors.
2. **The Console tab** (`src/struct-viewer.tsx`): Prism's console ported to `@molstar/ui/dom` on Struct*'s rail: the
   transcript, the empty state with examples, the composer (growing two to eight lines), the live line "Enter will …",
   completions (the card above the field, Mod+I), history, Shift+Enter, file drop as chips, Run and Clear greyed with
   reasons, the dialect strip, compact; every item of extensions.md's **Details**. A console run posts no toast. Proof:
   jsdom tests per state and key through the app's composition; `Viewer/Extensions/Console` stories.
3. **The command menu prefixes**: `pymol `, `vmd `, `!` with what the line will do; `!` with no default dialect offers
   both; an unreadable line an error row that keeps the menu open; `?` lists the prefixes. Proof: menu tests.
4. **The app composes it**, lazy (the start unchanged; report the chunk). Proof: the app's test; the build's budget.
5. **Specs**: the package's `_spec` (the Struct* entries, `script.run`, the compile target); the viewer's places if the
   rail tab or the menu prefix contract moved; extensions.md's entry status. The package's `TODO.md` items stay.

**How**: headless first; port, don't re-invent (Prism's console and its tests are the reference); the layout rules
(`pnpm check:layout --filter struct-viewer-extensions` and the command menu's stories, never beside a test run).
Nothing new in the plugin's minimal spec (+145.9 of +147 kB) or the app's start (4,914,127 of 4,930,000): lazy, start
delta 0 B. Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/cmdlang`. Touches `packages/extensions/command-language/src` (the two new entries,
their `_test`), the app's composition and test, the Storybook's extension stories. Not the package's Prism or v5
entries (kept until slice-4), not SYMMETRY's files; `query-language` read only (a transpiler gap is reported). Headers:
`@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026. Hot files never staged (the lockfile, manifests,
configs, `biome.json`, the work folder, `.v6/`, `packages/struct/TODO.md`): declare a need in the report and stop if it
blocks. Never `git stash`. No network. No browser pane. Leave nothing running; wait for background work before ending
your turn.

**Checks**, each its own command, green only on exit 0 with a non-zero test count:
- `pnpm test:unit packages/extensions/command-language packages/struct apps/struct-viewer --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`
  three times, one with `--sequence.shuffle.files`; any unhandled error fails it;
- `npx tsc -b`; the Storybook's `tsc`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
- `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
- `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct` and `no-design-citations`;
- the layout filters above.
`file-size`, the workspace check and lint before you report.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 350 words): commits; each item with its proof and parent-red evidence; each check with its exit code
and count; sizes and the chunk; the Details kept, each where; what Prism's console had that was not ported, and why;
the changelog text; what to look at in the app (1TQN: `color red, chain A` in PyMOL, a VMD line, a script with an
error, `pymol ` in the command menu, a `.pml` dropped).
