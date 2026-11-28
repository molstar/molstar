# Lane MODEL-ARCHIVE: quality and the PAE on Struct*'s places

**Model**: strong (the extension that uses the most places: a stage pane with its plot, a sequence track, a Scene
other row, an atom menu row, a toolbar button, registry entries). **Owner**: a fresh agent. **Base**: `struct/model-archive`
in the worktree given at launch, at `struct-viewer`'s tip with the orchestrator's wiring (`69e32c735`: the package's
`./struct-plugin` and `./struct-viewer` stubs, dependencies, references, the Biome rule over `src/struct-plugin.ts`,
`src/struct-viewer.tsx` and `src/struct/**`, the app's and the Storybook's dependencies). Beside you: VIDEO.

**Why**: slice-3's plan › Stage 3; the author, 2026-11-27: "model-archive (for the PAE stuff) a priority", and of the
deleted mock's details: "Keep them". [loop.md](../loop.md) › v5's fidelity, Layout is checked, B9, B11.

**Read first**:
- extensions.md › Two entries, › Lazy loading, › The engine hook, › Commands, › The places (registry entries, sequence
  track, stage pane, Scene other row, atom menu, canvas toolbar), › Model Archive (F-EXT-MA-1 … 4) with its Details in
  full; features.md's F-EXT-MA rows; EC-222, EC-223, EC-344.
- The two extensions already on Struct*: `packages/extensions/assembly-symmetry/src/struct*` (the fetch on the asset
  manager, the lazy stub, the Scene row) and `packages/extensions/command-language/src/struct*` (the extension context's
  `commands`, `checkpoint.add`), and their `_spec`s.
- The package: `src/quality-assessment`, `src/pae` (its plot to port), `prism-viewer.ts` (what Prism drew); v5's UI for
  every option to keep reachable.
- The viewer's stage pane (docked and floating), the sequence band's tracks (seqx), `highlight.mark`, `hover.set`.

**Items**, a commit at each, each test shown failing on the parent:

1. **The plugin part** (`src/struct-plugin.ts`, lazy): the confidence theme (fixed bands, its quick view and legend)
   and QMEAN registered through the engine hook; the automatic quality preset; the PAE read from a file or fetched from
   AlphaFold DB on the asset manager (no read outside it; a refused origin disables the offer with its reason);
   commands `pae.fetch`, `pae.show { structure, target? }`, `pae.set-strips { on }`, the selection of a pair, the box's
   marks (`highlight.mark { owner: 'pae', target, tone }`); a model per structure (has, can fetch, fetching, error, the
   matrix). Proof: plugin tests on recorded fixtures (no network): an AlphaFold model with a PAE, one without, a fetch
   failure naming AlphaFold DB, a stale result after removal dropped.
2. **The PAE pane** (`src/struct-viewer.tsx`): the stage pane "Predicted aligned error", docked and floating, its
   toolbar button (`panel-right`, pressed while open, shown before a fetch for a model that can fetch one); the structure
   picker (none with one structure); the heat map ported from `src/pae` with its diagonal, axes by chain letter, the
   ticked scale, chain bands, confidence strips; the crosshair as `hover.set`; a click selects the pair (Restore); the
   dragged box in two tones with handles, its summary under the scale, ✕ and Select; the keys (arrows, Shift+arrows,
   Enter); the empty, busy and failed states; every item of the Details. Proof: jsdom tests per gesture and state
   through the app's composition; `Viewer/Extensions/PAE` stories (docked, floating 420 × 420, two panes, narrow).
3. **The other places**: Scene's other row "PAE" (its line, Open, the inspector's primary action "Fetch PAE (AlphaFold
   DB)" then "Open the PAE plot"), the atom menu row "Show in PAE", the confidence sequence track in the band. Proof:
   tests per place; the band's story with the track.
4. **The app composes it**, lazy. Proof: the app's test; the build's budget (below).
5. **v5's options reachable**: mapped in the package's `_spec` (kept, where, or for the author). Proof: the mapping, a
   test per kept option.
6. **Specs**: the package's `_spec` (the Struct* entries, the commands, the fetch); extensions.md's entry status.

**How**: headless first; port the plot, don't re-invent; the layout rules (`pnpm check:layout --filter
struct-viewer-extensions`, the places' and the band's stories, never beside a test run). **Sizes**: the app's start is
4,925,195 of 4,930,000 B: your stub must add almost nothing (declare no params at start, as the other two did; a
place's stub its id, label and `when` only); report the start, and trim elsewhere before asking for a raise. The single
file is 8,290,000 B budgeted: report it. The plugin's minimal spec unchanged (+145.9 of +147 kB). Code and specs cite
spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/model-archive`. Touches `packages/extensions/model-archive/src` (the two entries,
`src/struct/`, their `_test`), the app's composition and test (additive: one line, one describe block, as VIDEO beside
you), the Storybook's extension stories. A plugin or viewer change the places need (a place's contract) is allowed,
small, and said in the report. Not the package's Prism or v5 entries (kept until slice-4), not VIDEO's files. Headers:
`@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026. Hot files never staged (the lockfile, manifests,
configs, `biome.json`, the work folder, `.v6/`, `packages/struct/TODO.md`): declare a need and stop if it blocks. Never
`git stash`. No network. No browser pane. Leave nothing running; wait for background work before ending your turn.

**Checks**, each its own command, green only on exit 0 with a non-zero test count:
- `pnpm test:unit packages/extensions/model-archive packages/struct apps/struct-viewer --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`
  three times, one with `--sequence.shuffle.files`; any unhandled error fails it;
- `npx tsc -b`; the Storybook's `tsc`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
- `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
- `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct` and `no-design-citations`;
- the layout filters above.
`file-size`, the workspace check and lint before you report.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 350 words): commits; each item with its proof and parent-red evidence; each check with its exit code
and count; the start, the single file and the chunks; v5's options mapped; the Details kept, each where; the changelog
text; what to look at in the app (an AlphaFold model, e.g. AF-P69905-F1 from AlphaFold DB: the PAE row, Fetch, the
pane docked and floating, a box, the band's confidence track; 1TQN: no row).
