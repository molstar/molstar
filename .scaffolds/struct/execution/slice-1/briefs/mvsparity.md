# Brief: MVSPARITY (strong)

**Goal**: a MolViewSpec story draws in Struct\* as it does in Mol\* 5 and Prism. The author (2026-11-26): MOTM1's
first step is red cartoon on black in the Struct\* Storybook, where Mol\* and Prism show secondary-structure colors
(pink helices, green turns) on white; sizes and missing surfaces were the first symptom ("something weird going on").

**Known**: `e25497a67` registers `MVSRuntimeRegistry` at the first load (sizes, surfaces). Not covered: the themes a
document names by `molstar_color_theme_name` (`secondary-structure`, `sequence-id`, `illustrative`; the runtime
leaves those to the app, `packages/mvs/runtime/src/registry.ts`), which Struct\* registers only lazily
(`features/look/lazy.ts`); the canvas (background, postprocessing: the runtime's `resetCanvasProps` resets to the
plugin's defaults); anything Struct\*'s look or scene defaults apply over the runtime's params.

**Do**:

1. **A parity test** (`packages/struct/plugin/src/features/mvs/_test/parity.test.ts`): each story of
   `examples/mvs-stories/src/stories` (all six; medium lane for all but one quick representative step, by the
   root `AGENTS.md`'s lanes), each snapshot shown on (a) Struct\*'s default spec through `data.load-mvs` and (b) a
   reference `PluginContext` with `DefaultRegistry` and the `MolViewSpec` behavior (Prism's composition). Compare the
   state trees' representation params (type, its params, color and size themes and their params), the canvas props
   (background, postprocessing, renderer) after each snapshot. Every difference fails, except one a test lists with
   its reason.
2. **Fix every difference** in Struct\*, minimal and lazy (the minimal bundle has ~2.7 kB of room; MolViewSpec's code
   is a chunk of its own): e.g. before `loadMVS`, scan the document for theme and representation names and `ensure`
   them through the look's registry; the runtime's canvas defaults kept unless the host's look says otherwise
   (configurable when in doubt: `config.mvs.*`). No engine or `@molstar/mvs` change without stopping to ask.
3. **Look** in a visible pane (Storybook `Struct*/Viewer/MolViewSpec stories`, every story, first and one later step)
   against `examples/mvs-stories` run the same way; screenshots side by side in your report.

**Where**: worktree `.claude/worktrees/mvsparity` on `struct/mvsparity` (made and installed), base `e25497a67`. Touches
`packages/struct/plugin/src/features/mvs/**`, `features/look/lazy.ts` if needed, the plugin `_spec` (Loading ›
MolViewSpec), a line in `.v6/changelogs/struct-slice-1.md`. Out of scope: the snapshots feature and the playback bar
(SCRUB runs there), `packages/ui`. Headers per the root `AGENTS.md`.

**Checks**: filtered to your folders, always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`; never unfiltered. `npx tsc -p
packages/struct/plugin`, `pnpm lint`, `pnpm format`, `node packages/struct/_measure/sizes.mjs` (read the rows). One
agent in the browser pane at a time: use your own Storybook port, stop it at the end.

**Report**: commits, each difference found and how it was fixed (or listed and why), the sizes' rows, the screenshots.
Commit small green steps on your branch; never merge.
