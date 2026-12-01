# Lane VIDEO: video export on Struct*

**Model**: strong (two plugin additions every frame-exact export needs, an export output, an encoder run held by the
app). **Owner**: a fresh agent. **Base**: `struct/video` in the worktree given at launch, at `struct-viewer`'s tip with
the orchestrator's wiring (`e92d9cb75`: the package's `./struct-plugin` and `./struct-viewer` stubs, dependencies,
references, the Biome rule over `src/struct-plugin.ts`, `src/struct-viewer.tsx` and `src/struct/**`, the app's and the
Storybook's dependencies). Beside you: MODEL-ARCHIVE.

**Why**: slice-3's plan › Stage 3, Gate 0 (the author, 2026-11-27: "these things should be configurable, but the
defaults seem reasonable. other ok as recommended"). [loop.md](../loop.md) › v5's fidelity, Layout is checked, B9, B11.

**Read first**:
- extensions.md › Video export (F-EXT-VIDEO-1, with F-EXPORT-10, F-ANIM-3, EC-309) in full: the commands, the place,
  the UI, the four tasks and Other, the footer, the task, the run, After the run, Headless, Lazy, **Defaults** (each a
  setting, `config.video.defaults`), What the plugin and the viewer gain, What the engine package lacks, v5's options
  mapped; edge cases EC-392 … EC-401 and EC-197, EC-194.
- The two extensions already on Struct*: `packages/extensions/{assembly-symmetry,command-language}/src/struct*` and
  their `_spec`s (lazy stubs, the extension context's `commands`).
- The package: `src/encoder.ts`, `backend.ts`, `backends/`, `controls.ts`, `headless.ts`, `ui.tsx` (v5's), Prism's
  `prism-viewer*.ts`; the engine's animations (`packages/plugin/core/src/state/animation/`).
- The plugin's clock port, `export.image` and its plan (plugin › Canvas › Image), the busy overlay (`holds`,
  `viewerSpec.busy`), the viewer's Export (Outputs), the story and trajectory models.

**Items**, a commit at each, each test shown failing on the parent:

1. **The held clock** (plugin › Ports): `clock.hold()` → a stepper; the DOM clock's own frames ignored until released,
   released on every outcome. Proof: plugin tests (a story and a trajectory stepping frame-exact; release on cancel and
   failure).
2. **A frame renderer below `export.image`** (plugin › Canvas › Image): the plan resolved once, a frame read as `rgba`
   on demand with the overlays, for a run that holds the export lane. Proof: plugin tests with the stand-in canvas host.
3. **The plugin part** (`src/struct-plugin.ts`, lazy): `video.export` and `video.encoders` as designed; the run (resolve,
   check, hold, step, render, encode, finish, save, restore: the scene, camera, story step and frames as before, on
   every outcome, EC-397); `holds: true`, Cancel by the signal; the four tasks (Spin, Rock, Story, Trajectory) and the
   engine's exportable animations through the engine hook until providers exist (F-ANIM-3); the defaults as settings
   (`config.video.defaults`, `config.video.maxFrames`); the WebCodecs backend by default, the WASM one composable;
   headless in Node. Proof: plugin and headless tests (a 1TQN turntable's frames and file; a refused size; cancel
   mid-run restoring; no encoder; EC-392 … EC-401).
4. **Export's Animation output** (`src/struct-viewer.tsx`, and the viewer's Export): Image | Animation, the shared frame
   (preview, crop, Resolution, Axes, Scale, Legend kept when the switch flips), the animation select (the four, then
   Other), each task's form, frame rate, format, quality, Encoding folded, name, the footer's states (checking, greyed
   with its reason, the output line, Render, Saved with Save again and ✕); the task in the busy overlay ("Rendering frame
   120 of 300", Cancel). Proof: jsdom tests through the app's composition; `Viewer/Extensions/Video export` stories
   (each task, the footer's states, the overlay, narrow).
5. **The app composes it**, lazy; **measured**: a 1TQN turntable's time a frame and memory (headless or a heavy-lane
   test), reported. Proof: the app's test; the numbers.
6. **v5's options reachable**: every row of the design's mapping, a test per kept option.
7. **Specs**: the package's `_spec` (the commands, the run, the restore, the defaults); plugin › Ports (the held
   clock), › Canvas › Image (the frame renderer); the viewer's › Export (Outputs, the shared frame); extensions.md's
   entry status.

**How**: headless first; reuse the package's backends and `resolveVideoParams`, write the loop on the held clock (the
engine's loop is not ours). **Sizes**: the app's start is 4,925,195 of 4,930,000 B: your stub must add almost nothing
(no params at start; the output place's id and label only); the encoder library a chunk of its own, loaded by the first
`video.encoders`; report the start and the single file (8,290,000 budgeted) and trim before asking for a raise. The
plugin's minimal spec unchanged (+145.9 of +147 kB): the held clock and the frame renderer are in the plugin; measure
them, and keep them out of the minimal bundle if they grow it. Code and specs cite spec sections, never `.scaffolds`
design files.

**Where**: a worktree on `struct/video`. Touches `packages/extensions/video-export/src` (the two entries, `src/struct/`,
their `_test`), the plugin's clock port and image export, the viewer's Export, the app's composition and test
(additive: one line, one describe block, as MODEL-ARCHIVE beside you), the Storybook's extension stories. Not the
package's Prism or v5 entries (kept until slice-4), not MODEL-ARCHIVE's files. Headers: `@author David Sehnal
<david.sehnal@gmail.com>`, year range to 2026. Hot files never staged (the lockfile, manifests, configs, `biome.json`,
the work folder, `.v6/`, `packages/struct/TODO.md`): declare a need and stop if it blocks. Never `git stash`. No
network. No browser pane. Leave nothing running; wait for background work before ending your turn.

**Checks**, each its own command, green only on exit 0 with a non-zero test count:
- `pnpm test:unit packages/extensions/video-export packages/struct apps/struct-viewer --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`
  three times, one with `--sequence.shuffle.files`; any unhandled error fails it;
- `npx tsc -b`; the Storybook's `tsc`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
- `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
- `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct` and `no-design-citations`;
- `pnpm check:layout --filter struct-viewer-extensions` and Export's stories.
`file-size`, the workspace check and lint before you report.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 350 words): commits; each item with its proof and parent-red evidence; each check with its exit code
and count; the start, the single file, the plugin's minimal and the chunks; the measurements; v5's options mapped; the
changelog text; what to look at in the app (1TQN: Export › Animation, Spin 4 s, Render, the overlay with Cancel, the
saved file; a story's animation; a trajectory).
