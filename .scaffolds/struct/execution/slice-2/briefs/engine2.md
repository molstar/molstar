# Lane ENGINE2: the click slop, streaming without a canvas

**Model**: strong (engine changes the author agreed). **Base**: `struct-viewer` (`git reset --hard struct-viewer`
first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop otherwise). Branch
`struct/engine2`. Beside you: CMDS (`packages/struct/plugin` features) and SHELL (`packages/struct/viewer`, `apps/`,
`packages/ui` shell and stage).

**Why**: slice-2, stage A, wave 2 ([plan](../plan.md), Gate 0's Re-plan line, the author 2026-11-26: "As
recommended": ENGINE2 now with two asks; the `StateBuilder` retry later). G2-2 in `../slice-1/gate-2.md`; G-8 in
`../slice-1/gaps.md`.

**Read first**: `../slice-1/gate-2.md` G2-2; `../slice-1/gaps.md` G-8; `.scaffolds/struct/design/` plugin-context.md
(the engine bridge, ports, settle and pending work), interaction.md (click and drag, the slop), canvas.md (the camera
model); the plugin's `src/events/config.ts` (`interaction.clickSlopPx`) and `src/events/input.ts` (~254, the forwarded
gestures' slop); the engine's canvas input (find where the canvas decides click vs drag: mouse < 4 px, touch ≤ 4, XR
20, hard-coded); `packages/plugin/core/src/behavior/dynamic/volume-streaming/` (`behavior.ts`, `transformers.ts`); the
plugin's volume feature (`packages/struct/plugin/src/features/volume/`) and its test's canvas stand-in.

**Items**, a commit at each:

1. **The click slop from config**: the engine's canvas takes its click slop (pointer, touch, XR) as a setting with
   today's values as defaults; the plugin passes `config.interaction.clickSlopPx` through the bridge, so canvas clicks
   and forwarded gestures use one value. Proof: an engine test that a 5 px move is a click at slop 6 and a drag at 4;
   a plugin test through the config.
2. **Volume streaming over the camera model, not a canvas** (G-8): the streaming behavior reads the camera (position,
   view) from a model it is given, not `canvas3d` at construction; headless streaming works with no canvas; the volume
   test's stand-in removed. Proof: a plugin test streaming headless with no canvas.
3. **`unregister` drops its queue** (G-8): `VolumeStreaming.unregister` (and off, undo, dispose) drops its queued and
   in-flight query and releases its `streaming` pending work; a query never runs against removed cells. Proof: a test
   that queues a query, unregisters, and sees no read and settle released.
4. **Each measured**: the hover and click path allocates nothing new (the existing allocation case, before and after);
   streaming's per-camera-change cost unchanged (a quick representative). Proof: the numbers in the report.
5. **Specs**: the engine's and the plugin's spec lines for both (plugin-context.md's engine bridge, the volume
   feature's `_spec` section). Proof: the sections.

**How**:
- **engine changes as agreed only**: these two; anything past them (the state retry, another engine API) stops the
  lane. Keep Mol\* 5.x behaviour by default (defaults equal today's values); a v6 break goes in the report for
  `breaking-v6-changes.md`.
- **fixes fit the architecture**: through the bridge (`src/engine/bridge.ts`, the one file allowed rxjs), ports and the
  camera model.
- **minimal code**: reuse `@molstar/core` helpers; a file past 800 lines is a question, past 1500 a failure.

**Where**: a worktree on `struct/engine2`. Touches the engine's canvas input in `packages/graphics`,
`packages/plugin/core/src/behavior/dynamic/volume-streaming/`, `packages/struct/plugin/src/engine/` (the bridge),
`packages/struct/plugin/src/features/volume/`, `packages/struct/plugin/src/events/` (the slop's config path), their
tests and specs. Out of scope: other plugin features (CMDS), `packages/struct/viewer` and `packages/ui` (SHELL).
Headers: the repository's rule (`@author` of the git user, year range to 2026). Hot files never staged: the lockfile,
manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree
and your own temporary space. Never touch the network.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/graphics packages/plugin/core packages/struct/plugin <excludes>` (the plugin's three times, one
with `--sequence.shuffle`); `npx tsc -b`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace` (read past the
unbuilt-`lib/` lines); `node packages/struct/_measure/sizes.mjs`. Native GL is left to CI. If `tsc -b` shows errors in
files you never touched, run `npx tsc -b <that package> --force` first (stale build info). Already red at the base: name
it, don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or an engine change past the two asks is needed.

**Report** (under 500 words): commits; each item with its proof; each check with its exit code and test count; the
measurements; assertions deleted, skipped or weakened, and every changed expectation with why; the changelog and any
breaking-change text; drift, gaps and followups.
