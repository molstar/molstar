# Lane PLUGIN-FIXES: the plugin's and the viewer's correctness

**Model**: strong (state handling, events, lifecycle, the config's surface). **Base**: `struct-viewer` (your worktree is
cut at the launch's commit; `git log --oneline -1` shows it or later; stop otherwise). Branch `struct/plugin-fixes`.
Beside you: CLEAN-ROOM (test-harness and three extensions' files); you don't touch those.

**Why**: slice-8's Gate 1 (the author, 2026-12-01: "ok, let's do a loop for overnight run for this"); `review.md` ›
Sort R1, R6, R8, O1.

**Read first**: `.scaffolds/struct/execution/slice-8/review.md` › The strong review (Major: the inspector's second
press, the events; Minor: the snapshot asset, `group()` after dispose, density's entries, `framePadding`, the suspected
three; The open items, proposed: config read by nothing); `packages/struct/plugin/_spec/README.md` › Lifecycle, Events,
Configuration; `packages/struct/viewer/_spec/README.md` › Inspector; `packages/struct/AGENTS.md`; `packages/struct/TODO.md`.

**Items**, a commit each; each test shown failing on the parent:

1. **R1, the inspector's second press** (`viewer/src/views/scene/scene-inspector.ts:428`, `scene-view.tsx:563`): a
   second pointer down while a press is open ends (or counts) the open one first; `editing` returns to false and
   `transactions.idle()` resolves; `endGesture` once. Proof: a two-pointer test.
2. **R6, the events** (`plugin/src/events/types.ts:62`, EC-247): `resized`, `context-lost`, `context-restored`
   emitted from the engine's own subjects through `engine/bridge.ts` (no engine change: stop if one is needed), with
   tests; or, for any the engine doesn't expose, removed from the type and the spec with the reason.
3. **R8, the minors**: a removed Snapshots step's image asset deleted (on overwrite, after `restoreMs`, on clear and
   dispose: `features/snapshots/model.ts:318-333`); `commands.group()` after `dispose()` refused with
   `struct.plugin.disposed` (`commands/runner.ts:150`, spec › Lifecycle); density's and the layers' per-structure
   entries pruned when the structure goes (`features/volume/density.ts:100-122`, `look/layers.ts:330`);
   `config.camera.framePadding` applied on the canvas path too (`features/camera/index.ts:205`) and TODO.md's line
   corrected; the suspected three checked and fixed if real (`features/sequence/runtime.ts` `show()` with no
   generation guard; `snapshots/model.ts:617` `playbackTick` during `#inFlight`; `persistence/stores.ts:276`
   `writePreference` after dispose), each with a test or a note why it can't happen.
4. **O1, config read by nothing**: read `presets.defaultHierarchy` (`load/pipeline.ts:369`'s literal `'default'`) and
   `themes.palette.legacy` at a session restore with no palette (EC-316). Drop from the config, its types and the
   spec's Configuration table, naming each in Struct*'s TODO: `reporting.toast.minSeverity`, `holdMs`,
   `interaction.touch.*` (EC-325), `interaction.plot.click`, `labels.maxLines`, `channels.*.color`,
   `granularity.lasso`, `canvas.contextRestoreTimeoutMs`, `canvas.frameBudgetMs`, `particles.star.tomograms`,
   `component.reresolveOnFrame` (EC-269; and the spec's line ~1361 that says playback reads it), the per-representation
   legacy palette (EC-317). Before dropping each, `git grep` the repo (apps, extensions, examples, docs): a key read
   anywhere stays. A breaking entry is not needed (v6 unreleased); the changelog entry names them.

**How**: fixes through the plugin's architecture (features, behaviors, ports, registries), never local patches; reuse
`@molstar/core` helpers before new ones; files past 800 lines a question.

**Where**: a worktree at `.claude/worktrees/plugin-fixes`. Touches `packages/struct/plugin`, `packages/struct/viewer`
(the inspector), their specs, Struct*'s TODO. Not: the engine (`packages/graphics`, `model`, `core`: stop and report),
`@molstar/ui`, the 15 files CLEAN-ROOM rewrites. This lane commits its own manifest or lint changes, if any, in one
commit of their own. A changelog entry in `.v6/changelogs/`. Headers per `AGENTS.md`. Never `git stash`, never `git
reset`, never a shell `&`. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, `node
.scaffolds/struct/execution/merge-checks.mjs --base struct-viewer`; tests with `--exclude '**/*particle*/**' --exclude
'**/*particle*'`; `packages/struct/plugin`'s quick lane three times, one `--sequence.shuffle`. One wide run at a time.

**Commit as you go** (`slice-8(plugin-fixes): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step needs the engine, or a step
is refused by the permission system (report it; don't work around it).

**Report** (under 500 words): commits; each item with its proof and parent-red test; the config keys read, dropped or
kept (with where they're read); spec lines changed; each check's exit code; any rule broken.
