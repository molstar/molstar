# Lane ORDER-FIX: tests that fail in a shuffled order or under load

**Model**: fast (a closed list: reproduce with a seed, fix the leak or the timing). **Base**: `struct-viewer` at
`1da67e06a` or later (the worktree is made at the head; confirm `git log --oneline -1`). Branch `struct/order-fix`.
DATA-FIX runs beside you (five small feature fixes: not these tests).

**Why**: slice-4's plan, stage 4. The root `AGENTS.md` › Tests: files share their worker's module registry
(`isolate: false`), so a file restores the module state it changes; a test slow or flaky by waste is fixed, not moved.

**Read first**: root `AGENTS.md` › Tests; `vitest.config.ts` and `vitest.setup.ts`; slice-2's
`.scaffolds/struct/execution/slice-2/fixes.md` lines ~34 and ~54; slice-4's `findings.md` (HOVER-PERF's and UI-FIX's
notes on shuffled runs).

**Items**, a commit at each; for each, reproduce first with a recorded seed, then fix the cause (a restored registry,
a stubbed global, a fake clock, a fixture computed once), then show it green under the same seed and two others:

1. **The export test in a shuffled run** (fixes.md ~34).
2. **Seq\*'s `pairs-filter-bins`** in one shuffled order (fixes.md ~54).
3. **The Storybook stand-in's marker transformer without a display name** (SYMMETRY's seed 1795820625252: state-tree
   and origins tests fail in a shuffled run).
4. **`packages/struct` shuffled, seed 1129** (HOVER-PERF: snapshots-view, story-card, story-open, origins and state-tree
   fail at the base; may overlap item 3), and `scene-view.test.tsx` › "the inspector's representative…" once under
   load.
5. **`webgpu-bundle-frag-depth`** (19 of 20 replayed draws under load): make it independent of load (wait on the
   draws, not a time), or move its timing-sensitive part to the heavy lane with a quick representative (AGENTS.md).

**Where**: a worktree at `.claude/worktrees/order-fix`. Touches tests, their fixtures and setup; a source change only
where a test shows module state that is never restored (say why). Headers per `AGENTS.md`. Hot files never staged
(lockfile, manifests, configs, `.scaffolds/`, `.v6/`, TODOs). Never `git stash`. No network.

**Checks**, every test run with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`: `pnpm test:unit packages/struct packages/sequences packages/seq packages/ui
apps/struct-viewer --sequence.shuffle --sequence.seed=<seed>` for each seed you used, and unshuffled; the WebGPU file
with Dawn (`pnpm test:medium packages/plugin/headless`); `npx tsc -b`; `pnpm lint`; `pnpm format:check`.

**Commit as you go.** **Stop when** green, or a check fails twice after a fix, or a step is refused (report it).

**Report** (under 400 words): commits; each item: the seed that reproduced it, the cause, the fix, the seeds green;
checks with exit codes; anything not reproduced (with the runs).
