# Lane HOVER-PERF: the hover's allocation back to its baseline

**Model**: strong (a bisect across merges and the hover's frame path, engine and plugin). **Base**: `struct-viewer` at
the orchestrator's head (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows `5c85c1b65` or later;
stop otherwise). Branch `struct/hover-perf`. TRIM runs beside you (reporting, behaviors, the stubs, files past 800
lines: not the hover).

**Why**: slice-4's plan, stage 1 (the fix slice; the author, 2026-11-29: "slice-4 for the hover perf"). The struct
plugin's `hover.quick` cases "through the engine" and "with the engine highlight" read about +4,250 B a step over their
baseline, already at `d0b8b5481` (slice-2, before INTERACT) and still on `struct-viewer` (PAE-BOX's bench). The
instance's rule: a known regression blocks the next merge on its path (Adaptations, slice-3's B3).

**Read first**: `packages/struct/TODO.md` › Hover allocation; `packages/struct/AGENTS.md` (the perf tier);
`test-harness/` (the allocation guard); the plugin `_spec` › Interaction › Channels (marks their own channel, hover on
top; PAE-BOX's design); `packages/struct/plugin/src/features/hover/` (`index.ts`, `labels.ts`, `_test/hover.quick.ts`);
`packages/graphics/src/gl/_test/hover.quick.ts` (the engine's own case, at its baseline).

**Items**, a commit at each:

1. **Find where it came from**: bisect with the struct plugin's `hover.quick` (`test:perf`) from HOVER's merge to
   `d0b8b5481`; name the commit and the allocation (an object, a closure, an array a step). Proof: the bisect's log in
   the report (commit, B/step either side).
2. **Bring it back**: remove the allocation on the hover's step path (reuse, a scratch object, no closure a move), the
   behaviour unchanged (labels, marks, the one highlight, the band's link). Proof: both cases at or under their baseline
   in `hover.quick` (before and after in the report, three runs each); the hover's tests green.
3. **Guard it**: the case's baseline in the harness kept tight enough that +4 kB a step fails it. Proof: the guard red
   with the allocation put back.
4. **`canvas-marks.test.ts` › a hovered bond lights and labels its atoms** (failed once in an unshuffled full run,
   slice-2's `fixes.md`): run the hover feature's tests three times, one shuffled (seed recorded); find the cross-file
   leak or timing dependency, fix it, or report it as not reproduced with the runs. Proof: the runs and seeds; the fix
   with a test red on the parent if one is found.

**How**:
- **minimal code**: reuse `@molstar/core`'s helpers; a scratch object reused per step is fine on the hot path, with a
  comment saying why.
- **its performance representative**: the two `hover.quick` cases and graphics' `hover.quick` (must not move).
- **not the engine's design**: marks, hover and select keep PAE-BOX's channels and precedence.

**Where**: a worktree at `.claude/worktrees/hover-perf` (made and installed by the orchestrator). Touches the hover
feature and what its step calls; out of scope the marks' design, Seq*'s band, reporting. Headers per `AGENTS.md`
(`@author David Sehnal <david.sehnal@gmail.com>`, years to 2026). Hot files never staged: the lockfile, manifests,
configs, `.scaffolds/`, `.v6/`, `packages/struct/TODO.md` (say what to change in it in the report). Never `git stash`.
Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command, green only on exit 0 with a non-zero test count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/graphics/src/gl apps/struct-viewer` (the excludes); the hover's `test:perf`
cases (struct plugin and graphics); `npx tsc -b`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
`node packages/struct/_measure/sizes.mjs`; `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`.
Run perf on a quiet machine (`uptime` under 3) and say the load. Already red at the base: name it, don't fix it.

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof; each check with its exit code and test count; the
bisect; B/step before and after; what to change in `packages/struct/TODO.md`; the changelog text if user-visible.
