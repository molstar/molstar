# Lane TESTS: the test suites reconciled

**Model**: strong (judging what each test is worth). **Base**: `struct-viewer` after slice-5's close (`git log
--oneline -1` shows the base the launch names, or later; stop otherwise). Branch `struct/tests`. Runs alone: no other
lane runs beside it.

**Why**: slice-6's plan, stage 1; slice-5's `review.md` › The test suites; the principle §tests-replace
(`.scaffolds/principles/testing/rules.md`). The author, 2026-12-01: "we should really be able to test everything under
a minute (or even faster) on the quick lane … perf and memory … should be "dev time" tests"; "we always end up in this
place where we just keep accumulating tests and then the development slows to a crawl".

**Read first**: `review.md` › The test suites (the measurements and the proposal); `AGENTS.md` › Tests: three lanes;
`vitest.config.ts`; `test-harness/`; `.scaffolds/struct/execution/merge-checks.mjs`; each package's `_spec` sections the
tests cite.

**Scope**: Struct* (`packages/struct/*`, `apps/struct-viewer`) and Seq* next (`packages/seq/*`). Not the old Seq*
(`packages/sequences`, removed in slice-7), not Prism, not the particles, not the engine's packages.

**Items**, a commit at each:

1. **Measure**: the quick lane's wall time for each scope package and in total, on a quiet machine (`uptime` under 3),
   each file's time and each test over 300 ms, from Vitest's JSON reporter. Record the table in your report.
2. **Classify every test file** in scope, one line each in your report: **contract** (a behaviour a `_spec` names; it
   cites the section), **regression** (one past bug: folded into its behaviour's contract test, or deleted where that
   test already covers it), **scaffold** (a lane's dev aid, a debug or exploratory test: deleted), **slow by waste**
   (a fixture built per test or per `describe`, a remount per test, real timers where fake ones serve: fixed),
   **slow by nature** (a large fixture, a full sweep: moved to medium with a quick representative kept).
3. **Act on it**: fold, delete, fix, move. Coverage of behaviour is never dropped: a deleted test names the test that
   covers its behaviour; a folded one keeps its case as a case of the contract test.
4. **The budget**: Struct* and Seq* (next) quick lanes under 30 s wall together, one package under 10 s. If a package
   can't get there without dropping coverage, stop and report what holds it.
5. **The layout check removed** (the author, 2026-12-01: "the layout checks in the current form were an overreaction and
   should have just been an one-off run to fix things"; new UI is reviewed as it is added, by the look): delete
   `packages/struct/viewer/_layout/` (the check, `analyze.mjs`, the fixtures, its tests), the root `check:layout` script,
   and what exists only for it (a story hook such as `__molstarStorySettle` where nothing else reads it; comments that
   cite the check, in code, stories and tests); keep what a story or a test needs for itself. The viewer's `_spec` row
   and section on it removed or rewritten. Its 25 min a full run go with it; it stays in git's history for a one-off.
6. **`merge-checks.mjs` prints the quick lane's wall time** against the budget (a breach is a line in its output, not a
   failure: the merge decides).

**How**: no behaviour change (no source outside `_test/`, the test harness and the layout check's removal); each deleted or
folded test listed; the medium lane still green; the quick lane run three times, one shuffled (`--sequence.shuffle`).

**Where**: a worktree at `.claude/worktrees/tests` (made by the orchestrator). Touches test files in scope, the layout
check and what cites it; `merge-checks.mjs` is the orchestrator's (its layout steps already removed). Headers per `AGENTS.md` on
every file you modify. Hot files never staged: the lockfile, manifests, configs, `.v6/`, `.scaffolds/`. Never
`git stash`. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (scoped) and, once at your end, the
quick and medium lanes over the whole scope with the excludes (`--exclude '**/*particle*/**' --exclude '**/*particle*'
--exclude 'packages/prism/**'`, each its own argument). Green only on exit 0 with a non-zero count.

**Commit as you go** (`struct(tests): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the budget is met and the checks are green, or a package can't meet it without dropping coverage, or the same
check failed twice after a fix, or a step is refused by the permission system (report it; don't work around it).

**Report** (under 800 words): the before and after times per package; the classification's counts per package and
kind; each deleted test with the test that covers it; the moves to medium; what the layout check's removal deleted and what it kept; each check with its
exit code and count.
