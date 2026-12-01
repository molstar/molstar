# Lane TESTS-2: the quick lane's floor and the viewer's tests

**Model**: strong (the test runner's configuration for the whole repository; judging what each viewer test is worth).
**Base**: `struct-viewer` after PATTERNS-2's and SCENE-FORMS' merges (`git log --oneline -1` shows the base the launch
names, or later; stop otherwise). Branch `struct/tests-2`. Runs alone, between the two pairs of stage 1: no other lane
runs beside it, so its timings are taken on a quiet machine.

**Why**: TESTS (slice-6, `findings.md`) found the quick lane's floor: with a filter that runs no tests, the Struct* and
Seq* (next) scope takes 28 s wall, 62 % imports and 21 % a jsdom environment per file, so the 30 s budget can't be met by
editing tests; and it classified the files without reading them, so nothing was pruned. The author, 2026-12-01: "we
should really be able to test everything under a minute (or even faster) on the quick lane"; "we just keep accumulating
tests and then the development slows to a crawl"; the medium moves dropped ("merge the three, drop the medium moves":
they moved time, not saved it). The principle §tests-replace.

**Read first**: `findings.md` › TESTS (its numbers); `AGENTS.md` › Tests: three lanes (why `isolate: false`, the module
registry shared per worker, `vitest.setup.ts`'s cleanup); `vitest.config.ts`, `vitest.setup.ts`; the viewer's
`src/_test/` (its fixture, `fixture.ts`) and the plugin's.

**Items**, a commit at each:

1. **Measure on a quiet machine** (`uptime` under 3): the floor (a filter that matches no test) and each package's
   quick lane, for Struct* and Seq* (next); each file's import time and environment time from Vitest's reporter.
2. **The floor by configuration** (an exception to "configs never staged": `vitest.config.ts` and `vitest.setup.ts` are
   yours in this lane, said in the report): the jsdom environment shared across a worker's files instead of made per
   file, if Vitest allows it with `isolate: false` (a document reset between files instead of a new environment);
   imports cut where one file pulls a large graph it doesn't use. Every package's quick lane stays green, not only the
   scope's: run the whole quick lane once at the end.
3. **The viewer's tests read and consolidated**: every file in `packages/struct/viewer/src/_test/` read; tests of one
   behaviour merged into its contract test (one mount, several expectations, instead of a mount per expectation); a
   test whose behaviour another test already covers deleted, naming that test; per-file fixtures shared where they are
   built per `describe` or per test. No behaviour's coverage dropped. The viewer's 73 files fewer, so fewer imports and
   environments.
4. **The same pass over the plugin's slowest files** (the top 20 by time), if the budget still needs it.
5. **No medium moves to meet the budget**: a test goes to medium only if it takes a second or more (`AGENTS.md`).

**The budget**: Struct* and Seq* (next) quick lanes under 30 s wall together on a quiet machine; one package under 10 s.
If configuration and consolidation can't reach it, stop and report the floor and what holds it.

**How**: before and after numbers for every change; the whole repository's quick lane three times at the end, one
shuffled (`--sequence.shuffle`); the medium lane green; `export.test.tsx` › "the camera's rows…" (fails 1 shuffled run in
5, also at TESTS' base): its cause found and fixed if it is in the viewer's tests.

**Where**: a worktree at `.claude/worktrees/tests-2` (made by the orchestrator). Touches `vitest.config.ts`,
`vitest.setup.ts`, test files and test helpers in Struct* and Seq* (next). Not: source outside tests (no behaviour
change). Headers per `AGENTS.md`. Hot files never staged otherwise: the lockfile, manifests, `.v6/`, `.scaffolds/`.
Never `git stash`. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (it prints the quick lane's time
against the budget); the whole quick lane at the end; the medium lane. Every test run with `--exclude
'**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`, each its own argument. `pnpm
check:workspace` fails in a worktree (build assets): the orchestrator runs it after the merge.

**Commit as you go** (`struct(tests-2): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the budget is met and the checks are green, or the floor can't go lower without dropping coverage, or the same
check failed twice after a fix, or a step is refused by the permission system (report it; don't work around it).

**Report** (under 800 words): the floor and each package's time before and after, on a quiet machine; the config
change and why it is safe under `isolate: false`; the viewer's files before and after, each merge and deletion with the
test that covers it; the plugin's pass if done; the flake's cause; each check with its exit code and count.
