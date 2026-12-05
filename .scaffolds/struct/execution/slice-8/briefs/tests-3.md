# Lane TESTS-3: the tests' last debts

**Model**: Sonnet (closed items with named proofs). **Base**: `struct-viewer` (your worktree is cut at the launch's
commit; `git log --oneline -1` shows it or later; stop otherwise). Branch `struct/tests-3`. Beside you: EXT-STORIES
(Struct*'s Storybook stories; you don't touch them).

**Why**: slice-8's Gate 1 (the author, 2026-12-01: "ok, let's do a loop for overnight run for this"); `review.md` ›
Sort O3, O4, O5, O6; MEMORY's finds (`findings.md` › MEMORY › Open).

**Read first**: `AGENTS.md` › Tests (the lanes, "a test slow by nature moves", "slow by waste is fixed", files share
their worker); `.scaffolds/principles/testing/rules.md` (line 22: "Wait on conditions, never fixed sleeps or counted
turns"); `test-harness/_spec/README.md` (`itWithin`); `.scaffolds/struct/design/edge-cases.md` › Outcome (the untested
rows); `findings.md` (slice-7's and slice-8's notes on the single quick-lane failure under full runs).

**Items**, a commit each; each fix's test shown failing before (or the failure reproduced by seed) and green after:

1. **O3, the recurring single failure under full runs**: find it (full quick lane runs, `--sequence.shuffle` with
   seeds, the order bisected as MEMORY did for `host.test.ts`), fix its cause (state a file leaves for the next, a
   wait, a clock). Also MEMORY's shuffled finds: `packages/struct/.../snapshots.test.ts` (fails alone with seed
   1796168594879), `looks.test.tsx` (seed 1796167880812), `apps/struct-viewer` `compose.test.ts` (failed once). Proof:
   each seed green; five full shuffled quick runs green.
2. **O4, the counted waits**: every wait that counts turns, ticks or microtasks (`for (…) await`, `await
   Promise.resolve()` chains, `setTimeout(…, n)` waits) in the quick and medium lanes' tests becomes a wait on its
   condition (the repo's helper if it has one, else one shared helper with a load-sized budget). List them first
   (`grep`), then each fixed. Proof: the list before and after (zero counted waits, or each kept one with why).
3. **The clock in the quick lane**: `packages/core/src/util/_test/markdown.test.ts` asserts a 200 ms bound in the quick
   lane (283 ms once): `itWithin` (its bound heavy only). Search for other wall-clock asserts in quick tests and do the
   same. Proof: the list.
4. **O5, `@molstar/ui`'s `typecheck:storybook`** (`tsc -p tsconfig.storybook.json`): its 16 errors fixed (in the
   stories and tests, not by loosening the config), and the command added to CI (`.github/workflows/`, beside the
   other typechecks) and to `merge-checks.mjs` when `packages/ui` changes. Proof: exit 0; the CI step.
5. **O6, the untested edge cases**: for each of the 28 rows of `edge-cases.md` with Outcome "untested" whose behaviour
   exists in code, a test named with its id (`EC-<n>`), in the lane its cost fits; a row whose behaviour turns out not
   built is marked so (not tested). Proof: the rows' Outcome updated (the orchestrator commits `.scaffolds/`: list the
   new Outcome per id in your report instead of editing it).

**Where**: a worktree at `.claude/worktrees/tests-3`. Touches test files across packages, `vitest.setup.ts` if a reset
belongs there, `.github/workflows/` (item 4), `.scaffolds/struct/execution/merge-checks.mjs` (item 4). Not: source
behaviour (a real bug found is fixed only if small and in Struct*, said; else reported), the engine's sources,
`packages/struct/storybook`'s extension stories. This lane commits its config and CI changes itself, in one commit of
their own, listed. Headers per `AGENTS.md`. Never `git stash`, never `git reset`, never a shell `&`. Write only in your
worktree and your own temporary space. Never touch the network.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, ui's `typecheck:storybook`; the
quick and medium lanes (`--exclude '**/*particle*/**' --exclude '**/*particle*'`; the config now caps workers by
memory: don't raise it), five shuffled quick runs; `node .scaffolds/struct/execution/merge-checks.mjs --base
struct-viewer` once at the end. One wide run at a time.

**Commit as you go** (`slice-8(tests-3): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 600 words): commits; the recurring failure's cause and fix; each seed; the counted waits before and
after; the clocks moved; the typecheck errors and the CI step; each EC id → its test (or "not built"); each check's
exit code and the quick lane's time; any rule broken.
