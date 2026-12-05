# Lane MEASURE: every budget at full size; the edge cases' outcome column

**Model**: strong (judging what each budget measures and whether a run is a fair measurement). **Base**: `struct-viewer`
at the launch's commit (`git log --oneline -1` shows it, or later; stop otherwise). Branch `struct/measure`. Runs
**alone**: the numbers are taken on a quiet machine (`uptime` under 3 before each measured run; wait for it, and say the
load at each).

**Why**: carried since slice-4 (`slice-4/plan.md`: "the measurements with the outcome column: at full size once the
code settles; the hover's allocation and the trims are measured here"); slice-6's plan, the close; the author: "Run the
measurements first" (before the slice's look). Stages 1–4 have merged, so the code has settled.

**Read first**: `packages/struct/plugin/_spec/README.md` › Performance (the representatives and budgets) and every
other spec's Performance rows (`packages/struct/viewer/_spec/README.md`, the extensions' `_spec`, `packages/seq/*`'s if
the band's rows point there); `AGENTS.md` › Tests (the lanes; the opt-in tiers on `test-harness/`: `test:perf`,
`test:scaling`, `test:heap`, `test:browser`); `packages/struct/_measure/` (`sizes.mjs`, the engine and plugin entries);
`packages/struct/plugin/vitest.perf.config.ts`; `.scaffolds/struct/design/edge-cases.md` (300 items, its rules:
"a feature is done when every item it covers has a test or an outcome").

**Items**, a commit each:

1. **Every budget at full size**: each Performance row of the plugin's spec (and the viewer's, the extensions', the
   band's) measured as its text says (the fresh process, best of N, 1,000,000 atoms, 10,000 cells, 2,000-cell
   sessions, the hover path's allocations, the facts at 1,000,000 atoms), with the tiers that exist (`test:perf`,
   `test:scaling`, `test:heap`, the heavy lane's `itWithin` bounds for Struct*: `pnpm test:heavy` filtered to
   `packages/struct`, `packages/extensions`, `apps/struct-viewer`, the three excludes) and `sizes.mjs`. Where a row has
   no harness, write the smallest one in the tier it belongs to (never the quick lane) and say so.
2. **A record** `.scaffolds/struct/execution/slice-6/measurements.md`: one table, a row per budget: the representative,
   the budget, the measured value, the load at the run, pass or breach, the harness that measured it (file and
   command); then the app's byte budgets (`apps/struct-viewer/package.json` `molstar.budgets` and the actual sizes),
   the quick lane's wall time (scoped and whole, on the quiet machine). A breach is reported with what drives it (a
   profile or an allocation trace's top entries), not fixed, unless the fix is a one-line regression from slice-6 you
   can name by commit (then fix it with a test and say so).
3. **The edge cases' outcome column**: in `.scaffolds/struct/design/edge-cases.md`, a column **Outcome** for every
   `EC-<n>`: the test(s) naming it (`file › test name`, found by searching the tests for the id), else the outcome
   ("built, untested: <why>", "not built: <where it is owed>", "dropped: <reason>" as the rules say). Read the test to
   check it checks the behaviour the row says, not only that it mentions the id; a mismatch is "named, not checked". A
   summary at the top: counts by outcome and by area; the untested and not-built ones listed for the close.

**How**: the measured runs on a quiet machine only; the look isn't needed (no UI change). Never touch the network
(fixtures only; 1,000,000 atoms by repeating 1CBS as the spec says).

**Where**: a worktree at `.claude/worktrees/measure` (made by the orchestrator). Touches `.scaffolds/struct/execution/
slice-6/measurements.md`, `.scaffolds/struct/design/edge-cases.md` (this lane's exception to "never stage
`.scaffolds/`": these two files only), harness files in the perf tiers (`*.quick.ts`, `*.heap.ts`, scaling cases,
`_measure/`) where a row has none. Not: source, except a named one-line regression fix. Headers per `AGENTS.md`.
Never `git stash`. Write only in your worktree and your own temporary space.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` if you touched code or harness
files. Every Vitest run with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`,
each its own argument.

**Commit as you go** (`struct(measure): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the record and the column are written, or a measured run can't be fair (the machine never quiet for an hour:
report it), or a step is refused by the permission system (report it; don't work around it).

**Report** (under 700 words): commits; the budget table's breaches and near misses (within 10 %), each with what drives
it; harnesses added; the quick lane's times; the edge cases' counts by outcome, the untested and not-built ones by area
(the list in the file, the counts here); what the close should decide.
