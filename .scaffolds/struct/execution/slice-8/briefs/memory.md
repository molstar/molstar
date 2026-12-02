# Lane MEMORY: the tests' memory

**Model**: strong (the test config's pool and every package's tests; a measure-then-fix lane). **Base**: `struct-viewer`
(your worktree is cut at the launch's commit; `git log --oneline -1` shows it or later; stop otherwise). Branch
`struct/memory`. Beside you: one other lane (PLUGIN-FIXES); the machine is shared.

**Why**: the author, 2026-12-01: "we need to figure out what tests take 15+GB of memory like currently running and fix
these!"; "make the memory fix a lane after the measurement". The machine has 16 GB; with lanes' test runs at once it
swapped (4.3 GB of swap) and a scoped quick lane took 282 s instead of ~30 s.

**What was measured** (`measurements/heap-quick.txt`, this folder): the quick lane at 4 workers, `--logHeapUsage`:
every worker reaches 800–920 MB of heap (`isolate: false`: a worker keeps every module and whatever a file leaves
behind); at the default worker count (cores − 1 = 9) that is 8 GB of heap, more in RSS, and two runs at once exceed the
machine. Files that grow a worker's heap most within themselves: `core/src/math/geometry/_test/periodic-box.test.ts`
(+370 MB in 5 tests), `extensions/model-archive/src/_test/struct-viewer.test.tsx` (+253), `seq/core` `gff-bounds`
(+231), `seq/examples` `msgpack.test.ts` (+226), `apps/struct-viewer` `compose.test.ts` (+149), and the rest listed.
The medium lane and RSS (what the OS sees) were not measured.

**Items**, a commit each:

1. **Measure what the OS sees**: the peak RSS per worker and in total for the quick and the medium lanes at the default
   worker count, alone on the machine (no other lane's run: wait for `uptime` under 6), and which files the peak
   follows. A small script under `scripts/` (or the test harness) that prints it, kept for the next time. Proof: the
   numbers in your report and in `measurements/`.
2. **Fix what holds memory, at its source**: for each file whose heap grows by more than ~50 MB in itself or that leaves
   memory behind for the next file: fixtures built per test instead of once, module-level caches never cleared,
   structures, plugins, canvases or DOM roots not disposed, big arrays kept in closures. Fix by disposing and releasing
   (the rules: `AGENTS.md` › Tests — "a file restores the module state it changes"; a slow-by-waste test is fixed, not
   moved). A file that by its nature needs a lot (a large fixture over a sweep) moves to the medium lane with a quick
   representative, as the rules say. Proof: each file's growth before and after.
3. **Bound the run by memory**: the root `vitest.config.ts` caps its workers by the machine's memory as well as its cores
   (a worker's budget from the measurement, e.g. `min(cores − 1, floor(totalmem × 0.6 / per-worker))`), overridable by
   `--maxWorkers`; and, if the measurement shows workers growing over a run, a recycle (Vitest's own option for it, if
   its pool has one) or a per-worker heap limit that restarts a worker. Say which and why; keep the quick lane's time
   (budget 40 s; today ~28 s Struct*-scoped, 47–108 s the whole repo).
4. **A guard**: a check that fails when a worker's heap passes a bound in the quick lane (in `merge-checks.mjs`'s run or
   a `--logHeapUsage` reader), so this doesn't creep back. Proof: a deliberate leak caught, reverted.

**Where**: a worktree at `.claude/worktrees/memory`. Touches `vitest.config.ts`, `vitest.setup.ts`, test files across
packages (only their tests and fixtures; behaviour unchanged), `scripts/`, `.scaffolds/struct/execution/merge-checks.mjs`
(item 4). Not: source behaviour; the engine's sources (`packages/graphics`, `model`, `core` src outside `_test/`: a
leak found there is reported, not fixed); `test-harness/src` (being rewritten in another lane: read it, don't edit it).
This lane commits its config changes itself, in one commit of their own, listed. Headers per `AGENTS.md`. Never `git
stash`, never `git reset`, never a shell `&`. Write only in your worktree and your own temporary space. Never touch the
network.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`; the whole quick lane and the medium
lane (`--exclude '**/*particle*/**' --exclude '**/*particle*'`), twice, one `--sequence.shuffle`, with the heap guard;
`node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer --full` once at the end. One wide run at a time,
and only when `uptime` is under 6.

**Commit as you go** (`slice-8(memory): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green and the peak is bounded, or the same check failed twice after a fix, or a leak is in engine
source, or a step is refused by the permission system (report it; don't work around it).

**Report** (under 600 words): commits; the RSS and heap before and after (per worker, total, the quick and medium
lanes, the times); each file fixed and what held the memory; the config's cap and recycle and why; the guard and its
deliberate break; each check's exit code; any rule broken.
