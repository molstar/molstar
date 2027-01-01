# Mol\* test harness: the specification

`@molstar/test-harness` (`test-harness/src/`): the guards the packages' opt-in tiers share (AGENTS.md, Tests: "Not
lanes") and the wall-clock split of the lanes. This spec is the rules the code relies on and why; code comments cite its
sections (`_spec §3`). The reasons were measured on Node 26 (Apple silicon) under the tiers' own configs; a rule whose
measurement moves on a new Node is measured again before it changes.

| File                        | What                                                                          |
| --------------------------- | ----------------------------------------------------------------------------- |
| `gc-account.ts`, `alloc.ts` | allocation read from the collector's accounts; `measureBytesPerStep` (§1, §2) |
| `quick.ts`                  | `quickCase`, the controls and their size (§3)                                 |
| `vitest.mjs`                | the tiers' config parts and Node flags (§4)                                   |
| `perf-reporter.mjs`         | the quick tier's table and baseline (§4)                                      |
| `scaling.ts`                | the scaling tier (§5)                                                         |
| `timing.ts`                 | wall-clock bounds over the lanes (§6)                                         |
| `heap.ts`                   | the heap tier: growth guards, `leak`, `controlCaught` (§7)                    |
| `webgpu.ts`                 | Dawn's Node.js bindings, one instance a process (§9)                          |

## 1. Reading allocation

- **Bytes come from `GCProfiler`'s before/after heap of every collection in a window**, plus the window's ends: exact
  with any number of collections, so a window needs no collection-free run. Why: an 88-byte object a step reads 88.00
  (±0.03) a step this way.
- **Not `getHeapStatistics().total_allocated_bytes`**: for the same 88-byte step it read 150–660 bytes a step, varying
  window to window (it counts allocation buffers handed out, not objects).
- **Code is counted apart** (spaces named `code`, `trusted`, `read_only`, `shared`) and taken off: compiling is not the
  step's allocation. A window whose code grows by more than 512 bytes compiled and does not end a warm-up. Why: without
  the tier-up flags (§4) a quiet step read 216 bytes a step in a window where 216 KB of code was freed.
- **No full collection before a window.** Why: a `gc()` first adds a steady 0.13 bytes a step (a quiet step reads 0.13,
  not 0), and the account above makes it unneeded.

## 2. The window's own cost

- **Measured once a process, on empty windows: the median of the last 101 of 300**, taken off every window. Why: the
  first empty windows read 11–18 KB, the next few 1.3–1.7 KB, then a steady 848 bytes; with background threads one late
  window read 112 KB, which the median ignores.

## 3. Controls

- **Every quick case runs a control**: its step plus a known leak, which must read at least three quarters of the leak
  above the case. A case that cannot have one says why (`control: false, why`). Why: a measurement blind to allocation
  passes every baseline.
- **The leak replaces one object of eight small integers** (`leak`, 88 bytes: `LEAK_BYTES`), never grows a list. Why: a
  growing list read 88–141 bytes a step (its backing store regrows), replacing read 88.0 (±0.02).
- **The guard has a canary in a package's tier** (`@molstar/ui`'s `testing/_test/alloc-canary.quick.ts`, run by
  `pnpm -C packages/ui/core test:perf`): a frame allocating on purpose, measured as a case whose baseline row is 0 (read
  from the file, the update flag off), is failed by `quickCase`; the same frame allocating nothing passes. Why: a blind
  reading, a baseline not read or a comparison turned around passes every case.
- **The control is warmed by count, from a cold start** (`warmSteps = maxWarmSteps = max(steps, 40)`): its step is
  already warm from the case.
- **A scaled leak for a noisy or large step**: above `SPREAD_ABOVE` (32 bytes) of spread between windows or
  `SCALED_ABOVE` (1 KB) a step, the leak is the largest of `SCALED_MIN` (4 KB), `SCALED_SHARE` (3 %) of the step and
  eight spreads. Why: steps of 256 bytes to 20 KB spread 0.1–25 bytes under the tier's flags, so 88 bytes stands above
  their noise and 32 bytes of spread marks one that is not; a 135 KB step spread 0.2–0.9 %, and the 3 % leak stays above
  it by over three times. Fixed numbers, not fitted: a step past them gets the control it can show.

## 4. The quick tier's config

- **Flags**: `--expose-gc`, `--max-semi-space-size=1`, `--single-threaded`, `--invocation-count-for-turbofan=300`,
  `--minimum-invocations-after-ic-update=50` (`PERF_FLAGS`, space-separated, replaces them). Why: with them a control's
  first window read its 88 bytes; without the tier-up flags it read 445, and with background threads 283 (a window that
  compiled or that another thread allocated in), and background threads also put a 155-byte spread on a 256-byte step.
- **Forks**, one per file; a module cache per process (`fsModuleCachePath`) so two runs side by side do not share one.
- **The baseline** is `<src>/_test/perf-baseline.json`: a case fails over its baseline plus the threshold (4 bytes,
  `PERF_THRESHOLD`) or plus a tenth of a larger baseline. `--update` (`-u`, `PERF_UPDATE=1`) writes it, one decimal,
  controls never. The reporter lists a move of a byte or of 2 % of a larger baseline.

## 5. The scaling tier

- **A case runs at n and at `factor` n** (4), after a warm run of each: time is the fastest run, allocation the median.
  Linear passes when both ratios are under twice the factor; `quadraticControl` must fail it. Why: noise only adds time,
  and a quadratic case reads near `factor`² (the control at n = 2000 read ×11 in time, ×17 in allocation).
- **An asynchronous case reads allocation only on request** (`alloc`): what other tasks allocate meanwhile counts too.

## 6. Wall-clock bounds

- **`itWithin` registers a test twice**: quick with no clock read, heavy (`heavy` tag) with its bounds, retried to
  `BoundedTries` (3) runs, setup and all. Why: the PR checks need no clock; a burst on a busy machine fails one run, not
  three.

## 7. The heap tier

- **A measured run sees no collection**: `GUARD_FLAGS` fix a 64 MB young generation, and a run that collected is run
  again and refused the second time (the refusal names "GC(s) ran during the measured run"). Why: a collection inside
  the run hides what it kept.
- **A guard runs its control** (`leaking`) and checks it with `controlCaught`: growth at `LIMIT` (1 MB) or past it, a
  scaling over `SCALED_LIMIT` (64 KB), or a refusal counts as seen; any other failure is the guard's own and is
  rethrown.

## 8. Waiting

- **`until(condition, { timeout })`** (`@molstar/test-harness/wait`) is the one wait on a condition: it retries while
  the condition returns `false` or throws (so an `expect` in it is the condition), polling on node's `setImmediate`
  against node's clock. Why: a test never sleeps a fixed time or counts turns (a count outgrows a busy machine); the
  budget (`WaitBudgetMs`, 10 s) is a tripwire, not a time the test expects, and fake timers neither hold the poll nor
  move the budget.
- **`vi.waitFor` and `vi.waitUntil` have the same budget** where a test gives no time (`vitest.waits.ts`, a setup file
  of every project): their own is a second, which a viewer's first rows outlast on a busy machine. Use them where fake
  timers must move with the wait. A time is given only where the test is about it.
- **Work a test needs still running is held by the test**, never assumed to be: a compile (`holdPipelines`,
  `@molstar/engine-headless`'s `_test/webgpu-plugin.ts`), a load behind a promise of the test's own. Why: on a fast
  machine, or a warm cache, it is done before the assertion.
- **A wait that ran out fails**, naming what it waited for; it never goes on without it. Why: 64 picks each given up
  silently after 5 s ran into the test's own timeout, and its plugin left alive failed the seven tests after it.
- A negative ("never happens") has no condition: await something positive that comes after it (the work settled), then
  assert.

## 9. WebGPU

- **`keepWebGPUInstances(module)`** (`@molstar/test-harness/webgpu`) wraps the `webgpu` module for every test that uses
  it: `create` gives one instance per list of options, held to the end of the process. Why: Dawn frees an instance once
  what `create` gave is collected, though a device of it may still have work pending (a device destroyed under its
  probes' reads); the process then crashes or hangs, whichever test is running at that collection.
- **Its adapter is the high-performance one**, unless a request names a preference. Why: over a remote desktop Windows'
  default is its software renderer, though the GPU is there: kernels compile for minutes and the tests time out.
