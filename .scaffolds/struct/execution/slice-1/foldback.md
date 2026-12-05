# Fold-back: what slice-1 taught (draft, for the author)

Slice-1 built Struct\*'s headless plugin, `@molstar/struct-plugin`, over the Mol\* engine. Stage A: GROUP, ENGINE,
SIZES, CORE, SCENE, SECSTORE and a fix point. Stage B, the areas: SESS, LOOK, SEL, BEHAVIORS (design and code), HOVER,
DATA, CANVAS, ADAPTER, CMD, SEQ, VOLPART, EXTHOST, TOOLS and a fix point. Stage C: the mocks on the real plugin
(MOCKS1, MOCKS2, EXAMPLES). Two code-mock lanes ran beside them (MOCK-A, MOCK-B). Milestone: the minimal and default
plugins create, load, commit, undo, save and open headless, within every budget. The first work to run slice-0's
fold-back (B1–B6), first-class behaviors (the author's decision mid-slice), three lanes at once to the end, and a
night run through GATE 2 with the author away (decided as recommended, `gate-2.md`).

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". Where to:

| Code | Where |
|---|---|
| **P** | principles (the instance's adaptations, or the package's home) |
| **D** | a design |
| **S** | a package `_spec` |
| **C** | a check |
| **L** | the next loop file (and `_method/`) |

## A. What each gate, lane and use found, by kind

From [findings.md](findings.md), [fixes.md](fixes.md), [gaps.md](gaps.md), [gate-1.md](gate-1.md),
[gate-2.md](gate-2.md).

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| strong reviews (stage A's CORE, SCENE, SECSTORE; stage B's every area lane) | ~90, of them ~20 blocking; **the run's origin** in 7 lanes (SECSTORE, SESS, BEHAVIORS twice, DATA, SEQ, VOLPART) | ~25 small API amendments (G1-1, G2-1) | — | sizes (SEL, LOOK, SEQ, VOLPART) |
| fast reviews (SIZES, ADAPTER, TOOLS, MOCKS1, MOCKS2, FIX-B) | ~20, none blocking | — | 4 (story notes) | — |
| the orchestrator's merged-tree runs | 9 order-dependent tests (B2's shuffles), 1 wall-clock test, a leaked popover style (stage A) | — | — | 7 merges conflicted in the plugin's shared files |
| the orchestrator's looks | 1 (a MolViewSpec step drew no scene) | — | — | — |
| the mock lanes (stage C) | 1 (the command menu looping forever) | 15 mocks that run what slice-1 doesn't build (G-10) | — | — |
| EXAMPLES (compiling against the package) | — | the root's public surface (G-11) | — | — |
| the author's use | — | first-class behaviors (the author's decision) | tooltip groups, the easing (two remarks) | — |
| gates (Gate 0, GATE 1, GATE 2, the behaviors sheet) | — | — | — | 11 + 4 + 8 + 7 items, each answered in a line; GATE 2 decided overnight |
| novice pass (partial) | 3 (button links as text; settle with no frames; the stories at phone width), reproduced | 1 (does a paused clock hold settle?) | 4 | 6 confusing, for slice-2's views |
| measurements | — | — | — | the minimal bundle bound raised once (+120 → +140 kB, G-3), held after the specs split |

The strong reviews found almost every bug and all the security ones; the order flakes came from shuffled runs on the
merged tree, as slice-0's B2 predicted; the biggest design finding (behaviors) came from the author's use, and the
biggest gap (G-10, G-11) only when stage C compiled and played the mocks against the built plugin.

## B. What this work taught

1. **"Zero alloc" is a judgment, not a byte count.** (P, L)
   - Proposed: §zero-alloc-hot-loops keeps its rule (no avoidable allocation in steady-state frames and hot loops) and
     says what passes: a small constant per event, measured and stated in the package's Performance row (a coalescing
     microtask, the event object a listener asked for). What blocks a merge is avoidable per-frame or per-move work,
     work that grows with the scene or the stream, or a regression against the base. A guard budgets the measured
     constant, not 0 B, where the constant has a stated cause.
   - Why: the author (2026-11-25), after HOVER's pointer move measured 30.5 B with no listener (the microtask that
     coalesces the 3D highlight write): "obviously we need to take the "zero alloc" with a grain of salt". CANVAS's
     camera mirror, a snapshot on every drawn frame with the camera still, is the case the rule exists for (344 B → 0).
   - Where: `principles/architecture/bootstrap-patterns/hot-loop-allocations/README.md`, the package README's item 8,
     `_method/loop.md` (the merge's perf gate).
2. **A run's origin is a class: one sweep test, not a finding per lane.** (C, S, L)
   - Proposed: the plugin keeps one conformance test over every read path and every reaction (a load, a file's
     locations, an archive's entries, a behavior's state trigger, streaming, a link's commands, a replayed lazy call)
     asserting each is judged with the origin of the run that caused it, never the lane's or `host`. A lane that adds a
     read path or a reaction adds its row; the review checks the row exists (loop step 2: classify before logging).
   - Why: strong reviews found the same class seven times (SECSTORE: the lane's origin; SESS: a session's reads as
     `person`; BEHAVIORS: a state trigger as `host`, then the last trigger's; DATA: run-action past the policy; SEQ: a
     SeqViewSpec's reads; VOLPART: streaming by the lane's origin). Each was fixed; none by a test that would have caught
     the next.
   - Where: `packages/struct/plugin/src/_test/` (an `origins.test.ts`), its `_spec` (Security), the loop's step 2.
3. **The orchestrator makes each lane's worktree and installs it before the launch.** (L)
   - Proposed: a lane starts in a worktree the orchestrator created on `struct/<lane>` from the head it names, with the
     workspace installed (`pnpm install --frozen-lockfile`), not the harness's empty worktree.
   - Why: three lanes (SEQ, VOLPART, and SEQ again after its first stop) stopped before item 1 on a worktree without
     `node_modules`; one harness worktree was removed under its lane for being unchanged. From EXTHOST on, every lane
     started on a prepared worktree and none stopped.
   - Where: `_method/loop.md` (step 4).
4. **Dependencies and installs are the orchestrator's before the lane, not during it.** (L)
   - Proposed: a brief names the package dependencies its lane needs; the orchestrator adds them (manifest, references,
     lockfile, install) before the launch. A lane never edits a manifest or runs an install.
   - Why: DATA's item 4 (`@molstar/mvs`) and ADAPTER's Storybook dependencies were refused by the lanes' permission
     checks mid-lane; DATA's waited for the author's word, a night later. SEQ's (`@molstar/seqx-viewer`) was added
     before its launch and cost nothing.
   - Where: `_method/brief.md` (a Dependencies line), `_method/loop.md` (step 3).
5. **Every merge runs the scaffold's checks, not only the code's.** (L, C)
   - Proposed: the merge's checks include `no-design-citations`, `designs-in-specs`, `file-size`, `links` and
     `closed-work` on the merged tree, after `git add`; a merge script runs them all.
   - Why: design-file citations in code and specs landed with ADAPTER and VOLPART and were found three merges later,
     when EXTHOST's merge ran the check; the fix touched four files.
   - Where: `_method/loop.md` (step 5, merge); a `struct/_checks/merge.sh` or the method's equivalent.
6. **Test runs are filtered and bounded.** (L)
   - Proposed: every run, the orchestrator's and every lane's, names its folders; never an unfiltered `vitest run`.
     Suites known to be heavy in memory are excluded by name in every brief until fixed (now: the particle tests;
     Prism's while it is removed).
   - Why: a lane's unfiltered run reached 37 GB (the author's screenshot, 2026-11-25: "skip the (nested) particle tests,
     as they allocate too much memory currently"); the permission check refused stopping it from the orchestrator.
   - Where: `_method/brief.md` (Checks), the instance's Adaptations.
7. **When a merge conflicts, the lane merges the integration branch in.** (L)
   - Proposed: the orchestrator aborts a conflicting merge and sends the lane: "merge `struct-viewer` into your branch,
     resolve so both lanes are in, run the checks". The lane knows its side; the orchestrator never resolves a
     feature's code.
   - Why: seven merges conflicted in the plugin's shared files (`spec.ts`, `config.ts`, `codes.ts`, `plugin.ts`, the
     `_spec`); each lane resolved its own in one round, keeping both sides, with no regression found after.
   - Where: `_method/loop.md` (step 5, merge).
8. **A mock's swap is checked against the built API before stage C plans it.** (L, D)
   - Proposed: before stage C, a script lists each mock's commands and model reads against the built plugin's (the
     fake plugin's `FakePluginGaps` per mock); a mock that runs what the slice doesn't build is marked "stays fake"
     in the plan, and stage C's lanes swap only the rest.
   - Why: the plan expected every mock on the real plugin and the fake plugin deleted; stage C swapped 3 mocks whole and
     3 in part, and 15 stay fake, each needing commands slice-1 never planned (G-10). The lanes spent their time
     finding that out.
   - Where: `_method/loop.md` (stage C's entry), slice-2's plan (which mocks retire).
9. **The integration branch's public surface is compiled from outside before the close.** (C, L)
   - Proposed: an example compiled against the package's root only (no deep subpaths) is a check of the slice gate;
     a name a host writes that is only reachable by a deep subpath fails it.
   - Why: EXAMPLES found `Ref`, `StructBehavior`, the features and a dozen more only under `./*` subpaths, and stock
     formats, presets and `loci` missing (G-11); no lane had compiled against the root.
   - Where: `packages/struct/plugin/src/_test/` (a root-only probe file), the slicing plan's gate.
10. **One lane looks in the browser pane at a time.** (L)
    - Proposed: the loop's In progress lists who holds the pane; a lane that needs it waits; a hidden pane is read by
      text (`read_page`, `get_page_text`), screenshots only to prove a pixel.
    - Why: MOCKS1 couldn't look at its mocks (timeouts in a hidden pane shared with two other lanes); FIX-B stopped
      every process on its port, possibly the pane's.
    - Where: `_method/loop.md` (Lanes at once).

## C. The earlier fold-backs' rules, checked against this work

| Rule (slice-0) | Here | Evidence |
|---|---|---|
| B1 a lane proves its base | held; amended by B3 | every lane checked its head; one wrong hash in the orchestrator's message, corrected |
| B2 shuffled repeats for module state | held, the best finder of order bugs | 9 order-dependent tests found by shuffles (Seq\*, sequences, storybook, LOOK, CMD) |
| B3 negative probes for typed paths | held | every API lane added `@ts-expect-error` probes in `api-types.ts`; MOCK-B 12, EXAMPLES kept all |
| B4 a measurement row names its command | held | GATE 2's table, each with its command |
| B5 a check red at the base gets an owner | held | the Seq\* order tests and the region axe flake placed in `fixes.md`, fixed at the fix points |
| B6 a gate sheet ends with where each answer goes | held | GATE 1, the behaviors sheet, GATE 2 |

## D. Not proposed

- Raising the minimal bundle bound: the sizes rule already allows it (G-3); the specs' split (G-6) brought it back.
- Engine and `@molstar/ui` asks (click slop, streaming's canvas, a state retry, a run's signal, several keys per
  command): slice-2's plan, G2-2 and G2-3.
- Strong models for fix points with plugin logic: FIX-B ran strong by judgement; the loop's model rule already allows
  it.
- The overnight run's GATE 2 decided as recommended: the loop already says how (Running while the author is away).

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B2 and B9 turn repeated review findings into checks; B3, B4, B6 and B10 remove the stops and
   the one runaway of this slice; B5 and B7 make the merge's last step mechanical; B8 moves stage C's discovery into its
   plan; B1 records the author's correction.
2. **What it rests on, negated.** That the stops and repeats were the loop's, not this machine's (a harness without
   `node_modules`, a permission check, a heavy suite), and that a sweep test catches the next origin bug.
3. **The negated world.** If the harness installs worktrees, B3 is a no-op; a sweep over known paths misses a new
   kind of path (the next origin bug may be a new read path no row lists); a mock gap list written early goes stale as
   the plugin grows.
4. **Both held.** B3, B4 cost a minute each whatever the harness does; B2's sweep keeps the strong review as the
   backstop for new paths; B8's list is regenerated at stage C's entry, not written at design. Carried as a standing
   tension: the review, not a test, still finds a new class.

## Questions for the author left by this close

1. Which of B1–B10 to merge, and where.
2. GATE 2 (`gate-2.md`), decided overnight: any "except G2-n"?
3. The gaps G-1 … G-11 (`gaps.md`): any "except"? G-6 (the root entry and the default spec) and G-11 (the root's
   public surface) shape slice-2's first lane.
4. B8: retire the mocks that stay fake with slice-2's viewer, or keep them on the fake plugin as design references?

## Decided by the author

Decided by the author, 2026-11-26: merged: "ok with the foldback, but in general be concise especially with the _method rules."

Applied, one line each: B1 in the hot-loop pattern and the loop's Gates (allocation tiers); B3, B4 in `_method/loop.md`
step 4; B5, B7 in step 5 (merge); B6 in `_method/brief.md` (Checks) and the instance's Adaptations (the excluded
suites); B8, B9 in `_method/plan.md`; B10 in the loop's Lanes at once; B2 a test, in `packages/struct/TODO.md` and
slice-2's plan (PUBLIC).
