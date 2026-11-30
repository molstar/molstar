# Fold-back: what slice-4 taught (draft, for the author)

Slice-4 was the fix slice: the queue frozen at Gate 0 and fixed in four stages, two lanes at a time. Performance and
size (TRIM, HOVER-PERF, then HOVER-PERF-2, the engine's labels on demand, agreed mid-slice); shared patterns and Scene
(UI-FIX, SCENE-FIX, SCENE-FIX-2); Clipping and History (CLIPPING-3, HIST-LOG-2); data and order (DATA-FIX, ORDER-FIX).
Beside them the orchestrator fixed the layout check's right-to-left pass (`210ed9ea9`), which had never laid out right
to left. The first slice to run slice-3's B1–B8. The author's gate: "there are problems, but we will categorize and fix
everything as part of slice 5".

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". Where to: **P** principles, **D**
a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and `_method/`).

## A. What each gate, lane and use found, by kind

Counted from `findings.md` (the Bug cell's counts, the review's and the look's apart).

| Gate, lane or use                                                       | Bug                                         | Missing design                                                                                                          | Look                                  | Other                                                                                                                                    |
| ----------------------------------------------------------------------- | ------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------- | ------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------- |
| lane reviews (9, fresh; strong for shared patterns, Scene and the engine) | 35                                          | —                                                                                                                       | —                                     | —                                                                                                                                        |
| the lanes' own (their reports)                                          | 2 (Model Archive's dotted preset ids; the layout check's RTL pass) | 6 (the catalog at create; a cleared focus; a view-level split; a run's `invalid`; the compact row; the labels on demand) | —                                     | 3 flakes not reproduced (the export test, `pairs-filter-bins`, `webgpu-bundle-frag-depth`)                                              |
| the orchestrator's looks                                                | —                                           | —                                                                                                                       | 3 (HIST-LOG-2's step words, a refused script in no log) | —                                                                                                                                        |
| the orchestrator's merges                                               | 1 (SCENE-FIX's path checks refusing on-demand themes: the command language's scripts red) | —                                                                                                                       | —                                     | 1 intermittent layout finding (the busy card's fill in RTL, to UI-FIX)                                                                  |
| the author                                                              | —                                           | 2 (the engine's labels while focused: "Yes, in slice 4"; Model Archive's stub allowance: "Yes, raise it")               | —                                     | the gate: problems seen, all carried to slice-5                                                                                         |
| the measurements                                                        | —                                           | —                                                                                                                       | —                                     | the hover at its baseline (940 B a move); the plugin's minimal +137.3 of +147 kB; budgets raised 4 times and tightened once (below) |

The reviews found real bugs in every lane but HOVER-PERF-2, most on shared patterns (the dismissal rule, the
multi-select, the label manager, the path checks). The budgets: the start tightened 4,945,000 → 4,910,000 after TRIM,
then raised to 4,915,000; the single file 8,600,000 → 8,605,000 → 8,610,000 → 8,625,000, each raise after a trim.

## B. What this work taught

1. **A merge runs every package that imports a changed one.** (L, C)
   - Proposed: the merge's test filter is the changed packages plus every package that imports them, found from the
     workspace's import graph, not chosen by hand.
   - Why: SCENE-FIX's path checks refused valid themes; the command language's scripts went red at the merge, not in the
     lane (its filter lacked `packages/extensions/command-language`); the merge filter then took `packages/extensions`
     whole.
   - Where: the loop's checks (amends slice-2's B10 and slice-3's B6); a check script listing a change's consumers.
2. **Be mindful of code size; stop counting bytes.** (P, L, D)
   - Proposed: size is a consideration, not a gate: a lane keeps rare features off the start where that is natural and
     avoids needless weight, but never trims to fit a number; the byte budgets become loose tripwires (a few percent over
     the slice's start) that catch an accident (a large library pulled in eagerly), raised by the orchestrator at the
     merge without a round trip; size can always be compressed later. Performance and allocations stay the gates.
   - Why: the author, 2026-11-30: "we should always be able to compress later. so maybe we change the principle as a
     whole to 'be mindful of the code size' .. and we stop obsessing over bytes"; slice-4's lanes trimmed 108–300 B and
     failed builds 975–1,037 B over budgets kept within 0.1 % of the real size; four raises, each a round trip.
   - Where: the instance's Adaptations (sizes); the loop's measurements; drops slice-3's B4 stub allowance (extensions.md
     › Lazy loading: "a stub stays small", no byte count) and slice-2's B13 headroom rule; the app's and the plugin's
     budgets reset with room.
3. **A check asserts it measured what it claims.** (C)
   - Proposed: a check that varies a condition (a direction, a theme, a width) verifies the condition held on each page
     and fails otherwise.
   - Why: the layout check's "right to left" pass laid every page out left to right for two slices; its 0 findings were
     a second left-to-right pass. UI-FIX's lane found it by a screenshot; `210ed9ea9` added the guard.
   - Where: `_method/` checks' rules; the layout check (done).
4. **Strong reviews for shared patterns and the engine.** (L)
   - Proposed: a lane changing a shared `@molstar/ui` pattern, a command's shape, or the engine gets a strong review,
     whatever its own model.
   - Why: the strong reviews found Escape taken from other viewers and the host page (UI-FIX), every multi-select row's
     words and keys (CLIPPING-3), the label manager's semantics (HOVER-PERF-2); the fast ones found smaller things.
   - Where: the loop's review rule (amends slice-2's B16).
5. **The orchestrator runs a brief's commands before the lane starts.** (L)
   - Proposed: each command a brief names (a filter, a story prefix, a check) is run once by the orchestrator at the base
     and its output's shape checked before the lane is launched.
   - Why: CLIPPING-3's and HIST-LOG-2's briefs named story prefixes that matched nothing (`struct-viewer-viewer-…`); the
     orchestrator's own first run failed the same way.
   - Where: `_method/brief.md` › Checks.
6. **A flake item carries its failing seed.** (L)
   - Proposed: a flaky test enters the queue with the seed and command that failed it; without one, after a lane's
     attempts (recorded) it is closed as not reproduced and watched.
   - Why: three of ORDER-FIX's five items (the export test, `pairs-filter-bins`, `webgpu-bundle-frag-depth`) were never
     reproduced in many runs; the two with seeds were fixed at their cause.
   - Where: the loop's queue rules; `fixes.md`'s line format.
7. **The look reads every new person-facing string.** (L)
   - Proposed: a lane adding or changing words a person reads lists them in its report, and the look reads them in the
     app with real input.
   - Why: HIST-LOG-2's strong review passed "Color the query #ff0000" and "Show sticks as ball & stick"; the
     orchestrator's look with two console commands found them.
   - Where: the loop's look (amends slice-2's B4, with slice-3's B2).
8. **An engine change found mid-slice goes to the agent that found it.** (L)
   - Proposed: when a lane's finding becomes an agreed engine change, that lane's agent builds it while warm, on a new
     branch from the merged head.
   - Why: HOVER-PERF's agent bisected the hover's cost, then built HOVER-PERF-2 (the labels on demand) in one round and
     a fix round, all cases at their baseline.
   - Where: the loop's owners rule (slice-2's B1, a case of it).

## C. The earlier fold-backs' rules, checked against this work

- Slice-3 B1 a removal names its design line: held (no designed part removed; CLIPPING-2's section folded, not cut).
- Slice-3 B2 the look drives the gestures: held (SCENE-FIX's compact Fetch and select in the app; HIST-LOG-2's console);
  amended by B7 (the words).
- Slice-3 B3 a known regression blocks its path: held (HOVER-PERF first; the hover bench at each merge on its path).
- Slice-3 B4 a stub's 2 kB allowance: held, with one named raise (Model Archive 3.2 kB, the author); amended by B2.
- Slice-3 B5 a new colour checked against the screen: not exercised (no new colour).
- Slice-3 B6 guards in the merge's filter: held (`backend-neutral` narrowed and run); amended by B1.
- Slice-3 B7 an engine design asks its interactions: held (HOVER-PERF-2's consumers checked before the change).
- Slice-3 B8 commit as you go: held (every lane committed per item; no cold pickup).
- Slice-2's B1–B16 as carried in slice-4's `loop.md`: held, B4, B10 and B16 amended above.

## D. Not proposed

- A budget never raised in a fix slice: the raises bought real features (the dialog, the dismissal rule, History's Log);
  B2 makes them visible earlier instead.
- Pinning chained test scenarios as a smell to remove: ORDER-FIX's review found them genuine scenarios.
- The author's walk's format: slice-5's `feedback.md` sets it.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 and B3 close two ways a merge passed what it should not; B2 and B5 move size and command
   surprises before the review; B4 and B7 put the strong eyes where the bugs were; B6 stops chasing unreproduced flakes.
2. **What it rests on, negated.** That the misses were the loop's: the author's gate still saw problems after every
   check was green.
3. **The negated world.** More rules, the same author's finds: the problems a person sees are not the ones a script
   measures.
4. **Both held.** The rules close the measurable misses; slice-5 is the author's walk, the gate for the rest. Carried
   as a standing tension, as slice-3's: a look by script against a look by hand.

## Questions for the author left by this close

1. A run before an extension's part loads reports bad params as `failed` (code in its detail), not `invalid`: let
   `@molstar/ui`'s run report `invalid` from a coded error (a small change), or keep `failed`?

## Decided by the author
</content>
</invoke>
<invoke name="Bash">
<parameter name="command">cd /Users/davinci001/projects/molstar/molstar-v6; sed -n 1,40p .scaffolds/struct/records/slice-3/2026-11-29-slice-3.md | sed -n 16,45p; grep -n "Asked\|^## " .scaffolds/struct/execution/slice-3/state.md | head; sed -n 1,12p .scaffolds/struct/execution/slice-4/state.md
Decided by the author, 2026-11-30: merged: "merge it, the rest ok as recommended, but obviously be concise when folding
this back to the rules _method, etc".

- B1: `_method/loop.md` › merge (the merged tree runs every package importing a changed one).
- B2: the principles' Adaptations (the headroom line replaced); `loop.md` › merge (budgets are tripwires);
  `design/extensions.md` › Lazy loading (the 2 kB allowance and the 3.2 kB exception replaced by "a stub stays small").
- B3: `loop.md` › checks (a check asserts it measured what it claims).
- B4: `loop.md` › review (strong for a shared pattern).
- B5: `_method/brief.md` › Checks (the orchestrator ran each command at the base first).
- B6: `_method/fixes.md` › the line format (a flake carries its seed).
- B7: `loop.md` › look (reads every new person-facing string).
- B8: `loop.md` › owners (an engine change found mid-slice goes to its finder).
