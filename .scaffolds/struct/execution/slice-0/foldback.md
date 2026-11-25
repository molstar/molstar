# Fold-back: what slice-0 taught (draft, for the author)

Struct\*'s first building work: the engine wrapped headless and measured (SPIKE, branch `struct/spike`, never merged),
`@molstar/ui`'s **now** rows (UI-NOW), the asset policy and the archive bounds in `@molstar/core` (CORE-POLICY),
`queries` in the shared principles package (QUERIES), every invented name the author's (NAMES, two rounds), GATE 1's
answers in the designs and the code mocks (GATE1-APPLY), the fix point (UI-FLAKE, FIX). Milestone: the API's shape
frozen, the budgets fixed numbers. The first work to run foundations' rules B2, B4, B5 and B7 and lanes in worktrees of
their own on one integration branch.

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". Where to:

| Code | Where |
|---|---|
| **P** | principles (the instance's adaptations, or the package's home) |
| **D** | a design |
| **S** | a package `_spec` |
| **C** | a check |
| **L** | the next loop file (and `_method/`) |

## A. What each gate, lane and use found, by kind

From [findings.md](findings.md), [measurements.md](measurements.md), [gate-1.md](gate-1.md).

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| strong reviews (UI-NOW, NAMES round 2, GATE1-APPLY) | 3 blocking (UI-NOW 2: Alt+← taken from text fields, a history run queued through the menu; NAMES 1: the typed `run` never picked) | 7 (`group` and nested runs; 4 GATE 1 questions; `detail` codes, `group`'s bound `run`) | — | 16 should-fix |
| fast reviews (QUERIES, CORE-POLICY) | — | — | — | 4 should-fix, 4 nits |
| NAMES round 1 (a review) | — | 4 design questions | — | 125 invented exports, 13 renames |
| SPIKE | 1 (an engine default left an uncalled function) | 4 non-JSON params, 6 settle counters, the bypassing reads (security.md's table), the ref ↔ id map | — | the baseline; one tension closed |
| the orchestrator's merged-tree runs | 2 (a test leaving dismiss layers; a gone layer claiming keys) | — | 1 (a story's frame too short) | 1 flake not pinned (region-view's axe, 4 of 8 runs under load) |
| the orchestrator's inline review of FIX | 1 (a gone layer dropped, not skipped) | — | — | — |
| the orchestrator's measurements | — | — | — | `@molstar/ui` +3.2 kB (≤ +4); the seq viewer's size red at the base |
| gates (Gate 0, NAMES's sheet, GATE 1) | — | — | — | 7 + 17 + 11 items, each answered in a line |
| the author's use, the novice pass | — (no view drawn) | — | — | — |

The blocking bugs came from the strong reviews; the order flakes only from the orchestrator's repeated full runs on the
merged tree, after the lane and its review passed; the missing designs from the spike and the reviews, none from use.

## B. What this work taught

1. **A lane proves its base before its first edit.** (L, C)
   - Proposed: the orchestrator's launch names the integration branch's head commit; the lane's first step resets to
     the branch and checks `git log --oneline -1` is that commit or later, and stops otherwise; at merge the
     orchestrator checks the named commit is an ancestor of the lane's branch.
   - Why: a lane's worktree is cut from the repository's default branch (`ff0e8670a`, 96 commits behind
     `struct-viewer` at this close), not from the integration branch; three lanes started there and were reset by
     hand, though every brief's first step already said `git reset --hard struct-viewer` (the method's loop, step 4).
     A stated commit is checkable; a stated step was skipped.
   - Where: `_method/loop.md` (the loop, steps 4 and 5), `_method/brief.md` (the Base line).
2. **Module-state leaks are hunted by repeated, shuffled runs before the report.** (L)
   - Proposed: a lane that touches a package's module-level state (a registry, a layer stack, a config default) runs
     that package's quick lane three times, one with `--sequence.shuffle`, before its report; the orchestrator does
     the same on the merged tree; a leaking file is fixed in that file (root `AGENTS.md`, Tests: a file restores the
     module state it changes).
   - Why: UI-NOW and its strong review passed; context-menu's `afterEach` left dismiss layers that took the next
     file's Escape (help-view, playback), seen only on the merged tree and pinned in 8 full runs (UI-FLAKE,
     `e03b20339`); the same layers claimed keys when their element was gone, in the app too (FIX, `09beec547`);
     region-view's axe failure showed in 4 of 8 runs under load and in none of ~35 after.
   - Where: `_method/loop.md` (the loop, step 5's checks), `_method/brief.md` (Checks).
3. **A typed API gets a probe that fails when its types loosen; its lane keeps a strong review.** (C, P)
   - Proposed: every typed path of the public API (an overload, a typed command table) has a negative probe in the
     code mocks (`@ts-expect-error` on a wrong call), so the type check fails when the typing is lost; a lane that
     changes the API keeps a strong review.
   - Why: NAMES round 2's code mocks compiled while the typed `run` was never picked (ui's overload first); only the
     strong review found it, and the fix is a probe (`4e4c614e9`). Strong reviews found the 3 blocking bugs, the fast
     ones none. The candidate "a blocking type bug in each of three lanes" does not hold: one was a type bug, UI-NOW's
     two were behavior, GATE1-APPLY's review found none blocking.
   - Where: the instance's Adaptations (the code-mocks line), `_method/loop.md` (A design gate).
4. **A size or time row names a command that measures it.** (L)
   - Proposed: each row of a plan's Measurements table names a runnable command; where none exists, writing it is an
     item of the plan (the orchestrator's, as a hot file) before the lane that grows the number.
   - Why: the plan's row "`@molstar/ui`'s growth, the package's built entry, gzipped" had no script (`@molstar/ui` has
     no size command); UI-NOW's brief asked for the size, and the orchestrator measured it at the gate sheet by hand, on
     the modules the lane touched as a proxy (+3.2 kB, `2d9f0e5ee`).
   - Where: `_method/plan.md` (Measurements).
5. **A check red at the base gets an owner at the next gate.** (L)
   - Proposed: a check a lane names "red at the base" goes into `fixes.md` or the fix point's brief at the next gate,
     never only into followups.
   - Why: the seq viewer's size check was red at CORE-POLICY's base (1 kB over, `90f9ef153`), named and rightly left
     by the lane, kept as a followup through GATE 1, and is still red at this close (1,592.8 kB against < 1,592.0 kB).
   - Where: `_method/loop.md` (Gates, the fix point), `_method/brief.md` (Checks).
6. **A gate sheet ends with where each answer goes.** (L)
   - Proposed: amend foundations' B4: the sheet's last section maps each item to the file or lane its answer goes to,
     so the one-line answer becomes briefs in one commit.
   - Why: GATE 1's "After the answer" turned "As recommended" into the GATE1-APPLY and FIX briefs in one commit
     (`df9c97935`), both merged within 20 minutes (`09beec547`, `6bfd20bee`).
   - Where: `_method/loop.md` (A design gate).

## C. The earlier fold-backs' rules, checked against this work

| Rule (foundations) | Here | Evidence |
|---|---|---|
| B1 patterns before view mocks | not applied | no view drawn |
| B2 code mocks compile before a design gate | held; amended by B3 | NAMES and GATE1-APPLY compiled `code/api/` and its examples; a compile missed the lost overload |
| B3 a remark on a mock becomes a rule | not applied | no mock remark; one story frame fixed in the story |
| B4 one gate sheet, answered in a line | held three times; amended by B6 | Gate 0 (one answer with words: the freeze), NAMES's sheet, GATE 1 |
| B5 the orchestrator commits by path; lanes never stage | held | eight merges, each lane on its branch in its worktree, merged by the orchestrator; no cross-lane leak |
| B6 promotion is mechanical | not applied | nothing promoted |
| B7 configurable when in doubt | held | `config.session.unsavedInputs` (G1-3); `toolbar`, `cards`, `tabs` as ordered id lists (G1-7) |

## D. Not proposed

- Timings re-run alone before a gate: already the loop's (Gates: a quiet machine); SPIKE's re-run moved startup by
  0.3 ms and kept every spread under 5 %.
- The fast/strong split: already the loop's (Lanes at once); B3 only adds the probe.
- The spike branch kept unmerged until slice-1's ENGINE lane: decided at Gate 0 (Q3), named in the record.
- The drift note's flow (review, note, gate, design, next slice's first lane): worked as written for `group`.
- The seq viewer's size: a followup with its owner (state.md), not a rule.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 and B4 turn a stated step into a checked commit and a runnable command; B2 moves the order
   flakes from the gate to the lane; B3 moves a type review finding into the compiler; B5 and B6 close two places where
   an answer or a red check had no owner.
2. **What it rests on, negated.** That the misses were the loop's, not this slice's accidents: one stale-base launcher,
   one leaking test file, one overload.
3. **The negated world.** If the launcher cuts from the integration branch, B1 is a no-op; shuffled runs may not
   reproduce a load-only flake (region-view's never did); a probe guards only the paths someone thought to probe.
4. **Both held.** B1's check is cheap whether or not the launcher changes; B2 and B3 are bounded (three runs, one
   probe a typed path) and keep the review and the merged-tree runs as the backstop. Carried as a standing tension:
   flakes under load are found by load, not by order.

## Questions for the author left by this close

1. Which of B1–B6 to merge, and where.
2. B1: can lanes be launched from the integration branch instead (a launcher setting), with the check kept as proof?
3. B2: three runs of a package's quick lane per lane that touches module state: worth the minutes?
4. B3: the probes in the code mocks only, or also in `@molstar/struct-plugin`'s own tests once slice-1 makes the
   types real?

## Decided by the author

Decided by the author, 2026-11-25: merged: "Merge all"

Applied: B1 in `_method/loop.md` (the loop, steps 4 and 5) and `_method/brief.md` (Base); B2 in `_method/loop.md` (step 5)
and `_method/brief.md` (Checks); B3 in `_method/loop.md` (A design gate) and the instance's Adaptations; B4 in
`_method/plan.md` (Measurements); B5 in `_method/loop.md` (Gates) and `_method/brief.md` (Checks); B6 in
`_method/loop.md` (A design gate).
