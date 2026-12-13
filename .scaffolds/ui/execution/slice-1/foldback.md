# Fold-back: what slice-1 taught (draft, for the authors)

slice-1 built the layout: the shell's split, three bugs from `master`, edge containers, chosen views and locks, one
checked move, one close rule, undo, folds, the drag, Move to, resets and named layouts, views the person cannot remove,
and the novice pass's fixes; eleven lanes, three gates (0, 1, 2), up to three lanes at once. It was the first slice of
this scaffold, and the first to put a second agent's review before every merge.

Codes: **P** principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and
`_method/`).

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| the lanes' own tests and looks | 5 (DRAG's look: 3; FOLDS: a drift; FIXES-2: a perf regression) | 0 | 3 | |
| the reviews before each merge (LAYOUT, FOLDS, DRAG, MOVE-TO) | 26 (6, 7, 7, 6) | 0 | 0 | |
| the orchestrator at merges (export entries, a design gap) | 2 | 1 (whose moves the locks govern) | 0 | |
| the gates (1, 2) | 0 | 1 (a view the person cannot remove) | 0 | |
| the novice pass | 2 | 1 | 6 | 7 confusions |
| the measurements | 1 (the shell view +60 kB against +8 kB) | | | |

The reviews found most of the bugs, after green tests: each of the four strong lanes had six or seven. The novice pass
found what no test or review saw: stories that never wired the keymap, and words a person could not read.

## B. What this slice taught

1. **A second agent reviews every lane before its merge.** (L)
   - Proposed: no lane merges on its own report; a reviewer that did not write it reads the diff against the design,
     reproduces what it can, and its confirmed findings go back to the lane before the merge.
   - Why: 26 bugs in four lanes whose tests were green (a split taking over the rail's column; a person/app mode
     leaking across a drag; a preview left drawn; a folded column's places missing).
   - Where: `_method/loop.md`, Each step.
2. **A size budget is set from the design, not before it.** (L)
   - Proposed: a bundle budget is written at the design gate from the mock's parts (or re-set at the first drawing
     lane's merge, measured), never carried from the plan's first guess.
   - Why: the plan's +8 kB was written before the drag's compass, pictograms and preview were designed; the slice grew
     the shell view by 60 kB minified.
   - Where: `_method/plan.md`, Measurements.
3. **Lanes rebuild types once before they trust `tsc -b`.** (L)
   - Proposed: a lane runs `npx tsc -b --force` once at its start (worktrees share no build state with the checkout).
   - Why: three lanes reported `tsc -b` red on files they never touched; each was a stale incremental build.
   - Where: `_method/brief.md`, Checks.
4. **A lane that needs another's work merges that branch, rather than wait.** (L)
   - Proposed: when lane B needs lane A's unmerged parts, B merges A's branch and A merges first; the orchestrator says
     so in B's brief.
   - Why: DRAG merged `ui/folds` while FOLDS was in review, and both landed without rework.
   - Where: `_method/loop.md`, Lanes at once.
5. **The package's export entries are checked in the lane.** (C, L)
   - Proposed: a lane runs the workspace's export check (not the whole `check:workspace`, which needs a full build) and
     names the entries it needs; the orchestrator adds them at the merge.
   - Why: three merges needed export entries found only after the fact (`check:workspace`'s exports part).
   - Where: the lanes' Checks; `_method/brief.md`.
6. **A story's controls are tested as a person uses them.** (C)
   - Proposed: every story under a package's `_stories/` that shows a command's control is smoke-tested through the
     real keymap (its key runs it).
   - Why: the novice pass found undo's key dead in every docking story, while the model's tests passed.
   - Where: the package's story tests; `_method/loop.md`, the look.

## C. The earlier fold-backs' rules, checked against this work

`foundations`' fold-back was not merged (the authors: "we can skip foldback for this"); its four proposals, checked
here: playing a gate's remarks back at once held (gate 2's question 3 became a lane the same hour); a question's
recommendation in the draft held for gates 1 and 2 (no rewrite at their close); checks before a gate's package commit
held (every merge ran them); a mock's bugs to the next slice held (BUGS took all three).

## D. Not proposed

- A cap on lanes at once: three ran without a file conflict the merges could not resolve.
- A strong model for every lane: the fast lanes' reviews (MOVE-TO) found as much as the strong lanes' did; the review,
  not the model, caught them.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 names where the bugs were found; B2 the budget that missed; B3–B5 the false reds and late
   entries; B6 the dead keys.
2. **What it rests on, negated.** Reviews found bugs because the lanes were large; small lanes would not need them.
3. **The negated world.** It explains REMOVABLE and FIXES, small lanes merged after the orchestrator read the diff;
   it predicts a review finds little in a lane of one item.
4. **Both held.** B1 for every lane that adds behaviour; a lane of a few lines may be read by the orchestrator instead,
   as REMOVABLE and FIXES were; carried.

## Questions for the authors left by this close

1. B1–B6 as proposed? (Recommended: merged.)
2. The shell's size: load the drag (targets, overlay, its CSS: about 29 kB) on the first drag, and set the shell view's
   budget at what remains (about +31 kB over slice-1's start), measured by a `size` case for the shell view?
   (Recommended: yes.)

## Decided by the authors

Decided by the author, 2026-12-05: merged: "Merge all six (Recommended)"; the size: "Lazy-load the drag (Recommended)"

Applied: B1 as an amendment of `_method/loop.md`'s review (it already reviewed every lane; a short lane may be read by
the orchestrator); B4 in `_method/loop.md`, Lanes at once; B6 in `_method/loop.md`, the look; B2 in `_method/plan.md`,
Measurements; B3 and B5 in `_method/brief.md`, Checks. Slice-2's loop carries them. The size: lane LAZY-DRAG (the drag
loaded on its first use, a shell-view size case, the budget at what remains).
