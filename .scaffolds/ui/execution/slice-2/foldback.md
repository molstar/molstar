# Fold-back: what slice-2 taught (draft, for the authors)

slice-2 built the main area and the stage: `over` and the free rectangle, the keeper and its kin, placements, the
toolbar line, the slots and corner stacks, bands at every edge (the region's `top` home gone), Struct\*'s viewer on the
shared parts, slice-1's carried items, and two rounds of fixes; ten lanes (MAIN, KEEPER, PLACEMENTS, CHROME, BANDS,
CARRIED, STRUCT and its keeper follow-up, FIXES, FIXES-2), three gates (0, 1, 2), up to three lanes at once. It was the
first slice to run slice-1's fold-back (B1–B6): a second agent's review before every merge, budgets from the design,
`tsc -b --force` at a lane's start, the export check in the lane, story controls through the real keymap.

Codes: **P** principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and
`_method/`).

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| the reviews before each merge (9 lanes) | 39 confirmed (KEEPER 4, MAIN 5, PLACEMENTS 5, CHROME 6, BANDS 5, CARRIED 4, STRUCT 4, FIXES 2, FIXES-2 2) + 18 of their "plausible" items, found real on checking | 0 | 0 | |
| the orchestrator (merges, the play at GATE 2) | 1 (a silent refusal) + a lane's gap (`keepLayout` had no timers) | 0 | 0 | 3 rule differences (Struct\*'s order rules) |
| the authors' use at GATE 2 | 0 | 1 (a band over or pushing, per app) | 6 (a band's end too verbose; its menu repeating Fold; its folded button's ring cut; not aligned with the content; strong labels too light; descriptions at full ink) | |
| the gates (1, 2) | 0 | 0 | 0 | |
| the novice pass | 5 (all real) | 0 | 3 | 8 not reproduced or as designed |
| the measurements | 1 (a layout write +296 B, seen only at the close) | | | |

The reviews still find four to six bugs in every behaviour lane whose tests are green, and their "plausible" items
were real in most cases when the lane checked them. The authors' use found what neither tests, reviews nor the novice
pass saw: the look of a shared part inside the app that composes it.

## B. What this slice taught

1. **A shared part is played inside each app that composes it before its gate.** (L)
   - Proposed: GATE 2's play (the orchestrator's, before the sheet goes to the authors) opens each app that composes
     the parts built (Struct\*'s viewer here) at its real content, light and dark, and checks the parts' chrome against
     the app's own (alignment, size, ink), not only the package's stories.
   - Why: the authors found six look items in Struct\*'s sequence band and Home card within minutes (a verbose band
     end, a cut ring, an unaligned fold, `over` hiding the camera's framing, light strong labels, unmuted
     descriptions); the orchestrator's play had covered the stories only.
   - Where: `_method/loop.md`, the look and the gates.
2. **An app moved onto a shared part keeps its behaviour, measured before the move.** (L, D)
   - Proposed: a brief that moves an app onto a shared part says "as it behaves now" for every mode the part offers,
     and the lane records the app's before (a band pushing or over, a size, a corner) in a test before it switches;
     a plan never picks the app's mode by itself.
   - Why: Gate 0's plan wrote Struct\*'s sequence band as `over`; it had pushed the canvas, and `over` let a
     structure's default zoom go behind it (the authors: "before it took normal space ... in this case it should be
     taking space").
   - Where: `_method/brief.md`, Items; `_method/plan.md`, Gate 0's questions.
3. **A look correction changes the narrowest token, and its other uses are checked.** (P, L)
   - Proposed: a correction the authors name for some elements ("the panel and tab headings") gets a token for those
     elements, or changes the shared one only after every use is listed in the lane's report and the authors agree.
   - Why: slice-1's weight 600 → 500 was asked for titles and tabs and changed every strong label; the authors found
     the sections' headers and the actions too light a slice later.
   - Where: the instance's principles (look), `_method/brief.md`, How.
4. **A class used and never defined fails a check.** (C)
   - Proposed: a check lists the `msui-*` classes used in code and stories that no stylesheet of `@molstar/ui`
     defines, and fails on any.
   - Why: `.msui-muted` was used by ten callers and defined nowhere, so every description and note drew at full ink.
   - Where: `scripts/workspace/` or the instance's `_checks/`.
5. **A moved perf row is a lane's finding, not the close's.** (C, L)
   - Proposed: `test:perf` fails (or the lane's report must name) a row that moved past its baseline; the lane re-sets
     a baseline only with the reason in its report.
   - Why: a splitter frame's layout write grew 296 B across two lanes (BANDS +64 B, FIXES' crowded rule +232 B); the
     run said "moved" with exit 0, and it was seen only at the measurements.
   - Where: `test-harness/` (the allocation guard's exit) or `_method/brief.md`, Checks and Report.
6. **A lane's follow-up starts from the scaffold, never by merging into the lane.** (L)
   - Proposed: B4 ("a lane merges the branch it needs") is for a branch the lane needs at its start; a change the
     orchestrator makes during a lane reaches it by the lane's merge first and a follow-up branch from the scaffold.
   - Why: STRUCT needed `keepLayout`'s timers, added on the scaffold mid-lane; the merge into its branch was refused by
     the permission system, and the keeper move ran as a follow-up branch after STRUCT's merge, cleanly.
   - Where: `_method/loop.md`, Lanes at once.
7. **A reviewer's "plausible" items go back to the lane as "check and fix if real".** (L)
   - Proposed: the review's unverified items are sent with the confirmed ones, for the lane to verify with a test and
     fix if real.
   - Why: 18 of them were real (a refused move ending `over`, a card drawn twice, two writers of a band's height, a
     tall tooltip off the screen, ...).
   - Where: `_method/loop.md`, Each step (the review).

## C. The earlier fold-backs' rules, checked against this work

- B1 (review every lane): held; 39 bugs found before merges. Kept, and B7 above extends it.
- B2 (budgets from the design): held; the shell view's bound re-set at PLACEMENTS' merge (264 kB) and the stage view's
  at CHROME's (225 kB), both met at the close (260.9, 205.2).
- B3 (`tsc -b --force` once): held; no false red from a stale build this slice.
- B4 (a lane merges what it needs): one refusal by the permission system mid-lane (B6 above).
- B5 (the export check in the lane): held for public modules; the orchestrator still added null entries for internal
  ones at three merges (CHROME, BANDS, MAIN).
- B6 (story controls through the real keymap): the novice pass still found one story whose hint promised a key it did
  not bind (the toolbar line's Escape).

## D. Not proposed

- A rule that bands default to `push`: which mode reads with the content is the app's, per band (D10 keeps both).
- Lowering `MinGroupSize` for crowded widths: the crowded rule folds a column instead (GATE 2).

## Self-check, on the claim "these proposals make the loop truer to what was built"

- Negated: the authors' look items were taste, not a missing step — refused: four of six were measurable (a cut ring,
  an offset, a mode that hid the framing, an undefined class) and an in-app play finds them.
- Inverse: proposals that would have cost more than they caught — B4 (the class check) and B5 (perf exit) are
  mechanical; B1 adds one play per gate.

## Questions for the authors left by this close

1. B1–B7 as proposed? (Recommended: merged.)

## Decided by the authors

Decided by the author, 2026-12-06: merged: "Merge all seven" (B1–B7).

Applied:

- B1: `_method/loop.md`, Gates: the shared parts played inside each app that composes them, before the sheet.
- B2: `_method/brief.md`, Items (the app's before recorded in a test, its mode the author's word);
  `_method/plan.md`, Gate 0 (a plan states an app's behaviour as it is).
- B3: `_method/brief.md`, How (the narrowest token); the instance's principles, "A look correction is as narrow as it
  was asked".
- B4: `packages/ui/src/styles/_test/classes.test.ts` (quick lane; the styles spec §9 rule). Its first run found
  `msui-list` named in six of the package's files and defined nowhere, and a test's selector for a class long gone;
  both removed. Struct\*'s views and one extension name `msui-list` too (48 places): carried to slice-3.
- B5: `_method/brief.md`, Report (a moved row is a finding at exit 0; a re-set baseline only with its cause). The
  allocation guard's exit is unchanged: carried to slice-3 as a check to weigh.
- B6: `_method/loop.md`, Lanes at once (a follow-up branch from the scaffold, never a merge into the lane).
- B7: `_method/loop.md`, Each step (the review's unverified items go back as "check and fix if real").
