# Fold-back: what foundations taught (draft, for the authors)

`foundations` built the scaffold, the sources, five drafts, eight mock lanes (four, then three second rounds and the
bands), gate 0a, gate 0b's twelve plays and decisions, and the slicing (slice-1's plan). It was the first work of this
scaffold to run the method's two-step gate (text, then mocks) and the first to answer a gate's remarks by changing the
mocks while the gate was open.

Each proposed change is one item the authors decide: "Proposed: … Why: … Where: …". Codes: **P** principles, **D** a
design, **S** a package `_spec`, **C** a check, **L** the next loop file (and `_method/`).

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Rows | Bug | Missing design | Look | Other |
|---|---|---|---|---|---|
| gate 0a (the drafts' text) | 1 | 0 | 1 | 0 | |
| the mock lanes (their reviews and looks) | 8 | 3 | 26 | 5 | |
| gate 0b's plays and questions (the authors' use) | 12 | 4 | 13 | 10 | |
| gate 0b's close | 1 | (the three bugs again, carried to slice-1) | 0 | 0 | one Provisional |

The mock lanes found the missing API (what the package could not yet express); the authors' plays found what the
drafts got wrong to use: twelve plays found half again as many missing designs as eight lanes' reviews, and twice as
many looks. Every look finding came from a hand on the mock, none from reading.

## B. What this work taught

1. **A gate's play is a loop of its own.** (L)
   - Proposed: at a mock gate, each remark of the authors is played back at once (the draft amended, the mock changed,
     its twin case added, a findings row), before the next play; the gate sheet gains a question only where the
     remark leaves a choice.
   - Why: twelve plays, each folded in the same day, found 13 missing designs and 10 looks; none waited for a second
     round of lanes.
   - Where: `_method/loop.md`, Gates; this scaffold's next loop.
2. **A question's recommendation is in the draft when it is asked.** (L, D)
   - Proposed: a gate question is asked against a draft that already says its recommendation, so "as recommended"
     closes it with no rewrite; a recommendation that differs from the draft is written into the draft with the
     question.
   - Why: gate 0b closed 65 questions in one line ("ok close this"), and about thirty recommendations still had to
     be written into the drafts at the close (listed in `gate-0b.md`).
   - Where: `_method/loop.md`, Gates; `_method/design.md`'s note on drafts.
3. **A package change made during a gate runs the checks before its commit.** (C, L)
   - Proposed: a change to the package made at a gate (not by a lane) runs the instance's checks before it is
     committed, as a lane's merge does.
   - Why: the weight, title and active-pane mark changes grew `shell-view.tsx` past its baseline (2285 against
     2263), and the file-size check failed after the commit.
   - Where: `_method/loop.md`, Checks.
4. **A mock's bugs on the main branch are the next slice's, whatever the gate.** (L)
   - Proposed: a bug a mock finds in the built package is reproduced headless, recorded in the gate sheet, and
     planned in the next slice's first stage, never fixed in the mock lane.
   - Why: three bugs on `master` (region panes not clamped, a folded group lost, a body missing after `restore`) were
     worked around in the mocks and kept visible; slice-1's BUGS lane takes them.
   - Where: `_method/loop.md`, Each step (record).

## C. The earlier fold-backs' rules, checked against this work

This is the scaffold's first close; the method's rules it ran, from the other scaffolds' fold-backs: design first
(held: no code before gate 0a but the mocks); mocks crude and deleted by the built view (held: the docking mock goes at
slice-1's MOVE-TO); the look uses the controls (held: every look row names its story and gesture); a state file under
600 words (held); the findings append-only (held).

## D. Not proposed

- A cap on a gate's questions: 65 was many, but the authors closed them in one line; the cost was the rewrite (B2),
  not the count.
- Planning every slice at the slicing: one plan at a time, each at the close before it (the method's Finalize);
  recorded as a re-plan line.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 names what the plays did; B2 removes the close's rewrite; B3 closes the one check that
   failed; B4 names how the bugs were kept.
2. **What it rests on, negated.** The plays found what they found because the mocks were already built well; a loop
   that plays back at once would stall on a mock that needs a second lane.
3. **The negated world.** It explains why MOCKS-*-2 lanes existed (three remarks were too large to play back the same
   day); it predicts a gate with only a lane's worth of change per remark.
4. **Both held.** B1 plays back what fits a day and sends the rest to a second-round lane, as gate 0b did; carried.

## Questions for the authors left by this close

1. B1–B4 as proposed? (Recommended: merged.)

## Decided by the authors

Decided by the author, 2026-12-05: not merged: "we can skip foldback for this. and continue"

Nothing applied outside this folder; B1–B4 stay here as evidence for a later fold-back.
