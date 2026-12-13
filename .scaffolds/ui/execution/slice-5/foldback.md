# Fold-back: what slice-5 taught (draft, for the authors)

slice-5 built checks, words and adoption: axe's name check in the views' tests and Struct\*'s, the selection grammar
as one table over every list (Shift+↑↓ in `Tree`, `VirtualList`, a multi `OptionList`), the test setup's flattened
sheets, Struct\*'s page canvas drawing graphics' effects again with its Canvas settings showing what it draws, its
Scene eyes as a cascade and the changed marks, and two rounds of fixes; ten lanes (NAMES, GRAMMAR, SHEETS, PASSES'
inventory, PASSES, NAMES-2, ADOPT, FIXES, FIXES-2-UI, FIXES-2-STRUCT), Gate 0, most of it run overnight without the
authors (`gaps.md`). It was the first slice to run slice-4's fold-back (B1–B5): a name check, one grammar table, no
budget met by deferral, a raise's base, a real-layout case named in a brief. The domain words' design is drafted, not
agreed; MOVES waits for it.

Codes: **P** principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and
`_method/`).

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| the reviews before each merge (8 lanes) and the re-reviews (GRAMMAR, ADOPT) | 28 confirmed + 28 of their "plausible" items, found real | 0 | 0 | 2 of the orchestrator's calls not built, found by a re-review (ADOPT: a cell box hidden by its list; an undo guard that never fired) |
| the orchestrator (merges, the look, PASSES' inventory) | 2 (Struct\*'s page canvas drawing no effects since origin/master's merge; axe blind inside the shell's root after SHEETS and NAMES merged, each green alone) | 1 (the extension effects and shader backgrounds in Struct\*: asked) | 3 (the effect order's "Dof", title case, a parent eye's status words) | |
| the authors' use | deferred (overnight) | | | |
| Gate 0 | 0 | 0 | 0 | 9 questions as recommended |
| the novice pass | 6 reproduced (a listbox's focus after Shift+click; the rail's Tab stop; the steps' filter; a bad paste's JS error; the eyes' state and names; rings cut by 3 px) | 0 | 2 | 4 asked of the authors; 7 for Struct\*'s authors |
| the measurements | 0 | | | every budget met; the app's first load +103 kB gzip (the effects back) |

The two worst bugs of the slice were found by neither a lane nor a review: a merge from the main line that silently
took an app's effects away, and two green merges that together blinded a check. Both are integration bugs.

## B. What this slice taught

1. **A check proves it can see, where it runs.** (C, P)
   - Proposed: every check helper the tests share (axe, the allocation guard, the sheets' parse) has a canary: a test
     that plants what the check must report inside the real composition it guards (the shell's root, an app's
     viewer) and fails when the check reports nothing; a change to the test environment (the setup, the sheets, a
     stub) runs the canaries.
   - Why: after SHEETS' flattened sheets, the shell root's `overflow: hidden` over jsdom's zero boxes made axe read no
     visible words inside it; NAMES' check matched 0 elements in 7 of Struct\*'s runs, green; only the probe NAMES had
     added in Struct\*'s test caught it (NAMES-2).
   - Where: the instance's principles; `_method/brief.md` (a check's item names its canary).
2. **A merge from the main line is read for composition changes and played in each app before it is recorded.** (L)
   - Proposed: the orchestrator reads the merged line's breaking entries for what an app must now compose (a registry
     entry, an option, a default that became opt-in), searches each app's composition sites, and opens each app at
     its real content before the merge's record.
   - Why: origin/master made a canvas's effects and passes opt-in (`[Breaking]` in its changelog); Struct\*'s page
     host passed none, so the viewer drew no occlusion, outline or antialiasing for a day, unseen by every check; the
     inventory found it.
   - Where: `_method/loop.md` (merging another line), the instance's AGENTS (the merge's steps).
3. **A call the orchestrator makes in a review round is named, one by one, in the re-review.** (L)
   - Proposed: decisions sent to a lane with a review's findings are listed in the re-review's prompt as behaviours to
     verify (met or not, with file:line).
   - Why: ADOPT's re-review found two of four calls not built (a particle list's cell box, the Snapshots undo guard)
     behind green checks; GRAMMAR's and PASSES' rounds held because their re-reviews read the code against the calls.
   - Where: `_method/loop.md`, Reviews.
4. **A run without the authors plans its design gates before it starts.** (L)
   - Proposed: before an unattended run, the plan's design drafts are agreed or their lanes moved after the run; the
     run's plan says which lanes the authors' absence stops.
   - Why: the words design is a public API change no design agreed; MOVES, a third of the slice's Struct\* and ui work,
     could not run overnight.
   - Where: `_method/loop.md`, Running while the author is away.

## C. The earlier fold-backs' rules, checked against this work

- slice-4 B1 (a name check): built (NAMES); blind once in Struct\*'s views (B1 above).
- slice-4 B2 (one grammar table): built (GRAMMAR); the novice pass still found the focus after a Shift+click, now a
  table row.
- slice-4 B3 (no budget met by deferral): held; no lane deferred a name or a focus.
- slice-4 B4 (a raise names its base): held; the plan's budgets name the slice's start, none raised.
- slice-4 B5 (a real-layout case in the brief): held for GRAMMAR and FIXES-2-UI (rings cut by 3 px found in Chromium);
  ADOPT's case not built (Struct\* has no browser tier; a config is a hot file).
- slice-3 B1 (a removal's focus): held (a row made anew, a focused row leaving the window).
- slice-3 B2 (an adopter named): held (ADOPT took the cascade and the mark).
- slice-3 B3 (every composition site): held at the reviews, not in the lanes' reports: FIXES-2-UI's stop reset reached
  Struct\*'s snapshots and particle views and its report did not say so; the review found it.
- slice-2 B7 (a review's unverified items sent back): held; 28 of them real.

## D. Not proposed

- A browser tier for Struct\*: one case asked this slice; weigh it when a second is.
- A longer review per lane: the misses were across lanes and lines (B1, B2), not inside one.

## Self-check, on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 and B2 turn the two integration bugs into a canary and a merge step; B3 keeps the calls a
   review round makes; B4 keeps an unattended run from stalling on a design.
2. **What it rests on, negated.** The two bugs were one-offs: a jsdom quirk and one breaking change.
3. **The negated world.** Refused: any check reading jsdom's layout is blind the same way (axe's other clipping rules,
   any box test), and the main line will keep making things opt-in (its own plan says so).
4. **Both held.** A canary costs a test per check helper; carried as a standing tension: the authors' use remains the
   net for what no check plants.

## Questions for the authors left by this close

1. B1–B4 as proposed? (Recommended: merged.)
2. The overnight decisions in `gaps.md`, and its questions (the words design; Shift+Home/End; a select's focus on
   open; the key-caption exception; a partly hidden parent's eye; an eye's name and `aria-pressed`; the extension
   effects and shader backgrounds; the inspector header's eye).

## Decided by the authors

Decided by the author, 2026-12-07: merged: "ok with the foldback"

Applied:

- B1: the instance's principles ({#check-sees}); `_method/brief.md`, Items (a check's item names its canary). The
  canaries themselves are code: the next slice's item.
- B2: `_method/loop.md`, Merging another line; the instance's AGENTS (How work happens here, 6).
- B3: `_method/loop.md`, Each step (the fix round: the calls listed in the re-review).
- B4: `_method/loop.md`, Running while the author is away.
