# Fold-back: what seventh-slice taught (draft, for the author)

The slice built what a host that is not a structure viewer needed: LINK (`linkHost<T>`, the structure link one caller
of it) and FOLD (`section.folded`, a section folded to one 24 px line, the language at `0.12.0`). BESIDE (a small ring
laid in the band of the section following its window) was built, merged, and cut at GATE 2: the author meant two
independent views the application composes and links. FIXES moved `under` onto core's `isUnder`, gave a ring with no
window no rim room and `genome()` its `height` and `labels`. It was the first slice run with no mocks (the author's
word at Gate 0) and with its lanes run as subagents of one session.

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …".

| Code | Where |
|---|---|
| **P** | principles (the instance's adaptations, or the package's home) |
| **D** | a design |
| **S** | a package `_spec` |
| **C** | a check |
| **L** | the next loop file (and `_method/`) |

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| GATE 1 (the drafts into the designs) | 0 | 1 (a field's name clashed with the language's) | 0 | |
| LINK (the orchestrator's review and look) | 0 | 0 | 0 | one expectation moved (Struct*'s entry list) |
| FOLD (review, look) | 0 | 1 (`rows.line`'s home) | 0 | sizes past the deltas |
| BESIDE (look, fix round) | 3 | 0 | 2 | sizes past the deltas |
| GATE 2 (the author) | 0 | 1 (BESIDE's need misread: cut) | 0 | |
| FIXES (the small ring's test) | 2 | 0 | 0 | |
| Novice pass (the orchestrator) | 0 | 1 (an open section among folded lines has no name) | 2 | one false finding (a hidden pane) |
| Measurements | 0 | 0 | 0 | every target met; the link's hover not grown |

The costliest finding was not a bug: a lane built, reviewed and fixed a design the author never meant (BESIDE). Every
bug the looks found was in drawing (a clipped ring, a rim reserved for nothing), none in the models.

## B. What this work taught

1. **A draft that couples two views asks first whether the application composes them.** (L, D)
   - Proposed: a draft whose decision ties one view to another (a navigator, a follower, a placement in another's
     band) states, before its decision, why the two are not two views the application lays out and links by address,
     and Gate 0 asks that question in words; Seq*'s default is composition at the application.
   - Why: BESIDE (`829febadc`, `46fe65dd5`, reverted `f6e08ce05`, `27e7ec481`); the author: "the whole seq* thing is
     composable anyway and everything has address, etc.. so app-level syncing was the default".
   - Where: `_method/plan.md` (Gate 0's questions), `_method/design.md` (Rejected alternatives: the composed form
     always weighed), Seq*'s manifest Adaptations.
2. **A look is evidence only in a visible pane, checked each time.** (L)
   - Proposed: before every look the orchestrator reads the pane's state (`tabs_context`) and shows it; the findings
     row says "visible" for each look.
   - Why: the rule stood (loop, Each step 5), and a finding was still logged from a hidden pane (the legend's late
     row, closed as not a bug after a visible look).
   - Where: the next loop, Each step 5 (look).
3. **A draft's new fields are checked against the language before Gate 0.** (L, C)
   - Proposed: a draft naming a new param lists the node's existing params beside it; Gate 0's names question shows
     the check.
   - Why: `section.collapsed` already named the intron pieces; the clash surfaced at the brief, renamed
     `section.folded` (plan, Re-plan).
   - Where: `_method/plan.md` (Gate 0, Names).
4. **A new placement is tested on what it draws, not only its boxes.** (L, S)
   - Proposed: a lane that places something (a ring, a line, a band) tests that every primitive it draws lies in its
     box, on the canvas's draw list and the SVG both.
   - Why: BESIDE's box tests passed while the ring drew half outside its band, seen only at the look; the fix round's
     test failed on the parent.
   - Where: the next loop, the review's checklist ("what is drawn against the data").
5. **A slice's size deltas are estimates; the targets are the gate.** (L)
   - Proposed: the plan's size rows give the target as the bound and each lane's expected delta as an estimate,
     asked before code when larger; a delta past it is reported, not a stop.
   - Why: FOLD and BESIDE each passed the plan's deltas while every target held; the author accepted them at GATE 2
     ("as recommended").
   - Where: `_method/plan.md` (Measurements).

## C. The earlier fold-backs' rules, checked against this work

- Items landed, not reported (each item's proof): held; every lane's items ticked by test name in `findings.md`.
- A gesture through the story's composition with the browser's event order: held (FOLD's and BESIDE's jsdom tests).
- The look in a visible pane: broken once (B2).
- One fix round: held (BESIDE).
- A drag's rule, the mocks: not exercised (no mocks by the author's word).

## D. Not proposed

- The open section's name among folded lines: a design question, below.
- The header cursor's section name: a fix item carried to the next plan.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 would have asked BESIDE's question at Gate 0; B2 removes the false finding; B3 catches the
   clash earlier; B4 the clipped ring before the look; B5 records what the author did.
2. **What it rests on, negated.** The author would have answered "as recommended" to B1's question too, as to all
   seven.
3. **The negated world.** Then B1 adds a question nobody reads; the misread survives Gate 0 as it did.
4. **Both held.** B1 asks in words, not as a yes or no: the draft states why the views are not composed, which is the
   sentence BESIDE's draft would not have been able to write. Carried as a standing tension: a gate answered in bulk.

## Questions for the author left by this close

1. **An open section among folded lines**: draw its header line (▾ and its name, the chevron folding it) when a reader
   can fold it (a view with a folded section, or its own `folded` set)? Recommended: yes, a FOLD follow-up.
2. **B1–B5**: apply all five? Recommended: yes.

## Decided by the author
