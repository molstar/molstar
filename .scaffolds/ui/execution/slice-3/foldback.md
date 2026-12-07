# Fold-back: what slice-3 taught (draft, for the authors)

slice-3 built menus, selection and keys: `ListSelection` and `PickPath`, key contexts and the Escape ladder, the shared
field chords, context menus by kind, the selection bar, find in the command menu, the breadcrumb, a list's selection
in `Tree`, `VirtualList` and `OptionList`, slice-2's carried items, Struct\*'s viewer on them, and three rounds of fixes;
fourteen lanes (SELECTION, KEYS, MENUS, BAR, LISTS, MOCK, CARRIED, STRUCT, FIXES-STRUCT, FIXES-UI, FIXES-STRUCT-2,
FIXES-2-UI, FIXES-2-STRUCT, FIXES-2-ESCAPE), three gates (0, 1, 2), up to three lanes at once. It was the first slice to
run slice-2's fold-back (B1–B7): the shared parts played inside Struct\*'s viewer before GATE 2, an app's behaviour
recorded before a move, the narrowest token, the class test, a moved perf row a finding, follow-ups from the scaffold,
a review's unverified items sent back.

Codes: **P** principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and
`_method/`).

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| the reviews before each merge (12 lanes; MOCK and FIXES-2-ESCAPE read by the orchestrator) | 28 confirmed + 43 of their "plausible" items, found real on checking | 0 | 0 | |
| the orchestrator (merges, the play before GATE 2) | 2 lanes' behaviour changes in Struct\* (STRUCT's bar, field chords and menus' focus, reverted and asked; FIXES-2-UI's field Escape reaching Struct\*'s search, asked) | 0 | 5 (a notice over the scale bar, lit and selected fills too close, a tree scrolling on a press, find's hint, a menu's theme) | 3 brief gaps (`size` in KEYS', `styles:check` in FIXES-UI's, a scratchpad shared by two lanes) |
| the authors' use | 1 (Color…, Show as… and Focus on one residue with a range selected: Struct\* never took the selection's menu) | 2 (Focus with a selection; a ✕ on a notice with an action) | 1 (the notice over the scale bar) | |
| the gates (0, 1, 2) | 0 | 0 | 0 | 3 decisions asked after them (the bar's yield order, the field Escape in Struct\*, the stage keeping an overlay clear) |
| the novice pass | 9 reproduced (the focus dropped to the page after a ✕, a breadcrumb step and a snapshot's Remove; four broken story entries; a field's Escape; a duplicate snapshot name) | 1 (the bar cutting its count) | 0 | 1 not reproduced; 2 already fixed; 8 as designed or the app's; 4 followups for Struct\*'s authors |
| the measurements | 0 | | | 1 budget worded so it could not be met (a selection's extend, "0 B a row", where the ids array is the call's argument) |

The reviews found bugs in every lane that drew or keyed, and most "plausible" items were real (B7 held). The novice
pass found one kind of bug six times, in parts built by four lanes: a control that removes itself, or the element that
holds the focus, leaves the focus on the page.

## B. What this slice taught

1. **A part that removes the focused element says where the focus goes, and its test reads `activeElement`.** (P, S, C)
   - Proposed: a dom-spec rule beside `keepFocus` (dom § 7): a part whose action removes the focused element (a ✕, a
     Dismiss, a Remove, a step pressed, a find mode left) gives the focus to a named place (the app's `returnFocus`,
     the next control, the list), never the page; every such action's test asserts `document.activeElement` after a
     keyboard press.
   - Why: the selection bar's ✕, the status line's ✕, both Restore notices, a snapshot's Remove and a breadcrumb step
     each dropped the focus to `body` (found by the reviews, the novice pass and the authors' Escape), each fixed on
     its own across five lanes.
   - Where: `packages/ui/src/dom/_spec` § 7, `_method/brief.md` (Items: a removal's focus), the instance's principles.
2. **A design API offered to apps has an adopter in the plan, or the plan says none.** (L, D)
   - Proposed: Gate 0's plan lists, for each design API an app could take (`inSelection`, `returnFocus`, a stage's
     overlay box), the app that takes it in this slice and its test, or "none this slice".
   - Why: M1's selection menu (`inSelection`) was built in the package and never wired in Struct\*'s canvas menus;
     the authors found Color… acting on one residue. The brief named no adopter, and no test could fail.
   - Where: `_method/plan.md`, Gate 0's questions; `_method/brief.md`, Items.
3. **A change to a shared part lists every app that composes it, and an app's tests pin behaviour on the real parts.**
   (L, C)
   - Proposed: a lane changing a shared part's behaviour names every composition site in its report (a search, not a
     memory) and what changes there; an app's test of a shared part's behaviour uses the real part, not a stand-in
     element with its attributes.
   - Why: FIXES-2-UI's field Escape changed Struct\*'s search (one Escape had also ended the tool) while Struct\*'s
     test, on a raw `<input data-msui-escape>`, stayed green; FIXES-2-UI's brief said "a stage passes its canvas box"
     and no stage did (the review found it).
   - Where: `_method/brief.md`, Report and Items; the instance's principles (B2 of slice-2 widened from moves to
     changes).
4. **A story file exports only stories, checked.** (C)
   - Proposed: kept as built: a quick source read and a medium import of every story file in `@molstar/ui` and
     Struct\*'s storybook, failing on an export that is not the meta or a story.
   - Why: four story files exported their bench, each drawn in Storybook as a broken story ("created outside a render
     scope"); no test or review saw it, the novice pass did by opening them.
   - Where: built (`packages/ui/src/_test/stories.test.ts`, Struct\*'s storybook test); the method's note that a
     check found by use is a check.
5. **A budget names what it counts.** (L)
   - Proposed: a performance budget in a plan says what it includes (a call's arguments, a result the caller keeps),
     so it can be met by the API the design agreed.
   - Why: a selection's extend was budgeted "0 B a row", and the ids array the port receives is 8 B a row by its
     signature; the budget was re-worded at FINALIZE.
   - Where: `_method/plan.md`, Measurements.

## C. The earlier fold-backs' rules, checked against this work

- B1 (play the shared parts inside each app before the gate): held; the play found five look items before GATE 2,
  and the authors' use still found a bug and two missing designs (B2 above).
- B2 (an app keeps its behaviour, recorded before a move): held at the review (STRUCT's three changes reverted and
  asked); a change made later, in a shared part, reached an app unrecorded (B3 above).
- B3 (the narrowest token): held (`--msui-control-lit` for the lit step only).
- B4 (the class test): held; no class used and undefined this slice.
- B5 (a moved perf row a finding): held; every lane named its rows, none moved past its baseline.
- B6 (a follow-up from the scaffold): held (FIXES-STRUCT-2, FIXES-2-ESCAPE).
- B7 (a review's unverified items sent back): held; 43 of them real.

## D. Not proposed

- A longer review per lane: the reviews found bugs in every drawing lane; the gaps above were across lanes, not in
  one.
- A rule that the novice pass opens every story entry: B4's check covers the broken entries it found.

## Self-check, on the claim "these proposals make the loop truer to what was built"

- Negated: the focus bugs were each a lane's slip — refused: six parts across four lanes, the same omission, and no
  rule asked for the reading.
- Inverse: proposals that would have cost more than they caught — B2 is a line per API in a plan; B3's composition
  search is one command; B4 is built.

## Questions for the authors left by this close

1. B1–B5 as proposed? (Recommended: merged.)

## Decided by the authors

Decided by the author, 2026-12-06: merged: "Merge all five" (B1–B5).

Applied:

- B1: `packages/ui/src/dom/_spec/README.md` § 7 ("A removal says where the focus goes"); `_method/brief.md`, Items;
  the instance's principles ({#focus-after-removal}).
- B2: `_method/plan.md`, Gate 0 (each design API's adopter, or none); `_method/brief.md`, Items.
- B3: `_method/brief.md`, Items and Report (every composition site of a changed shared part; an app's test on the real
  part); the instance's principles ({#app-behaviour-kept}, slice-2's B2 widened from moves to changes).
- B4: built in FIXES-2 (`packages/ui/src/_test/stories.test.ts`, Struct\*'s storybook test): kept as is.
- B5: `_method/plan.md`, Measurements (a budget names what it counts).

