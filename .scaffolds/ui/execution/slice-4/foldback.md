# Fold-back: what slice-4 taught (draft, for the authors)

slice-4 built components: one cut-text rule, `data-*` on the buttons, `Meter`, a toolbar's caption and badge, a legend
that shows, hides, selects and opens a menu on its entries, `GroupedList` (groups, rows opened in place, sticky heads),
timeline rows, every form control named and `Segmented` narrow, a tree row's focus within its frame and a cascading
eye, `Kept` and a changed view's mark, the specs' examples in generic words, slice-3's carried items, and two rounds of
fixes; thirteen lanes (LEGEND, ROWS, LIST, PLAYBACK, FORMS, TREE, CARRIED, DOM, WORDS, FIXES, FIXES-2-STRUCT,
FIXES-2-UI and origin/master's merge), two gates (1, 2), up to three lanes at once. It was the first slice to run
slice-3's fold-back (B1–B5) and the first with a real-layout tier (`test:browser`, Chromium, by hand).

Codes: **P** principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and
`_method/`).

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| the reviews before each merge (10 lanes; CARRIED and WORDS read by the orchestrator) | 24 confirmed + 39 of their "plausible" items, found real on checking | 0 | 0 | 1 reuse (LIST's window rewritten on `listWindow` and core's `SortedArray`) |
| the orchestrator (merges, the play before each gate) | 0 | 0 | 2 (an opened row's chevron; the legend story with no tooltip layer) | 3 sizes past budget (FORMS' stage view +6.5 kB, split; DOM's shell view +2.5 kB, raised; FIXES-2-UI's +4.2 kB, a trim reverted and raised); 1 lane started Storybook |
| the authors' use | 0 | 1 (a quick representation's type switch keeps the old type's size theme: spacefill takes physical size) | 0 | 1 carried (Struct\*'s UI for origin/master's render passes) |
| the gates (1, 2) | 0 | 0 | 1 (a hidden legend entry drawn as a shown one) | 12 questions, all agreed as recommended; 3 behaviour changes in Struct\* asked (its failed-cell button red, its hosts prompt cut, its timeline positions) |
| the novice pass | 6 reproduced (the grouped list's Shift+arrows; names hiding their visible words, in three parts; a column's fold dropping the focus; a disabled control's reason; Struct\*'s inspector after a type switch undone; its Element Symbol legend, graphics' own) | 0 | 6 | the rest as designed or the app's, filed for Struct\*'s authors |
| the browser tier | 8 cases (PLAYBACK's rows past their box, failing on the parent) + 1 (TREE: a row moved out of a closing fold loses the focus in Chrome) | 0 | 0 | a row's focus +3.35 ms over a button's (budget +4) |
| the measurements | 0 | | | 1 budget whose base moved (the shell view's raises measured from 266.3 kB, not the slice's 265.7) |

The reviews found bugs in every lane that drew or keyed, again; most "plausible" items were real (slice-2's B7 held).
The novice pass found two kinds of bug that no lane's test could fail: a control named without its visible words (in
three parts built by three lanes) and a list missing a key of the grammar every list shares. The browser tier found
nine bugs jsdom could not.

## B. What this slice taught

1. **A control's name holds its visible words, checked.** (C, S)
   - Proposed: the package's axe helper (`testing/axe.ts`) runs axe's `label-content-name-mismatch` rule (outside
     axe's default tags) wherever it runs; the dom spec's naming rule cites it.
   - Why: a toolbar caption ("12 picked" named "Pick"), the speed button ("2×" named "Speed") and a `Select` named
     without its value, built by three lanes, each passed review; the novice pass found them, FIXES-2-UI fixed each by
     hand (`captionName`).
   - Where: `packages/ui/src/testing/axe.ts`; `packages/ui/src/dom/_spec` (names).
2. **A grammar every list shares is tested once, against every list.** (C, S)
   - Proposed: the selection grammar's keys and pointer rules as one shared test table, run against `Tree`,
     `VirtualList`, `OptionList` and `GroupedList`; a list lacking a row fails or names the row it opts out of.
   - Why: `GroupedList` shipped without Shift+↑↓ (the novice pass); `Tree` and `VirtualList` lack it too, and the
     grammar never said it. Each list's own tests covered what its lane remembered.
   - Where: `packages/ui/src/selection/_spec`; a test helper beside `ListSelection`; slice-5's Shift+arrows item.
3. **A size budget is never met by deferring what the first interaction needs.** (L, P)
   - Proposed: over a budget, a lane may load a rare path on first use, never a control's name, the focus's place or
     what a key does at once; when only that would fit, the budget is asked of the authors.
   - Why: FIXES-2-UI's 1.5 kB trim loaded names and a fold's focus on first use, so both arrived a tick late; the
     authors chose "Undo trim, raise budget".
   - Where: `_method/plan.md`, Measurements; the instance's principles (beside the budgets).
4. **A raised budget names its base.** (L)
   - Proposed: a budget's raise says the figure it counts from, and the table keeps the slice's start beside it.
   - Why: the shell view's +2.5 and +4.2 kB raises were each measured from 266.3 kB (after ROWS), the table's base
     265.7; the measurement read +4.8 over a +4.2 budget, the figure the authors had accepted.
   - Where: `_method/plan.md`, Measurements (slice-3's B5 widened: what a budget counts, and from where).
5. **A proof that needs layout names its browser case.** (L)
   - Proposed: a design item whose behaviour depends on real boxes (cut text, sticky heads, a row within its box, the
     focus in a frame) names its `test:browser` case in the brief, run by the orchestrator at the gate.
   - Why: the browser tier found nine bugs on green jsdom tests (PLAYBACK's eight failing on the parent; TREE's focus
     in Chrome); GATE 1 asked for its cut-text and sticky-head cases.
   - Where: `_method/brief.md`, Items; `_method/loop.md`, the gate's checks.

## C. The earlier fold-backs' rules, checked against this work

- slice-3 B1 (a removal says where the focus goes): held in the lanes' tests; the novice pass still found one (a
  column's fold), a fold not read as a removal: the shell spec's fold rule (dom § 7) by FIXES-2-UI.
- slice-3 B2 (a design API's adopter in the plan): held (Gate 0 named each: C1, C6–C8 every app's views, C10 the
  shell's frames, C2, C4, C11, C13 "none this slice", their adoption filed for Struct\*'s authors).
- slice-3 B3 (every composition site of a changed shared part): held; ROWS' `data-*` found Struct\*'s button turned red
  and asked it at GATE 1.
- slice-3 B4 (story files export stories only): held; no broken entry.
- slice-3 B5 (a budget names what it counts): held for the perf rows; the base of a size budget slipped (B4 above).
- slice-2 B1 (the shared parts played inside each app before a gate): held; two look items found before GATE 1.
- slice-2 B2 (an app keeps its behaviour): held; three changes in Struct\* asked at the gates.
- slice-2 B3, B4 (the narrowest token, the class test): held.
- slice-2 B5 (a moved perf row a finding): held; LIST's new rows recorded at their measured baselines.
- slice-2 B6 (a follow-up from the scaffold): held (FIXES-2-STRUCT, FIXES-2-UI).
- slice-2 B7 (a review's unverified items sent back): held; 39 of them real.

## D. Not proposed

- A rule against lanes starting Storybook or a dev server: placed in the loop during the slice; no lane did after.
- A longer review per lane: the reviews' misses were cross-lane (names, a shared grammar), which B1 and B2 check.
- The jsdom sheets' flattening and the package's domain words: slice-5's items, not rules.

## Self-check, on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 and B2 turn the novice pass's two cross-lane kinds into checks; B3 and B4 keep the budgets
   honest; B5 makes the tier that found nine bugs part of the gate.
2. **What it rests on, negated.** The names and the grammar were each a lane's slip.
3. **The negated world.** Refused: three lanes named controls without their words, and three lists lack the same key;
   the omission is the rule's absence, not one lane's.
4. **Both held.** B1's axe rule is experimental and may report what a person would accept (an icon with a longer
   name); the dom spec lists its exceptions. Carried as a standing tension: the novice pass remains the net for what no
   check reads.

## Questions for the authors left by this close

1. B1–B5 as proposed? (Recommended: merged.)
2. Molecular Surface's quick Size row is its wireframe's line width, idle while only its mesh draws: keep it, hide it
   while the mesh alone draws, or drop it? (Recommended: hidden while only the mesh draws; slice-5, Struct\*.)
3. `Tree` and `VirtualList` take Shift+↑↓ through `extendFrom`, as `GroupedList` does? (Recommended: yes; slice-5,
   with B2's shared table.)

## Decided by the authors

Decided by the author, 2026-12-07: merged: "Yes, as recommended"

Applied:

- B1: the instance's principles ({#name-holds-words}); the axe helper's rule and the dom spec's line are slice-5's
  first item (code, so a lane's).
- B2: the instance's principles ({#one-list-grammar}); the shared test table is slice-5's item, with `Tree` and
  `VirtualList` taking Shift+↑↓ through `extendFrom` (question 3).
- B3: `_method/loop.md`, Gates (the sizes: never met by loading late what the first interaction needs); the instance's
  principles ({#budget-not-deferral}).
- B4: `_method/plan.md`, Measurements (a raise names the figure it counts from).
- B5: `_method/brief.md`, Items (a real-layout item names its browser case); `_method/loop.md`, Gates (the orchestrator
  runs them).
- Question 2: Molecular Surface's quick Size row hidden while only its mesh draws: slice-5, Struct\*.
