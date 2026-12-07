# slice-4: components (2026-12-07)

## Asked

- Gate 0: "Yes, as recommended". GATE 1: "Yes, as recommended". GATE 2: "Go on", then "Yes, as recommended".
- On Struct\*'s quick representations: "these should update size theme too. for example, i think specefill should get
  physical size, dont you think?".
- "let's also bring in origin master after the fixes"; then "actually, there are new "render passes" on master. thits
  means we will need to update the struct* UI to support this. maybe do this as part of slice 5 instead toether with
  other tweaks?".
- On the sizes: "Yes, raise and merge" (DOM, the shell view); "Undo trim, raise budget" (FIXES-2-UI).
- "Go on" (the novice pass); "Go on" (the measurements and FINALIZE); the fold-back: "Yes, as recommended".

## Decided

- Gate 0 as recommended: the lanes and their order; each design API's adopter named or "none this slice" (C2, C4, C11,
  C13 none, their adoption filed for Struct\*'s authors); the allocation guard's exit on a moved row cut.
- GATE 1 as recommended: C2 and C4 gain the lanes' additions (the legend menu's `{ keyboard, onClose }` and close, an
  entry's `id` defaulting to its label, `listWindow`'s offsets); only acting legends bounded; a hidden entry in the
  muted ink; Struct\*'s failed-cell button red; its hosts prompt's caption whole; TREE's browser tier with a cut-text
  and a sticky-head case.
- GATE 2 as recommended: the timeline rows as built; jsdom's warning filtered, the test sheets' flattening carried; the
  package's domain words a design item for slice-5; a view folded at start built when first shown.
- A quick representation's type switch moves the size theme to the new type's default when it held the old type's
  (Struct\*'s plugin spec; `b75ad538a`).
- origin/master merged into `ui/scaffold` (`5031dda0e`); Struct\*'s UI for its render passes carried to slice-5.
- The shell view's budget raised to +2.5, then +4.2 kB (the authors); a trim that loaded names and a fold's focus on
  first use reverted.
- The fold-back's B1–B5 merged into `_method/` and the instance's principles; B1's and B2's checks are slice-5's.

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| LEGEND | a legend that acts: eye, select, menu, header; `outline`, `hatched`; its bounds; its `_spec` | `2de3f2137` | review (2 fixed, 4 plausible real) |
| ROWS | one cut-text rule; `data-*` on the buttons; `Meter`; a toolbar's caption and badge; `StepCard`'s `textSize` | `e5a006d00` | review (3 fixed, 3 plausible real) |
| LIST | `GroupedList`; `listWindow` with offsets; its `_spec` | `81ec06801` | review (4 fixed, 4 plausible real, 1 reuse); `grouped-list.quick.ts` 0 B a scroll frame |
| PLAYBACK | timeline rows: whole on hover, `format`, the no-clock line, within their box | `3d93734c2` | review (3 fixed, 3 plausible real); a heavy Chromium test, 8 cases failing on the parent |
| FORMS | every params control named; `Segmented` narrow, its `Select` loaded lazily | `e7fd30635` | reviews (4 fixed, 5 plausible real); the stage view back within budget |
| TREE | `cascadeShown`; a row's focus in one frame write; the browser tier | `fb3dd7f98` | reviews (2 fixed, 7 plausible real); `tree-focus.browser.ts` |
| CARRIED | jsdom's warning filtered by its sheet; the announcement test on fake timers | `69a427462` | the orchestrator's read |
| DOM | `Kept`, the shell's frames on it; `markChanged` | `87c75ce82` | reviews (3 fixed, 6 plausible real) |
| WORDS | the specs' examples and the status line's strings generic | `8d3803f19` | the orchestrator's read |
| FIXES | GATE 1's and GATE 2's items | `a6f718839` | review (2 plausible real) |
| Struct\*'s size theme | a type switch takes the new type's size theme | `b75ad538a` | its test; played in the viewer |
| origin/master | merged | `5031dda0e` | all checks; sizes measured on either side |
| the novice pass | 31 findings over the stories and the viewer | `642df1abb` | 6 bugs and 6 look items reproduced by the orchestrator |
| FIXES-2-STRUCT | the inspector after a type switch undone; the hosts prompt named once | `e6887c8f5` | review (3 plausible real) |
| FIXES-2-UI | the grouped list's Shift+arrows; names hold their visible words; a folded column's focus; a disabled control's reason | `dc143853b` | reviews (1 fixed, 2 plausible real) |
| the fold-back | B1–B5 | `fc54f961e` | the method's checks |

Quick lane 10 288, medium lane 1091, perf 27, type check, lint, format, styles, workspace and the method's checks green
on the merged tree. Sizes: the shell view 270.5 kB (291; 265.7 at the start), the stage view 209.7 kB (225; 207.5),
commands alone 190.0 kB (193), headless models 217.2 kB (220), both +0.1 kB from origin/master; a grouped list's
scroll frame 0 B warm; a tree row's focus +3.35 ms over a button's (budget +4); no quick test over a second.

## Learned

- The reviews found 24 bugs in lanes whose tests were green, and 39 of their "plausible" items were real: slice-2's
  B7 held.
- The novice pass found controls named without their visible words in three lanes' parts: B1 (a name holds its
  visible words, checked by axe) merged.
- A list shipped without a key of the grammar every list shares: B2 (one test table, every list) merged.
- A trim that met a budget made names and the focus arrive late: B3 (a budget never met by deferring the first
  interaction) merged.
- Two budget raises counted from a later figure than the table's: B4 (a raise names its base) merged.
- The browser tier found nine bugs behind green jsdom tests: B5 (a real-layout item names its browser case) merged.
- Fold-back: proposed (foldback.md); merged by the authors.

## Left open

- Carried to slice-5's plan: Struct\*'s UI for the render passes; Shift+arrows in `Tree` and `VirtualList`; B1's axe
  rule and B2's shared table; the test sheets flattened for jsdom; the package's domain words; Molecular Surface's
  quick Size row hidden while only its mesh draws; Struct\*'s adoption of the legend, the grouped list, the cascade and
  the mark.
- Filed in `packages/struct/TODO.md`: graphics' Element Symbol legend listing carbon grey; the novice pass's viewer
  notes. In `packages/seq/TODO.md`: the stem-menu test's flake.
- `commands alone` within 3.0 kB and `headless models` within 2.8 kB of their bounds.
- The next session picks up at slice-5's plan.

## Self-check

- Claim: B1–B5 make the loop truer to what was built. Integrated: two kinds of bug only use had found become checks;
  the budgets' wording follows what the authors decided. Standing tension: axe's name rule is experimental, and the
  novice pass remains the net for what no check reads.
