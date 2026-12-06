# Checklist: slice-4

<!-- Stage 0: the plan -->
- [x] GATE 0: the plan agreed, its nine questions answered (agreed 2026-12-06 as recommended, the authors: "Yes, as recommended")

<!-- Stage 1: the new APIs and the rows -->
- [x] **ROWS** (`briefs/rows.md`, strong) C1 cut text in the rows, the toolbar, the selection bar; C7 `data-*`; C12 `Meter`, a toolbar's caption and badge, `StepCard`'s `textSize` (`e5a006d00`)
- [x] **LEGEND** (`briefs/legend.md`, strong) C2 a legend that acts; the legend `_spec` (`2de3f2137`)
- [x] **LIST** (`briefs/list.md`, strong) C4 `GroupedList`; the list `_spec`; its quick case (`81ec06801`)
- [x] GATE 1: LEGEND's and LIST's API read against C2 and C4 (agreed 2026-12-06 as recommended, the authors: "Yes, as recommended"; `gate-1.md`)

<!-- Stage 2: the tree, playback, forms -->
- [x] **TREE** (`briefs/tree.md`, strong) C5 a row's focus in one frame write and its browser budget; C11 `cascadeShown` (`fb3dd7f98`)
- [x] **PLAYBACK** (`briefs/playback.md`, fast) C3 timeline rows (`3d93734c2`)
- [x] **FORMS** (`briefs/forms.md`, fast) C6 every control named; C8 `Segmented` narrow (`e7fd30635`)

<!-- Stage 3: the runtime and the carried items -->
- [x] **DOM** (`briefs/dom.md`, strong) C10 `Kept`, the shell's frames on it; C13 `markChanged` (`87c75ce82`)
- [x] **CARRIED** (`briefs/carried.md`, fast) C9 reproduced first; the announcement test on fake timers (`69a427462`)

<!-- Stage 4: the words -->
- [x] **WORDS** (`briefs/words.md`, fast) C14 the specs' examples generic; the status line's app words (`8d3803f19`)

<!-- Last stage: use, measure, finalize -->
- [x] GATE 2: the look (the built stories and Struct\*'s and Seq\*'s viewers, 1440 and 800, light and dark, pointer, keys and touch) (agreed 2026-12-06 as recommended; `gate-2.md`)
- [x] **FIXES** `fixes.md`'s open items after GATE 2 (`a6f718839`)
- [x] the novice pass, its bugs reproduced and placed (`642df1abb`)
- [x] **FIXES-2-STRUCT** (`briefs/fixes-2-struct.md`) the novice pass's viewer bugs (`e6887c8f5`)
- [ ] **FIXES-2-UI** (`briefs/fixes-2-ui.md`) the novice pass's package bugs
- [ ] **The novice pass** after FIXES, its bugs reproduced before they are placed
- [ ] **The measurements**: the shell and stage views, headless models and commands alone not grown, a grouped list's scroll, a tree row's focus
- [ ] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the authors' decision; the record; `state.md`'s closing line; the next plan
