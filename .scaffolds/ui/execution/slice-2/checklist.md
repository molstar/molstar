# Checklist: slice-2

<!-- Stage 0: the plan -->
- [x] GATE 0: the plan agreed, its six questions answered (agreed 2026-12-06 as recommended, the authors: "Yes, as recommended")

<!-- Stage 1: the model -->
- [x] **MAIN** (`briefs/main.md`, strong) `docking` beside or over, `free`, `freeInsets`, `contentRect`, `focusOnPress`, the ground, `over`'s pointer rule; the `Docking` story (`592ff6d92`)
- [x] **KEEPER** (`briefs/keeper.md`, fast) `keepLayout`, kept window places and `freeCorner`, a conditional view giving way, `lazyView`, `ordered` and `overridden`, `ShellSection.count` (`f18006f32`)
- [x] GATE 1: the model's API read against D1 and D9 (agreed 2026-12-06 as recommended, the authors: "Yes, as recommended"; `gate-1.md`)

<!-- Stage 2: what is drawn -->
- [x] **PLACEMENTS** (`briefs/placements.md`, strong) `place` and its refusals, `view.place`, `over` and Escape, motion, `PaneLinks`, `placementItem`, `paneToggle`; the `stage-*` rows into Move to (`cf61f2432`)
- [x] **CHROME** (`briefs/chrome.md`, strong) `ToolbarLine` and its fits, idle hide, the slots by line on four insets, `CornerStack`, `relayHover` (`e8fe13671`)
- [x] **BANDS** (`briefs/bands.md`, strong) the `band` placement, over and push, stacking, the fit, its chrome, folded into the corner stack, the band's target; `top` and `TopMode` removed; the bands mock deleted (`02415dd08`)

<!-- Stage 3: the apps -->
- [x] **STRUCT** (`briefs/struct.md`, strong) Struct\*'s viewer on `keepLayout`, the shared bands, `ordered`; its own copies deleted (`782abea81`, the keeper `c04383e18`)
- [x] **CARRIED** (`briefs/carried.md`, fast) slice-1's carried items (`fixes.md`); the shell mock deleted after its twins are ported (`28ecac5a8`)

<!-- Last stage: use, measure, finalize -->
- [x] GATE 2: the look (the built stories and Struct\*'s viewer, 1440 and 800, light and dark, pointer and touch); the default docking (agreed 2026-12-06 as recommended, the authors: "Yes, as recommended"; question 3 `push`; `gate-2.md`)
- [x] **FIXES** `fixes.md`'s open items after GATE 2 (`6e4348c12`)
- [x] **The novice pass** after FIXES, its bugs reproduced before they are placed (2026-12-06: 16 findings, 5 to FIXES-2, `fixes.md`)
- [x] **The measurements**: the shell view loaded first (bound set at the first drawing lane's merge), a drag's frame and the free rectangle 0 B warm (2026-12-06, `c63a7f3ee`: the shell view 260.9 kB < 264, the stage view 205.2 kB < 225, headless models 212.3 kB < 214; the dock frame 0 B warm, the free rectangle on a drag frame 0 B, on a splitter frame 112 B ≤ 0.2 kB; a splitter frame's layout write 4937 B, +64 B by BANDS and +232 B by the crowded rule, accepted and re-based)
- [x] FINALIZE (slice-3's plan written after this close, in `execution/slice-3/`): the unticked items run, cut or carried; reconcile; `foldback.md` with the authors' decision; the record; `state.md`'s closing line; slice-3's plan
