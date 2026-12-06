# Checklist: slice-3

<!-- Stage 0: the plan -->
- [x] GATE 0: the plan agreed, its eight questions answered (agreed 2026-12-06 as recommended, the authors: "Yes, as recommended")

<!-- Stage 1: the models -->
- [x] **SELECTION** (`briefs/selection.md`, strong) `ListSelection` over a port, `fromPointer`, `fromKey`; `PickPath`; the `selection/` folder and its `_spec`; the quick perf case (`80180607a`)
- [x] **KEYS** (`briefs/keys.md`, strong) contexts, `yields`, conflicts and shadows, Help's rows; `escapeLadder` with the `over` rung and Escape before focus; `parseChord`, `fieldKeepsChord`; the keys mock deleted after its twins are ported (`a7c58cb6b`)
- [x] GATE 1: the models' API read against M2, M5, K1–K3 (agreed 2026-12-06 as recommended, the authors: "Yes, as recommended"; `gate-1.md`)

<!-- Stage 2: what is drawn -->
- [x] **MENUS** (`briefs/menus.md`, strong) `ContextMenus`, `installMenuRoutes`, the title row's steps, the selection's menu, More…, the hold, `RowMore`; submenus on the side with room (`9f5dee4d2`)
- [x] **LISTS** (`briefs/lists.md`, strong) `Tree`'s `selection` and `hovered`, `VirtualList`, a multi `OptionList`; the members' drawing; `Tree`'s callers moved (`14d95a0d3`)
- [x] **BAR** (`briefs/bar.md`, strong) `SelectionBar`, find sources, `Breadcrumb`; the selection mock deleted after its twins are ported (`63d15a5f9`; the mock kept until LISTS' merge: most of its cases need MENUS' and LISTS' code, deleted by MOCK, `47eaeb866`)

<!-- Stage 3: the apps -->
- [x] **STRUCT** (`briefs/struct.md`, strong) the before-tests; Struct\*'s menus, picks, Escape order, chord copies and selection bar on the shared parts; `msui-list` removed, its class test (`c135f82fa`; the selection bar and the field chords held for GATE 2, their commits reverted)
- [x] **CARRIED** (`briefs/carried.md`, fast) a band dragged by its title; a guide over the stage's tool button at 800 px (`b8e550ea9`; a band has no title, so by its fold)

<!-- Last stage: use, measure, finalize -->
- [x] GATE 2: the look (the built stories and Struct\*'s viewer, 1440 and 800, light and dark, pointer, keys and touch) (agreed 2026-12-06 as recommended, the authors: "ok"; `gate-2.md`)
- [x] **FIXES** `fixes.md`'s open items after GATE 2 (FIXES-STRUCT `bbf3fb35f`, FIXES-UI `2d50dc167`; Struct\*'s follow-up FIXES-STRUCT-2 below)
- [x] **FIXES-STRUCT-2** (`briefs/fixes-struct-2.md`) Struct\*'s bar on `SelectionBar`, the shared field rule, a ✕ on its Restore notices, its scale bar declared to the stage (`f1e72c0da`)
- [x] **The novice pass** after FIXES, its bugs reproduced before they are placed (2026-12-06; `fixes.md`)
- [x] **FIXES-2** the novice pass's items: FIXES-2-UI (`briefs/fixes-2-ui.md`, `f048eb3aa`), FIXES-2-STRUCT (`briefs/fixes-2-struct.md`, `62ce83d66`), FIXES-2-ESCAPE (`briefs/fixes-2-escape.md`, `58bbf3c1c`)
- [x] **The measurements**: the shell view and commands alone (bounds set at the first drawing lane's merge), a selection's extend, a keydown with contexts (2026-12-06, `f03790669`: the shell view 265.7 kB < 291, commands alone 189.9 kB < 193, headless models 217.1 kB < 220, the stage view 207.5 kB < 225; a keydown with contexts 0 B warm; a selection's extend over 100k rows one `set`, 800 044 B a step, the ids array it passes; no quick-lane test over a second)
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the authors' decision; the record; `state.md`'s closing line; slice-4's plan (2026-12-06; the fold-back merged, B1–B5)
