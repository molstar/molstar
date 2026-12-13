# Checklist: slice-1

<!-- Stage 0: the plan -->
- [x] GATE 0: the plan agreed, its six questions answered (agreed 2026-12-05 as recommended, the authors: "we can skip foldback for this. and continue")

<!-- Stage 1: the ground -->
- [x] **SPLIT** (`briefs/split.md`, fast, strong review) `shell-model.ts` and `shell-view.tsx` under the bound, `layout.ts` said or split; no behaviour change; the baselines removed (`084d8ceb5`)
- [x] **BUGS** (`briefs/bugs.md`, fast) the region's panes clamped on `split` and `move`; a body shown after `restore` then a move into a folded group; a folded group of one view never lost (`1128babe4`)

<!-- Stage 2: the layout -->
- [x] **LAYOUT** (`briefs/layout.md`, strong) edge containers, homes, the fold's `by`, `DockTarget`, `moveTarget`, `moveGroup`, chosen views and locks, one close rule, undo, the version; Struct\*'s movable views (`b25916bc2`)
- [x] GATE 1: the model's API read against the design (agreed 2026-12-05, the authors: "Yes, as recommended")

<!-- Stage 3: what is drawn -->
- [x] **FOLDS** (`briefs/folds.md`, strong) the four folds, the header's order (both ends in a story), Put back, badges, the bottom group, late views, rest, wake, reveal (`3e48e224f`)
- [x] **DRAG** (`briefs/drag.md`, strong) zones and the hit test, the overlay, the rail's slot, a window's header drag, touch, hover-unfold, `dock-drag.quick.ts` (`c7ba9defa`)
- [x] **RESETS** (`briefs/resets.md`, fast) Reset layout undoable, Reset location, named layouts, their commands (the model, no menu rows) (`69c8a06d7`)
- [x] **MOVE-TO** (`briefs/move-to.md`, fast) Move to with its preview; the view menu's rows (Move to, Reset location, Layouts ›, Reset layout); the mock's twins ported; the docking mock deleted (`c04369ea4`)

<!-- Last stage: use, measure, finalize -->
- [x] GATE 2: the look (the built stories and Struct\*'s viewer, 1440 and 800, light and dark, pointer and touch); the header's end decided (agreed 2026-12-05: 3 by the authors' words, the rest "Yes, as recommended")
- [x] **REMOVABLE** (`briefs/removable.md`, fast) `ShellViewDef.removable: false`; Struct\*'s built-in views non-removable (GATE 2, question 3)
- [x] **FIXES** (`briefs/fixes.md`, fast) `fixes.md`'s open items after GATE 2
- [x] **The novice pass** after FIXES, its bugs reproduced before they are placed (2026-12-05: 16 findings, placed in `fixes.md`)
- [x] **FIXES-2** (`briefs/fixes-2.md`, fast) the novice pass's items in `fixes.md`, each reproduced first (`40eea0dbb`, its perf fix `cded8fa53`)
- [x] **LAZY-DRAG** (`briefs/lazy-drag.md`, fast) the drag loaded on its first use; a shell-view size case and its budget (the authors: "Lazy-load the drag")
- [x] **The measurements**: the shell bundle (+8 kB, measured +60 kB: re-set by LAZY-DRAG to the shell view loaded first, 229.9 kB min under a 252 kB bound; the drag chunk 25.9 kB), a drag's frame (0 B warm: met, −0.02 B/step)
- [x] FINALIZE: the unticked items run, cut or carried; reconcile; `foldback.md` with the authors' decision; the record; `state.md`'s closing line; slice-2's plan
