# slice-1: the layout (2026-12-05 to 2026-12-06)

## Asked

- "ok close this and write plan for next slice?", "and checklist?"; Gate 0: "we can skip foldback for this. and
  continue" (the six questions as recommended).
- "keep going through the lanes"; Struct\*'s reconciling and the remaining mocks to slice-2; Seq\*'s layout out of scope.
- Gate 1: "Yes, as recommended".
- "you can run all 3 if they don't oveerlap" (2026-12-05).
- Gate 2, question 3: "actually this doesn't make much sense and i don't like it. for example, it's possible to remove
  the "home tab" with it ... i think we need an option to make a tab "non-removable""; then "All built-in views
  (Recommended)"; the rest "Yes, as recommended".
- The fold-back and the size: "Merge all six (Recommended)", "Lazy-load the drag (Recommended)".

## Decided

- Gate 0's six questions as recommended: the lanes and their order, Struct\*'s own views fixed and its extensions'
  views movable, a stored layout of the earlier version refused, the header's end played at a gate, the docking mock
  deleted by MOVE-TO, two lanes at once (raised to three where they do not overlap).
- Gate 1: the model's API as built against docking L1–L3 (whose moves the locks govern: the person's, by
  `{ by: 'person' }`; the app's moves only by a view's `moves` object) (docking L1).
- Gate 2: one header end, `fold-last`, both buttons on a group of one view, `headerEnd` removed (shell D2); Put back's
  rail button only while no frame shows (shell D2); `ShellViewDef.removable: false`, every Struct\* built-in view
  non-removable (docking L2); the `stage-*` rows carried to slice-2's placements; touch a followup on a device.
- The fold-back's B1–B6 merged into `_method/` (`loop.md`, `plan.md`, `brief.md`).
- The shell view's size: the drag loads on its first use; the budget re-set at what remains (a `size` case, 252 kB).

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| SPLIT | the shell's model, view and layout split by concern under the module bound | `084d8ceb5` | the shell's tests unchanged and green; file-size |
| BUGS | region panes clamped; a group with nowhere to fold never lost; a body after `restore` | `1128babe4` | three tests, each failing on its parent |
| LAYOUT | edge containers, the fold's `by`, `moveTarget` and `moveGroup` with refusals, chosen views and locks, one close rule, undo | `b25916bc2` | a second agent's review (6 bugs fixed); quick and medium lanes |
| RESETS | Reset layout undoable, Reset location, named layouts, their commands | `69c8a06d7` | tests; quick lane |
| FOLDS | the four folds, the header's end, Put back in reach, badges, late views | `3e48e224f` | review (7 bugs fixed); quick and medium lanes |
| DRAG | targets, overlay, compass, edge guides, rail slot, preview and label; a window docks on a guide; touch; hover-unfold | `c7ba9defa` | review (7 bugs fixed); `test:perf` 0 B warm |
| MOVE-TO | Move to with the drag's preview, the view menu's layout rows, the docking mock deleted | `c04369ea4` | review (6 bugs fixed); the mock's cases ported |
| REMOVABLE | `removable: false`; Struct\*'s built-in views | `ef40f12ca` | the orchestrator's read; tests |
| FIXES | one header end; Put back's rail button only when needed | `052de8e42` | tests |
| FIXES-2 | the novice pass's seven items | `40eea0dbb`, `cded8fa53` | tests; `test:perf` (a regression found and fixed) |
| LAZY-DRAG | the drag in its own chunk, loaded on first press, Move to or idle; a shell-view size case | `e1a90ebf0`, `abbf28fb1` | `size` 229.9 kB min under 252 kB, the chunk 25.9 kB; `test:perf` −0.02 B/step |

Quick lane 9525, medium lane 1089, type check, lint, format, file-size green on the merged tree.

## Learned

- The reviews before each merge found 26 bugs in four lanes whose tests were green; the novice pass found what no
  review saw (dead keys in the stories, unreadable words). B1 (review every behaviour lane) and B6 (story controls
  through the real keymap) merged.
- A size budget written before its design missed by 52 kB; B2 (budgets from the design) merged, and LAZY-DRAG brought
  the shell view back under its re-set bound.
- Stale incremental type builds gave three false reds (B3, `tsc -b --force` once); late export entries at three merges
  (B5, the export check in the lane); a lane merging its dependency's branch landed without rework (B4).
- A lane can stop mid-item with no report: the orchestrator reads its worktree before resending.

## Left open

- Carried to slice-2 (`fixes.md`): the `stage-*` rows into Move to; Layouts › marking the current layout; the window's
  keyboard move hint; narrow widths; dark colours. To slice-3: submenus' side, a guide over a tool button.
- Followups: touch on a device; the header's logo fade; Struct\*'s Show controls' contrast (its authors).
- Move to opened while the drag's chunk is loading shows a placeholder until reopened (the chunk loads when idle, so
  rarely seen).
- `check:workspace`'s registry dump fails (an extension's image not copied by `tsc -b`): not this work's.
- The shell and bands mocks stay for slice-2; the selection and keys mocks for slice-3.
- The next session picks up at slice-2's Gate 0 (`execution/slice-2/`).
