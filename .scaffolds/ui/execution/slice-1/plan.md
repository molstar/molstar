# Plan: slice-1

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-1`. The layout: what the shell's layout can express and every way a view changes place, built from the
agreed [docking](../../design/docking.md) design and the layout half of [shell](../../design/shell.md) (D2 folds, D5
homes, D7 late views, D11 resets and named layouts). The shell's two files are split first, so the docking parts land
in modules of their own; the three bugs the mocks found on `master` are fixed whatever else lands. Struct\*'s viewer
moves with every change: its own views fixed under the default `moves: 'chosen'`, the views its extensions contribute
opted in. At the close, the docking mock is deleted (the built shell plays every story it had), and a person can drag a
chosen view to every place the design names, or move it there from its menu, undo it, and reset it.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` | the designs agreed | the scaffold, the sources, five designs, their mocks, the slicing (gate 0b closed 2026-12-05) |
| `slice-1` | the layout | the split, the bugs, edge containers, chosen views and locks, one move, folds, the drag, Move to, undo, resets |
| `slice-2` | the main area and the stage | `over` and the free rectangle, bands, the toolbar line, placements, chrome slots and the corner stack, the keeper; Struct\*'s viewer on the shared parts |
| `slice-3` | menus, selection, keys | context menus by kind, the selection grammar and its drawing, the selection bar, find, the pick path, contexts, the ladder |
| `slice-4` | components | C1–C14 |

## The designs

| Design | Lanes |
|---|---|
| [docking](../../design/docking.md) | LAYOUT, DRAG, MOVE-TO |
| [shell](../../design/shell.md) (D2, D5, D7, D11) | LAYOUT, FOLDS, MOVE-TO |

## How this work runs

- The method's loop, adapted in [loop.md](loop.md): a lane per brief, in its worktree, reviewed and looked at before
  its merge into `ui/scaffold`.
- `@molstar/ui`, Struct\* and Seq\* were never released: an API change follows its design, Struct\* and Seq\* move in
  the same lane, no break recorded, no shim.
- The specs move with the code: each lane writes the sections its design's `## In the specs` table names into the
  shell's `_spec`, and the design leaves `designs-in-specs.json`'s pending list when its last lane merges.
- Invariant from the app layer: no Struct\* word, default or mode in `packages/ui`.

## Done when

- `shell-model.ts` and `shell-view.tsx` under the module bound (800 lines), their baselines gone from
  `file-size-baseline.json`; no behaviour changed by SPLIT (the shell's tests unchanged and green).
- The three bugs each a test that failed on its parent.
- The layout holds edge containers at the left, right and bottom; `moves` (`chosen` default, `all`), a view's
  `moves` object (`float`, `region`, `docked`, `join`, `homes`), `locked`; `moveTarget` pure and refusing with a
  reason; `moveGroup`; a hidden place kept; `undoLayout` 20 deep; the layout's version moved once.
- Folds by `person` and `part`; the right column into the rail, the left to its edge strip, the bottom to one button
  (`bottomFold`: `rail` or `handle`), a lower group to its header; badges; Put back; late views placed by D7.
- The drag: outlines, the compass over a group and the content, edge guides, the rail's slot, carets, the preview and
  its label, the ghost, refused guides; a window's header moves it and docks it on a guide only; touch's long press;
  a folded part unfolding on hover; Escape cancels. `dock-drag.quick.ts` 0 B warm.
- Move to in every view menu, previewing its active row; Reset location, Reset layout, named layouts, each one undo
  step; the commands `view.move`, `view.undo-layout`, `view.reset-location`, `view.reset-layout`, `view.layouts`.
- Struct\*'s viewer and its apps green, its look unchanged except where a design says; Seq\*'s green.
- The docking mock folder deleted; every story it had played on the built shell in `packages/ui`'s Storybook.
- The checks pass: the repository's and the instance's (`../../AGENTS.md`).

## Gate 0

The plan, asked before the first lane, each with a recommendation:

1. **The lanes and their order** as below (SPLIT alone first; then BUGS; then LAYOUT; FOLDS and DRAG together; then
   MOVE-TO). **Recommended**: yes.
2. **Struct\*'s movable views**: its own views fixed; the views an extension contributes (its `card` parts) opt in
   with `moves: true`, nothing else limited. **Recommended**: yes (the authors at gate 0b: "only allow say extensions
   etc to enable it in struct*").
3. **A stored layout of the earlier version** is refused and the default taken (the version moves once, in LAYOUT).
   **Recommended**: yes (shell § 2's Persistence rule; nothing was released).
4. **The header's end** (shell D2, Provisional): played at GATE 1 on the built frame, both orders side by side in a
   story, the authors choosing. **Recommended**: yes.
5. **The mocks**: the docking mock deleted by MOVE-TO's merge; the shell and bands mocks kept for slice-2.
   **Recommended**: yes.
6. **Lanes at once**: two, never two in one file. **Recommended**: two.

## Testing strategy

- Every behaviour a story under the shell's `_stories/` and a jsdom test driving its gesture with the browser's event
  order (pointer events for the drag, the long press on touch, the keys for Move to).
- The layout's operations headless and pure (`moveTarget`, `normalize` with edge containers, folds, homes, undo, the
  resets); `dockTargets` and `hitZone` from boxes, no DOM.
- The mock's twins are the first tests of the built parts: each twin case of `docking.test.tsx` has its built
  equivalent before the mock is deleted (MOVE-TO's item), so no case is lost.
- Performance: `dock-drag.quick.ts` (a drag's frame: the hit test and the overlay's one transform write, 0 B warm).
- Struct\*'s tests (its layout sweep and look tests see every shell change) and Seq\*'s at every merge.

## Stages and lanes

### Stage 1: the ground

- **SPLIT** (`briefs/split.md`, fast, a strong review): `shell-model.ts` into the model and its parts (index and
  views, regions, windows, persistence), `shell-view.tsx` into the view and its parts (frame, rail, region, windows,
  layers), by what each does; no behaviour change, no API change; `layout.ts` (1055) said why whole or split the same
  way. The baselines removed. Alone.
- **BUGS** (`briefs/bugs.md`, fast): the region's panes clamped on `split` and `move`; a view moved into a folded
  group after a `restore` shows its body; a folded group of one view not the rail's: a test that it is never lost
  (the edge fold of FOLDS makes it visible; until then it unfolds rather than vanish). Each a test failing on its
  parent.

### Stage 2: the layout

- **LAYOUT** (`briefs/layout.md`, strong): the edge containers in the one tree and `normalize`'s rule for them; homes
  `left`, `bottom`; the fold's `by` in the value; `DockTarget`, `moveTarget`, `moveGroup`, `move` as the one write;
  `ShellOptions.moves`, `ShellViewDef.moves`, `locked`, `ShellLabels.cannotMove` and `standsAlone`; ✕ as one close
  rule, hidden places kept; `undoLayout`; the version; Struct\*'s viewer (item 2 of Gate 0). Headless first, the view
  only where a lock removes a row or a drag start.
- **GATE 1** after LAYOUT: the model's API read by the authors against the design (a short sheet in this folder).

### Stage 3: what is drawn

- **FOLDS** (`briefs/folds.md`, strong): shell D2 drawn (the four folds, the header's order with both ends in a story
  for item 4, Put back in the rail's menu and ⋯), D5's badges and the bottom group, D7's late views; `rest`, `wake`,
  `reveal`. Owns the frame's header and the rail.
- **DRAG** (`briefs/drag.md`, strong): `dock-targets.ts` (zones, labels, `hitZone`), `dock-drag.tsx` (the overlay:
  outlines, compasses, edge guides, the rail's slot, carets, preview, label, ghost; refused guides), the window's
  header drag, touch, hover-unfold, `dock-drag.quick.ts`. Attaches by delegation on the frame's data attributes:
  never edits the header's markup (FOLDS owns it).
- **MOVE-TO** (`briefs/move-to.md`, fast, after DRAG): Move to › from `dockTargets` with the preview on the active row;
  the view menu's rows gated by `moves`; D11 (Reset location, Reset layout, named layouts); the commands; the mock's
  twin cases ported; the docking mock deleted.

### Last stage: use, measure, finalize

- **GATE 2** (the look): the authors play the built shell's stories and Struct\*'s viewer at 1440 and 800, light and
  dark, with a real pointer and touch; item 4 decided.
- **FIXES** (`briefs/fixes.md`, fast) `fixes.md`'s open items after GATE 2.
- **The novice pass**: a fresh agent drags, moves, folds and resets with no design read, its bugs reproduced before
  they are placed.
- **The measurements**: the shell bundle and the drag's frame against their budgets.
- **FINALIZE** (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| `@molstar/ui` shell bundle | `pnpm -C packages/ui size` | +8 kB (docking, folds; slice-2 the rest of the plan's 12) | 3 |
| a drag's frame | `packages/ui/src/shell/_test/dock-drag.quick.ts` (`pnpm -C packages/ui test:perf`) | 0 B warm | 3 |
| the quick lane | `pnpm test:unit packages/ui` | not grown by more than the new tests' share; no test over a second | each merge |

## Order and parallelism

SPLIT alone (it moves every line the others touch). BUGS after it, alone (small). LAYOUT alone (the model). Then
FOLDS and DRAG together (FOLDS owns the frame, the rail and folds; DRAG owns the new dock modules and the overlay, and
adds one delegated listener to the shell's view). MOVE-TO after DRAG.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/ui/package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/_checks/`, this work folder.

## Known risks

- `shell-view.tsx` is past its baseline (2285 against 2263, the active-pane mark's change): the file-size check fails
  until SPLIT; SPLIT's first item.
- Struct\*'s look tests see every shell change: run at every merge, a diff that its design does not explain is a bug.
- A stored layout in a person's browser from a development build is refused once (item 3).

## Out of scope

`over` and the free rectangle, bands, the toolbar line, placements, the chrome slots (slice-2); menus by kind,
selection, keys (slice-3); components (slice-4); pop-out browser windows (docking, Tensions); layouts a person saves
(shell D11).

## Briefs to write

SPLIT after Gate 0; BUGS after SPLIT's merge; LAYOUT after BUGS'; FOLDS and DRAG after GATE 1; MOVE-TO after DRAG's;
FIXES after GATE 2.

Re-planned 2026-12-05: Gate 0 agreed, its six questions as recommended (the authors: "we can skip foldback for this. and continue").

Re-planned 2026-12-05: three lanes at once where they do not overlap (the authors: "you can run all 3 if they don't oveerlap"): D11's model and commands split from MOVE-TO into **RESETS** (fast), beside FOLDS and DRAG; MOVE-TO keeps Move to and every menu row, after FOLDS and DRAG.

Re-planned 2026-12-05: the measurements found the shell view +60 kB minified against +8 kB; the authors: "Lazy-load the drag (Recommended)": lane **LAZY-DRAG** loads the drag on its first use and sets the shell view's budget at what it measures (a `size` case); the novice pass's items ran as **FIXES-2**.
