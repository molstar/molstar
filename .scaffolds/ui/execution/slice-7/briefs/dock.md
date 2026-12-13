# Lane DOCK: a view's handle, over and in place as drop targets, its first placement, its docked home

**Model**: strong. Branch `ui7/dock`, made after STAGE's merge. Beside you: TABS, TABLE, ZOOM, SMALL (their own folders,
SMALL's `commands/`, `history/`, meter, legend, params, tree row, context-menu's mount); you never edit their files.

**Why**: shell design D4's "A view's handle", "A view's first placement", "A docked home" and the over item's face as a
handle; docking design L2's "Over and in place are drop targets" (the authors, 2026-12-11, reversing the rule that the
content was not a drag target).

**Read first**: `.scaffolds/ui/design/shell.md` D4; `.scaffolds/ui/design/docking.md` L2 and the compass; the shell
spec's drag section (§ 3.10) and § 2.1's placements; the code: `shell/dock-targets.ts`, `shell/dock-session.tsx`, the
drag's start (search `DragSlopPx`), `shell/placements.ts` (`pressTarget`, `pressTargets`), `shell/placement-items.ts`
(`placementItem`, `overItem` from STAGE), their tests.

**You own**: `shell/dock-targets.ts`, `shell/dock-session.tsx`, the drag's start, `shell/placements.ts`'s press order and
`place`'s `home`, `shell/placement-items.ts`, your members in `shell-model.ts`/`shell-types.ts`/the labels, their
tests and stories; shell spec § 2.1 and § 3.10.

**Items**, a commit each (a test of the drag as it stands first: the content's centre floats a window):

1. **A view's handle** (`viewHandle(el, ref)` and/or `data-msui-view-handle`): a drag past the slop starts the shell's
   drag of that view; a press without a drag opens its places as a menu (`placementRows`); Escape cancels; the drag is
   lazily loaded as the shell's is (never the handle's name or keys).
2. **Over and In place on the content's compass** for a view whose placements allow them: the centre guide In place
   (`replace`), Over beside it, the content's area away from its edges Over's hit area; refused ones greyed with their
   reason; each drop one `place` call (one undo step); a view allowing neither keeps Window. Pointer tests in jsdom
   with fed boxes; the guides' pictograms.
3. **The over item's face as a handle**: `overItem`'s face takes `viewHandle`.
4. **`placements.first`**: the first placement a press takes, then the others beside, over, replace; Struct\*'s press
   order unchanged (its tests).
5. **A docked home** (`placements.home: true`): a placed view keeps its tab's place; `place(ref, 'home')` and `off`
   return it to its tab at its `order`, shown; while placed, its group shows the next view; focus after return tested.
6. **Spec and stories**: shell spec § 2.1 bold lead "A view's handle" (with the first placement and the docked home);
   § 3.10's drop targets rewritten (Over and In place); stories `Shell/Placements/Drag by handle` (a grip in a body and
   a chip on the line, a refused target, a docked home).

**Budget**: the shell view's share in the eager chunk under +1 kB (the drag's chunk is listed apart: report it).

**Checks**: also `pnpm test:medium` (Struct\*'s placements and drag).
