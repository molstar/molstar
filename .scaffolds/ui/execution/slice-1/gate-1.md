# Gate 1: the layout's API, read against the design

SPLIT, BUGS and LAYOUT are merged on `ui/scaffold` (`b25916bc2`): the shell's files under the bound, the three bugs
fixed, the layout of [docking](../../design/docking.md) L1, L2 and [shell](../../design/shell.md) D2's fold, D5's homes.
Nothing new is drawn yet (FOLDS, DRAG, MOVE-TO); the shell's stories `Edges`, `ChosenViews`, `Locked`,
`ClosedInPlace`, `UndoLayout` show the model through today's frame. Read the API below; each question has a
recommendation, and the answers go into the design or the spec before FOLDS and DRAG start.

## Agreed (2026-12-05)

The authors: "Yes, as recommended": questions 1–9 as recommended.

## The API as it stands

```ts
// the layout value (version 2: a version-1 value is refused, the default taken)
interface GroupNode { kind: 'group'; id; views; active?; fold?: { by: 'person' | 'part' }; size? }
// edge containers: row(left?, column(row(… main …), bottom?), right?); the right one the rail's column

type DockTarget =
  | { kind: 'tab'; group: string; index?: number }
  | { kind: 'split'; node: string; side: Side; size?: number }
  | { kind: 'edge'; home: 'left' | 'right' | 'bottom'; index?: number; size?: number }
  | { kind: 'region'; side: Side; size?: number }
  | { kind: 'float'; rect: Rect };
interface Refusal { refused: 'layoutLocked' | 'cannotMove' | 'standsAlone' | 'unchanged' | 'nowhere'; ref? }
interface ActOptions { by?: 'person' | 'app' }   // default the app's

ShellOptions  { sizes?: { left?, right?, bottom? }; moves?: 'chosen' | 'all'; locked?: boolean; layoutUndoDepth?: number }
ShellViewDef  { moves?: true | { float?: false; region?: false; docked?: false; join?: false; homes?: Home[] } }
ShellModel {
  move(ref, target, options?): Refusal | undefined;  moveGroup(group, target, options?): Refusal | undefined;
  float / dock / merge / split / splitBelow / moveInColumn / toTop / close / select / collapse /
  resize / fit / setWindowRect / toggleRail / arrangeGrid / resetLayout (…, options?: ActOptions);
  show(id, { by? });
  locked: State<boolean>;  mayMove(ref): boolean;
  layoutStep(): () => void;            // a gesture over time: one undo step, committed at its end
  undoLayout(): boolean;  canUndoLayout: ReadonlyState<boolean>;
}
// pure, in layout.ts: moveTarget, moveGroup, moveRefusal, isRefusal, edgeOf, homeOf, moveToEdge, setFold, …
// removed: LayoutTarget, closeGroup, mergeGroup (the pure one), setCollapsed, ShellOptions.size
// command: view.undo-layout (mod+alt+Z); the command manager marks key, menu and palette runs `origin: 'person'`
```

## Questions

1. **Who moves is said by the call**: every layout operation takes `{ by: 'person' }` (default the app's), which
   applies `chosen` and `locked` and records one undo step; a gesture over time opens `layoutStep()`. Replaces an
   ambient "acting as the person" mode that leaked across a splitter drag (the review). **Recommended**: yes.
2. **What `locked` stops**: the person's moves, resizes, fits, window drags, the grid and Reset layout; not showing,
   closing, folding and the rail (visibility, not layout). **Recommended**: yes (docking L1: "the whole layout fixed";
   a fold is visibility).
3. **Views that still leave the layout on close**: views whose home is `float`, `stage` or `top`, and instances (a
   view opened per key); kept hidden, a Struct\* sequence band would keep its body alive. **Recommended**: yes for now;
   slice-2's bands (shell D10: Hide in place) settle the stage's views.
4. **A split outside an edge container** (the shell's outer side beside a column, or an edge container along its own
   line) is refused `nowhere`; the edge's own target makes a new group there. **Recommended**: yes.
5. **Ids stay stable**: a group made by a move keeps the id of the group its view left when it lands in the same edge
   container; "unchanged" is judged by shape, not ids. **Recommended**: yes.
6. **Undo is of values**: an undo writes the layout as it was (placed as a `restore` places it: late views kept), so an
   app's own write after that step is taken back with it. **Recommended**: yes (written in the spec, §2).
7. **✕ on the rail's group hides its view** (one close rule, gate 0b question 39); Struct\*'s viewer changes: its rail
   panel's ✕ no longer folds the column (the rail's button does). **Recommended**: yes, as agreed.
8. **A bottom group's height** floors at `MinPaneSize` (64), any px above (`sizes.bottom`). **Recommended**: yes.
9. **`canFold`** (a group with nowhere to fold to does not fold) stays until FOLDS draws the edge fold, then goes.
   **Recommended**: yes.

## Then

Agreed, FOLDS and DRAG start together (`briefs/folds.md`, `briefs/drag.md`), MOVE-TO after DRAG.
