# Docking: what the layout can express, and every move of a view as one drag onto a target

## Intent

A person arranges an app's views by dragging them: a tab onto another group's tabs, a view onto a group's edge to
split it, onto the shell's edge for a new column or bottom group, beside the main area's content, out into a window,
and back. The keyboard does the same through a move mode. What the layout can express is one model: the main area,
the docked groups around it in split trees and edge containers, the main area's region, windows, folds and hidden
views; a drag, a menu row, a command and an app's call all end in one pure operation on that value. The app decides
what may go where (a view that never floats, a canvas that stays in the region); the shell draws the targets, the
preview and the drop.

This design is the layout's foundation; [shell](shell.md) builds on it (its homes are this design's edge containers,
its folds their state, its placements named region targets). Everything here is the shell's (`shell/`): the model's
operations and the targets headless, the drag's overlay and the move mode its views.

## Precedents

- **dockview**: taken, groups of tabbed panels in a grid, a drop overlay of five zones over the hovered group (centre
  to join its tabs, four edges to split), drop zones at the root's edges, floating groups, a preview of where the
  panel lands, a layout serialized as one value; not taken, pop-out browser windows (a canvas's GPU context does not
  move between documents; deferred, Tensions).
- **Golden Layout**: taken, rows, columns and stacks as the only containers, a tab dragged out of its stack and dropped
  by zone; not taken, its per-component config objects (the views are registered, the layout holds refs).
- **FlexLayout**: taken, *borders*: tab sets docked at the layout's edges that fold to their tab strip and open over
  or beside the centre, the model changed only by actions on its JSON value, a node's `enableDrag` / `enableDrop`
  flags; not taken, a border opening as a popup over the content (a docked part has one place).
- **Lumino's DockPanel** (JupyterLab): taken, split and tab layouts in one tree, the overlay that shows the landing
  rectangle, a single-document mode that is a layout state, not a second widget; not taken, HTML5 drag and drop for
  layout moves.
- **Qt Advanced Docking System**: taken, auto-hide side bars (a dock area folded to an edge strip of its tabs, shown on
  a press), the dock overlay's cross of targets, a central widget that is never undocked; not taken, floating
  containers that are top-level OS windows.
- **VS Code**: taken, views dragged between the side bars and the panel, a view container moving as one, "Reset
  location" per view, locked layouts; not taken, the editor grid's own tab model (one model here).
- **Blender**: taken, areas that split and join from their edges with one live preview; not taken, splitting by a
  corner drag (unfindable without being shown).

## Decision

### L1. What the layout expresses

The layout value (`ShellLayout`, shell §2) keeps its parts and gains the edges:

| Part | Is | Holds | New here |
|---|---|---|---|
| main area | the one leaf the app's content is in; beside or under the parts (shell D1) | the region | `over` |
| region | the main area's own split tree around the content (shell §2.1) | groups, splits, the `over` view | named targets (shell D4) |
| docked tree | splits (`row` / `column`) of groups around the main area | groups | — |
| edge container | a column at the shell's left or right edge, or a group at its bottom; folds to its edge or header | groups (a column holds several, one above another) | **new**: the left and bottom ones, the rail's column becomes the right one |
| group | views shown one at a time, tabs or the rail as its strip | views | `fold` (shell D2), `locked` |
| window | a group floating over the main area | one group | its rect kept (shell D9) |
| hidden | views out of view by choice, their places kept | refs | — |

- **One tree.** The edge containers are the docked tree's outermost nodes: `row(left?, column(row(…main…), bottom?), right?)`;
  `normalize` keeps them there (an edge container is never inside another split) and drops an empty one. Why: VS
  Code's and FlexLayout's edges are separate lists; one tree keeps one set of operations, sizes, save and restore.
- **Locks** (what the app forbids, never the person's choice): `ShellViewDef.moves?: { float?: false; region?: false;
  docked?: false; homes?: readonly Home[] }` (where a view may go: a canvas view only in the region, a tool panel never
  in it), and `ShellOptions.locked` (a state: the whole layout fixed, every drag and layout row gone, an app's kiosk
  or embedded mode). A target a view may not take is never offered, and an operation asked for it is refused with
  `ShellLabels.cannotMove(title)`.

### L2. One operation for every move

`move(ref, target)` (shell §2) is the one way a view changes place; a drag, a layout menu row, `dock`, `float`,
`split`, `place` and a command all build a `DockTarget` and call it:

```ts
type DockTarget =
  | { kind: 'tab'; group: GroupId; index: number }                      // into a group's tabs, at an index
  | { kind: 'split'; node: NodeId; side: Side }                         // a new group beside a group or a pane
  | { kind: 'edge'; home: 'left' | 'right' | 'bottom'; index?: number } // into an edge container (a new group in it at index)
  | { kind: 'region'; side: Side }                                      // beside the main area's content
  | { kind: 'over' }                                                    // over the content (shell D4)
  | { kind: 'float'; rect: Rect };                                      // a window
```

- **Moving a group** (`moveGroup(group, target)`): every view of it, its active one kept; a group header's drag. Why:
  VS Code moves a view container as one.
- **Pure and checked**: `moveTarget(layout, ref, target): ShellLayout | Refusal`, ending in `normalize`; refused when
  the lock says so or when the move changes nothing (a view onto its own place). The model's `move` writes it through
  the one layout write (shell §2).
- **Undo** (`ShellModel.undoLayout()`, `view.undo-layout`): the last `layoutUndoDepth` (default 20) layout values the
  person's moves wrote, kept for the session; a restore or reset clears it. Why: a drop in the wrong place is one key
  back, without the app's document undo (a layout is not the document).

### L3. The targets a drag offers

`dockTargets(layout, ref, boxes): DockZone[]` (pure, `shell/dock-targets.ts`): from the layout and one box per group,
pane, tab strip and the shell (read once when a drag starts), every zone the dragged view may drop on, each a
`DockZone { target, hit: Rect, preview: Rect }`:

- **Over a group**: five zones (dockview's): its centre (`tab`, at the end), its four edges (`split`), each edge zone a
  quarter of the group's size, at least 24 px, at most 80 px; the preview is the half (or the group) it would take.
- **Over a tab strip**: an insertion point between tabs (`tab`, at that index); the preview is the caret.
- **The shell's edges**: a 24 px band at the left, right and bottom of the shell (`edge`): a new edge container, or a
  new group at the end of the existing one; the preview is the column or the group at its default size.
- **The main area**: its content's four edges (`region`) and its centre (`over`, where the view may go over the
  content); a view that may not enter the region is offered none of them.
- **Nowhere** (outside every zone, still over the shell): `float` at the pointer, the view's window size
  (`ShellOptions.dropOutside`: `float`, the default, or `cancel`).
- **Hit test** (`hitZone(zones, x, y)`): the innermost zone under the point (a tab strip before its group, a group's
  edge before its centre); allocation-free, run once a frame.

### L4. The drag

- **What drags**: a tab, a docked view's header, a window's header (as now, it moves the window; dragged onto a zone it
  docks there), a rail button, a folded edge's button, and a group header's empty part (the group). A press moves
  `DragSlopPx` (4) before a drag starts, so a click stays a click; on touch, a long press starts it (`dom/long-press`).
  Pointer events (`dom` §5's `drag`, in the frame lane), never HTML5 drag and drop: the shell owns the preview, touch
  works, and a file drop (shell §3.6) is never confused with it.
- **What shows**: a ghost of the tab at the pointer (its icon and title), the zones of the group under the pointer as
  a quiet cross (the five targets' marks), the shell's edge bands, and the preview rectangle of the zone hit, in the
  accent at low alpha with its edge, moving with a short transition between zones (none under reduced motion). The
  dragged view's own group dims its tab. Nothing in the layout moves until the drop: the preview is an overlay, so
  the main area is never resized mid-drag.
- **Drop**: the zone hit's `move`; Escape, a press of the other button or the pointer leaving the window cancels.
  After a drop the moved view is active and has the focus in its group, and the status says where it went
  (`ShellLabels.moved(title, where)`, polite).
- **Scroll and rail**: a drag over a folded edge or a folded header unfolds it after `DockHoverMs` (500 ms) so its
  groups take drops; it folds again if the drag leaves without dropping.

### L5. The move mode (the keyboard's drag)

The layout menu's **Move…** row (and `view.move`, Shift+F10 on a tab then M) enters the move mode for that view: the
same overlay, the zones offered in reading order; ← → ↑ ↓ go to the nearest zone in that direction, Tab and Shift+Tab
through all, Enter drops, Escape cancels. Each zone is announced (`ShellLabels.dropHere(where)`: "Beside Notes, on its
right"). The existing rows (Float, Dock right, Split below, Move to window) stay as the short ways. Why: a drag with no
keyboard way is a gesture a keyboard user never has (WCAG 2.5.7).

### L6. What stays as it is

The pure layout and `normalize`, the index, sizes and their clamps, windows' geometry, save and restore (the version
moves once for this design and shell D2 together), bodies kept across moves (a drop moves a body, never remakes it),
compact (no drag: the sheet), the layers.

## Defaults

- Drags on, every view movable except where its `moves` says, `locked` off.
- Zones: the cross's marks 32 px squares at the centre and halfway to each edge of the group under the pointer, the
  stage's or the surface's ink at 60 %; the preview the accent at 16 % with a 1 px accent edge and the radius of a
  group (styles §6); the ghost a raised tab (styles §7.1's float shadow) at the pointer's lower right.
- Dropped outside: a window at the pointer, its default size.
- Empty: a shell with one view drags to the edges and to a window only. Crowded: zones under 48 px wide offer the
  centre only; a group under `MinGroupSize` offers no split.
- Light and dark: the surface's ink; over the main area, the canvas's ink (stage §2).

**Mock**: `Design/Mocks/Docking` in `packages/ui`'s Storybook, on the shell with stand-in views: `DragTab` (a tab into
another group, onto an edge, onto the shell's edge, outside), `DragGroup`, `Region` (beside the content and over it, a
view that may not enter refused), `MoveMode` (the keyboard), `Locked`, `Undo`. Played with a real pointer and on touch.
**Precedent**: dockview's overlay and preview; Qt ADS's edge strips.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `ShellOptions.locked` | off (a state) | arranging is the person's | on: kiosk, embedded |
| `ShellViewDef.moves` | anywhere | most views go anywhere | per kind of place, per home |
| `ShellOptions.dropOutside` | `float` | a drop is never lost | `cancel` |
| `layoutUndoDepth` | 20 | a session's mistakes | any count, 0 off |
| `DockHoverMs` | 500 | a folded part opens for a drop, not for a pass | ms |
| edge zone size | a quarter, 24–80 px | targets large enough at every group's size | not built |

## Rejected alternatives

- **A docking library adopted as is** (dockview, Golden Layout, FlexLayout): each brings its own model, its own
  rendering and its own frame (React, or its own widgets); the shell's bodies kept across moves, its main area's
  region, its ports and its layers would be rebuilt around it. Their behaviours are taken; their code is not.
- **HTML5 drag and drop for layout moves**: no control over the preview, no touch, and it mixes with file drops.
- **Separate edge lists beside the tree** (FlexLayout's borders): two sets of operations; one tree with edge nodes
  keeps one.
- **Pop-out browser windows**: a view's body moves between documents only by being remade, and a GPU canvas cannot
  move; deferred (Tensions).

## Consequences

- **Amends** shell §2 (`DockTarget`, `moveGroup`, `moveTarget`, locks, undo, the edge nodes and `normalize`'s rule for
  them, the version), §2.1 (the region's targets), §3.1 (the header and tabs drag), §3.2 (the rail's buttons drag),
  §3.3 (the edge containers), §3.4 (a window's header docks on a zone), §4 (the move mode), and removes §2.1's "Not
  yet: dragging a view onto a pane's edge".
- **Parts added**: `dock-targets.ts` (zones, hit test), the drag's overlay and the move mode in the shell's view,
  `ShellLabels` rows (`moved`, `dropHere`, `cannotMove`, `move`, `undoLayout`).
- **The shell's files split** (§module-size): `shell-model.ts` (about 1.7k lines) and `shell-view.tsx` (about 2.3k)
  past the bound already; this design's parts go into their own modules (`dock-targets.ts`, `dock-drag.tsx`,
  `move-mode.ts`, `edges.ts`) and the model's folds, homes and placements into theirs; a baseline in
  `file-size-baseline.json` records the two as they stand until the split lane.
- **Struct\*'s viewer**: its views gain dragging with no change; where it needs a view fixed (the stage pane's only
  places), it sets `moves`. Its pop-out and dock buttons become `move` calls.
- **Edge cases**: a drag of the last view of a group out of it removes the group (normalize); a drag onto its own
  group's centre changes nothing; a drag of the content is never offered (the content does not move); a window
  dragged onto a zone docks and its rectangle is kept for its next float; a drop that would push the main area under
  `MinMainSize` makes the new group at its least and the others give way (shell §3.3); a view unregistered mid-drag
  cancels the drag.
- **Performance representatives**: a drag's frame (hit test and the overlay's one transform write) 0 B warm
  (`_test/dock-drag.quick.ts`); boxes read once at the drag's start; the layout written once, at the drop.
- **Matrix cells**: a view × drag to tab, split, edge, region, over, float, cancel, move mode, undo; a group × drag;
  each a test driving its gesture with pointer events (and touch's long press).

## Tensions

- **Pop-out windows**: wanted for a second screen; a canvas cannot move between documents. Carried: a later design
  for views that can be remade in another document (a table, a log), never a canvas.
- **Freedom or a fixed layout**: some apps want a fixed layout their docs can describe; `locked` and `moves` give it,
  per app, never per default.
- **Drag and folds**: unfolding a folded part on hover during a drag is the one place a part opens without a press;
  it closes again if nothing drops.

## Self-check

- Claim: every change of a view's place is one operation on one value, and every target a person can reach by drag is
  reachable by keyboard and by command.
- Negated: a move that only a drag can make — the move mode and `view.move` offer every zone `dockTargets` does, from
  one function; a drop the layout cannot hold — `moveTarget` normalizes or refuses before the write.
- Inverse cases: undo for a drop, cancel for a drag, dock for float, put back for remove; built above.
- Carried: pop-out windows.

## In the specs

| Decision | Where |
|---|---|
| L1 what the layout expresses, edges, locks | shell › 2. The model |
| L2 one operation, `DockTarget`, undo | shell › 2. The model |
| L3 the targets | shell › 3. The views |
| L4 the drag | shell › 3. The views |
| L5 the move mode | shell › 4. Keyboard and accessibility |
| L6 what stays | design-only: it names what does not change |
