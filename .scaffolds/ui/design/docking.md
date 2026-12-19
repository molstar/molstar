# Docking: what the layout can express, and every move of a view as one drag onto a target

## Intent

A person arranges an app's views by dragging them: a tab onto another group's tabs, a view onto a group's edge to
split it, onto the shell's edge for a new column or bottom group, beside the main area's content, out into a window,
and back. The keyboard does the same through Move to, the places in words. What the layout can express is one model: the main area,
the docked groups around it in split trees and edge containers, the main area's region, windows, folds and hidden
views; a drag, a menu row, a command and an app's call all end in one pure operation on that value. The app decides
what may go where (a view that never floats, a canvas that stays in the region); the shell draws the targets, the
preview and the drop.

This design is the layout's foundation; [shell](shell.md) builds on it (its homes are this design's edge containers,
its folds their state, its placements named region targets). Everything here is the shell's (`shell/`): the model's
operations and the targets headless, the drag's overlay and Move to its views.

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
- **Visual Studio's docking guides**: taken, a compass of guides at the centre of the pane under the pointer and a
  guide at each outer edge, each a pictogram of where the dragged window lands, the landing rectangle shown while a
  guide is hit; not taken, its guides for document tabs (one kind of group here).
- **Qt Advanced Docking System**: taken, auto-hide side bars (a dock area folded to an edge strip of its tabs, shown on
  a press), the dock overlay's cross of targets, a central widget that is never undocked; not taken, floating
  containers that are top-level OS windows.
- **VS Code**: taken, views dragged between the side bars and the panel, a view container moving as one, "Reset
  location" per view, locked layouts; not taken, the editor grid's own tab model (one model here).
- **Blender**: taken, areas that split and join from their edges with one live preview; not taken, splitting by a
  corner drag (unfindable without being shown).

## Decision

### L1. What the layout expresses

The layout value (`ShellLayout`, shell › 2) and its parts:

| Part | Is | Holds | Carries |
|---|---|---|---|
| main area | the one leaf the app's content is in; beside or under the parts (shell D1) | the region | `over` |
| region | the main area's own split tree around the content (shell › 2.1) | groups, splits, the `over` view | named targets (shell D4) |
| docked tree | splits (`row` / `column`) of groups around the main area | groups | — |
| edge container | a column at the shell's left or right edge, or a group at its bottom; folds to its edge or header | groups (a column holds several, one above another) | three at most: left, right (the rail's column), bottom |
| group | views shown one at a time, tabs or the rail as its strip | views | `fold` (shell D2), `locked` |
| window | a group floating over the main area | one group | its rect kept (shell D9) |
| hidden | views out of view by choice, their places kept | refs | — |

- **One tree.** The edge containers are the docked tree's outermost nodes: `row(left?, column(row(…main…), bottom?), right?)`;
  `normalize` keeps them there (an edge container is never inside another split) and drops an empty one. Why: VS
  Code's and FlexLayout's edges are separate lists; one tree keeps one set of operations, sizes, save and restore.
- **Chosen views move** (`ShellOptions.moves?: 'chosen' | 'all'`, default `chosen`): a view moves only when it opts
  in (`ShellViewDef.moves: true`, or a `moves` object below); every other view stays where the app puts it: no drag
  from its tab, rail button or header (a press stays a click), no Move to, Float or Dock in its menu. A fixed view still
  folds, hides and comes back (visibility, not layout), and a movable view may dock beside or join it (unless `join`
  says no). `all` makes every view movable. Why the default: an app's frame is its own design, and most views have no
  better place than the one they were given; the few a person arranges are opted in (the authors at gate 0b: "we
  don't need to offer that much flexibility for everything").
- **Locks** (what the app forbids, never the person's choice): `ShellViewDef.moves?: true | { float?: false; region?:
  false; docked?: false; join?: false; homes?: readonly Home[] }` (an object opts in too, with where a view may go: a
  canvas view only in the region, a tool panel never in it; `join: false`, a view that stands alone: it never shares a
  group, neither joining one nor taken in, so its header always shows its title and never tabs), and
  `ShellOptions.locked` (a state over it all: the whole layout fixed, every drag and layout row gone, an app's kiosk or
  embedded mode). A target a view may not take is never offered, and an operation asked for it is refused with
  `ShellLabels.cannotMove(title)`. Why `join`: whether a panel has tabs follows from how many views its group holds (one
  shows its title, more show tabs); a plot or a second canvas wants a group of its own, which the app says once, not
  the layout each time. A view that stands alone refuses every join both ways: a group's join guide and tab strip, the
  bottom edge when it would join the bottom group, Dock right; with the reason (`ShellLabels.standsAlone(title)`,
  "Plot stands alone"). Splits, edges, the region and a window stay offered.
- **Whose moves the locks govern**: `moves: 'chosen'` and `locked` govern the person's ways (a drag, the layout rows,
  Move to, the layout commands run from a menu or a key); the app's own calls (`split`, `dock`, `float`, `move`,
  `place` from its code) still put any view where the app says, so an app's command that splits its canvas works on
  a view the person cannot move. A view's `moves` object (where it may go: `float`, `region`, `docked`, `join`,
  `homes`) holds for every move, the app's too: an app's call against it is refused as the person's is. Why: the
  default `chosen` fixes the app's frame against the person, not against the app that made it.
  The call says whose it is (`{ by: 'person' }`, the app's by default), never a mode: a gesture over time opens one
  undo step and commits it at its end. `locked` stops the person's moves, resizes, window drags, grids and resets;
  showing, hiding, folding and the rail stay theirs (visibility, not layout).

### L2. One operation for every move

`move(ref, target)` (shell › 2) is the one way a view changes place; a drag, a layout menu row, `dock`, `float`,
`split`, `place` and a command all build a `DockTarget` and call it:

```ts
type DockTarget =
  | { kind: 'tab'; group: GroupId; index: number }                      // into a group's tabs, at an index
  | { kind: 'split'; node: NodeId; side: Side }                         // a new group beside a group or a pane
  | { kind: 'edge'; home: 'left' | 'right' | 'bottom'; index?: number } // into an edge container (a new group in it at index)
  | { kind: 'region'; side: Side }                                      // beside the main area's content
  | { kind: 'band'; edge: Side }                                        // a band along an edge of the content (shell D10)
  | { kind: 'float'; rect: Rect };                                      // a window
```

- **Moving a group** (`moveGroup(group, target)`): every view of it, its active one kept; a group header's drag. Why:
  VS Code moves a view container as one.
- **Pure and checked**: `moveTarget(layout, ref, target): ShellLayout | Refusal`, ending in `normalize`; refused when
  the lock says so or when the move changes nothing (a view onto its own place). The model's `move` writes it through
  the one layout write (shell › 2).
- **Over and in place are drop targets** for a view whose placements allow them (shell D4; `placements.drop: 'stage'`,
  the default `'window'` keeping the centre's Window): the content's compass
  gains **Over** and **In place** beside its splits, each drop one `place` call; a view that allows neither keeps the
  centre's **Window** (a drop there floats a window, movable, resizable, docked back by a drag). Why: a view moved
  between over, beside and in place by its own grip is one gesture, not a menu each time (the authors, 2026-12-11).
- **Where a view lives is where the person put it** (`home` follows a move): a view moved by the person has its new
  place as its home for the session and in the saved layout; ✕ hides it there (its place kept, `hidden`) and Put back
  (shell D2) brings it back there, whatever the place: a group, an edge container, the region, a window. No target
  makes a place that closing destroys: an edge container or a region pane left with only hidden views stays in the
  layout as a hidden place (normalize keeps a group holding only hidden views, shell › 2's invariants). Why: a view
  dropped at the bottom and closed went away for good, while one dropped elsewhere came back (gate 0b, the authors).
- **A view the person cannot remove** (`ShellViewDef.removable?: false`, removable by default): no ✕ on its tab or
  header, no Remove from layout row, and the person's `close` refused (`ShellLabels.cannotRemove(title)`); it still
  folds with its group, and the app's own calls may hide it (whose moves the locks govern, L1). Why: the authors at
  gate 2, of Struct\*'s rail panel: "it's possible to remove the "home tab" with it"; an app's frame views (its home,
  its main panels) are not the person's to remove, as they are not the person's to move.
- **Undo** (`ShellModel.undoLayout()`, `view.undo-layout`): the last `layoutUndoDepth` (default 20) layout values the
  person's moves wrote, kept for the session; a reset, a named layout and a reset location are one step of it
  (shell D11), and only a `restore` from outside (the app's, a stored layout loaded) clears it. Why: a drop in the
  wrong place is one key back, without the app's document undo (a layout is not the document).

### L3. The targets a drag offers

`dockTargets(layout, ref, boxes): DockTarget[]` (pure, `shell/dock-targets.ts`): from the layout and one box per
group, pane, tab strip and the shell (read once when a drag starts), every target the dragged view may drop on, each a
`DockZone { target, guide?: Rect, hit: Rect, preview: Rect, label: string }`: a **guide** (a button the pointer aims
at), a **hit** area (where a drop lands without aiming at the guide), the **preview** (what the result takes) and the
**label** (what the result is, in `ShellLabels`' words: "Split right of Notes", "Above Notes", "Below Notes", "New
column at the left", "Join Outline", "Window"; a group named by its first view, "Files and 2 more").

- **The compass** (the group under the pointer): five guides at its centre, each a 32 px button with a pictogram of its
  result (the left half filled: split left; a tab over the whole: join), in a cross 8 px apart; the four splits and
  the join. Its hit areas are the group's edges (a quarter of its size, 24–80 px) and its centre, as a fast path for a
  drop that does not aim.
- **The content's compass** (the pointer over the main area): the same five guides over the content, its four splits
  `region` (beside the content) and its centre **In place** (`replace`) with **Over** beside it for a view that
  allows them, else **Window** (`float` at the pointer); outside each split guide a **band** guide (a band along that
  edge, shell D10); a view that may not enter the region shows only Window. The rest of the content's area away from
  its edges is Over's hit area.
- **Edge guides** (the shell's edges): a guide at the middle of the shell's left, right and bottom edges, a pictogram of
  a new column or a new bottom group, shown for the whole drag; its hit area a 32 px band along that edge. The right
  one sits inside the rail, never over it.
- **Tab strips**: an insertion caret between tabs (`tab`, at that index), the strip itself the hit area.
- **The rail** (its column open or folded): outlined from the drag's start like a group, and a **slot** under its last
  view button for the whole drag (a 32 px guide, the rail's pictogram: its buttons and a dashed one), the view at the
  rail's end; between its view buttons, carets as a tab strip (not between the tools' or the foot's). Its labels name
  the rail ("Into the rail, at the end", "Into the rail, before Outline"), not its open view: the column may be folded.
  A split above the rail's group makes a lower group under it in the column; the rail's group stays the rail's.
  Why: the authors at gate 0b: "it's not very apparent you can dock something to the rail on right"; the carets
  between its buttons showed only once the pointer was on them.
- **Nowhere** (outside every hit area, still over the shell): a window at the pointer (`ShellOptions.dropOutside`:
  `float`, the default, or `cancel`).
- **Hit test** (`hitZone(zones, x, y)`): a guide under the point first, then an edge band (within its band it wins over
  the group under it: the bottom band was missed under a group's edge when played), then a tab strip, then the
  innermost group's edge, then its centre; allocation-free, run once a frame.
- **Refused targets** (a lock, the view's `moves`): their guides greyed, `cursor: no-drop` over them, never a preview.

### L4. The drag

- **What drags**: a tab, a docked view's header, a window's header, a rail button, a folded edge's button, and a group
  header's empty part (the group).
- **A window's header moves the window**: it follows the pointer (the press's offset kept), across groups and edges;
  the guides show as in any drag, and only a drop on a guide docks it (its preview while the pointer is on it); the
  hit areas are not targets. A drop elsewhere leaves it there (one undo step); Escape puts it back. Why: the authors at
  gate 0b: "when you start dragging it, it will try to dock immediately": a window's way to its place crosses the
  areas a view's drag docks on (Visual Studio docks a floating window only on its guides).
- A press moves `DragSlopPx` (4) before a drag starts, so a click stays a click; on touch, a long press starts it
  (`dom/long-press`). Pointer events (`dom` › 5's `drag`, in the frame lane), never HTML5 drag and drop: the shell owns
  the preview, touch works, and a file drop (shell › 3.6) is never confused with it.
- **What shows** (the indication, played at gate 0b: grey bands said nothing about the result): from the drag's start,
  every group and the content take a faint outline (where a drop can go at all) and the edge guides show; over a
  group or the content, its compass; the target hit lights its guide (the accent) and draws the **preview**: the
  rectangle the result takes, the accent at 16 % with a 2 px accent edge, its **label** in a pill at its top, moving
  between targets in `--msui-motion-fast` (none under reduced motion); a ghost of the tab (its icon and title) at the
  pointer. Nothing in the layout moves until the drop: the preview is an overlay, so the main area is never resized
  mid-drag.
- **Drop**: the target hit's `move`; Escape, a press of the other button or the pointer leaving the window cancels.
  After a drop the moved view is active and has the focus in its group, and the status says where it went
  (`ShellLabels.moved(title, where)`, the label's words, polite).
- **Folded parts**: a drag over a folded edge or a folded header unfolds it after `DockHoverMs` (500 ms) so its groups
  take drops; it folds again if the drag leaves without dropping.

### L5. Move to: the places in words

A view's menu (⋯, a tab's or a rail button's right-click, Shift+F10 on it; and `view.move`, a command menu row) has
**Move to ›**: every place a drag offers it, from the same `dockTargets`, named as the drag names it: the shell's edges
("New group at the left"), the rail ("Into the rail, at the end"), each group (Join Notes; Beside Notes › its four
splits; Out of its group › for one of several), beside the content › its four sides, Window. The row the pointer or the
keys rest on shows the drag's preview and label (the menu's `onActive`); a click or Enter moves it, one undo step;
Escape closes with nothing moved. A place a lock forbids is greyed with its reason; one that changes nothing is not
listed. The existing rows (Float, Dock right) stay as the short ways. Why: a drag with no keyboard way is a gesture a
keyboard user never has (WCAG 2.5.7); a list says every place in words, for the pointer and the keys alike (VS Code's
Move View picks a destination from a list). Rejected: a spatial move mode (the arrows between zones, Tab, Enter) shows
no key and starts on a zone anywhere (the authors at gate 0b: "i don't know how it works").

### L6. What stays as it is

The pure layout and `normalize`, the index, sizes and their clamps, windows' geometry, save and restore (the version
moves once for this design and shell D2 together), bodies kept across moves (a drop moves a body, never remakes it),
compact (no drag: the sheet), the layers.

## Defaults

- Only chosen views move (`moves: 'chosen'`: the views that opt in, within their `moves`), `locked` off.
- Guides: 32 px raised buttons (the surface, its edge, styles › 7.1's float shadow), their pictograms 20 px in the
  surface's ink, the one hit in the accent; the compass's cross 8 px apart (the content's: its beside guides 40 px
  from its centre, its band guides 80 px); the edge guides centred on their edge, 8 px in. Outlines from the drag's start: a 1 px dashed edge in the ink at 40 %. The preview the accent at 16 % with a 2 px
  accent edge and the radius of a group (styles › 6), its label a pill in the accent with the inverse text. The ghost a
  raised tab at the pointer's lower right.
- Dropped outside: a window at the pointer, its default size.
- Empty: a shell with one view drags to the edges and to a window only. Crowded: zones under 48 px wide offer the
  centre only; a group under `MinGroupSize` offers no split.
- Light and dark: the surface's ink; over the main area, the canvas's ink (stage › 2).
- Every docked part draws its hairline on its side toward the main area, whichever edge it is at (a left column's on
  its right).

**Stories** (the built shell, `packages/ui/core`'s Storybook; the gate's mock is deleted): `DragTab`, `DragGroup`,
`DragWindow`, `DragRefused` (a view that may not enter the region, a view that stands alone), `ChosenViews`,
`ClosedInPlace` (✕ and Put back in every place), `MoveTo` (the places in words), `Locked`, `UndoLayout`,
`ResetAndLayouts` (shell D11), `Touch`, `Edges`. Played with a real pointer and on touch.
**Precedent**: Visual Studio's and Qt ADS's docking guides (the compass, the edge guides, pictograms of the result);
dockview's preview.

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

- **Amends** shell › 2 (`DockTarget`, `moveGroup`, `moveTarget`, locks, undo, the edge nodes and `normalize`'s rule for
  them, the version), › 2.1 (the region's targets), › 3.1 (the header and tabs drag), › 3.2 (the rail's buttons drag),
  › 3.3 (the edge containers), › 3.4 (a window's header moves it and docks it on a guide), › 4 (Move to), and removes › 2.1's "Not
  yet: dragging a view onto a pane's edge".
- **Parts added**: `dock-targets.ts` (zones, hit test), the drag's overlay and Move to in the shell's view,
  `ShellLabels` rows (`moved`, `dropHere`, `cannotMove`, `move`, `undoLayout`).
- **The shell's files split** (§module-size): `shell-model.ts` (about 1.7k lines) and `shell-view.tsx` (about 2.3k)
  past the bound already; this design's parts go into their own modules (`dock-targets.ts`, `dock-drag.tsx`,
  `move-to.ts`, `edges.ts`) and the model's folds, homes and placements into theirs; a baseline in
  `file-size-baseline.json` records the two as they stand until the split lane.
- **Struct\*'s viewer**: under the default `chosen`, its own views stay fixed; the views an extension contributes opt
  in (`moves: true` on the extension's view, where it may go limited as any). Its pop-out and dock buttons become
  `move` calls.
- **Edge cases**: a drag of the last view of a group out of it removes the group (normalize); a drag onto its own
  group's centre changes nothing; a drag of the content is never offered (the content does not move); a window
  dropped on a guide docks and its rectangle is kept for its next float; a window floated when its old group
  vanishes takes its rectangle after the layout write (it landed off its preview when played); a drop that would push the main area under
  `MinMainSize` makes the new group at its least and the others give way (shell › 3.3); a view unregistered mid-drag
  cancels the drag.
- **Performance representatives**: a drag's frame (hit test and the overlay's one transform write) 0 B warm
  (`_test/dock-drag.quick.ts`); boxes read once at the drag's start; the layout written once, at the drop.
- **Matrix cells**: a view × drag to tab, split, edge, region, window, cancel; close and put back in each place, Move to, undo; a group × drag;
  each a test driving its gesture with pointer events (and touch's long press).

## Tensions

- **Pop-out windows**: wanted for a second screen; a canvas cannot move between documents. Carried: a later design
  for views that can be remade in another document (a table, a log), never a canvas.
- **Freedom or a fixed layout**: some apps want a fixed layout their docs can describe, others a free one; the default
  is chosen views only, `moves: 'all'` and `locked` the two ends, per app.
- **Drag and folds**: unfolding a folded part on hover during a drag is the one place a part opens without a press;
  it closes again if nothing drops.

## Self-check

- Claim: every change of a view's place is one operation on one value, and every target a person can reach by drag is
  reachable by keyboard and by command.
- Negated: a move that only a drag can make — Move to and `view.move` offer every zone `dockTargets` does, from
  one function; a drop the layout cannot hold — `moveTarget` normalizes or refuses before the write.
- Inverse cases: undo for a drop, cancel for a drag, dock for float, put back for remove; built above.
- Carried: pop-out windows.

## In the specs

| Decision | Where |
|---|---|
| L1 what the layout expresses, edges, locks | shell/model › 2. The model |
| L2 one operation, `DockTarget`, undo | shell/model › 2. The model |
| L3 the targets | shell/views › 3. The views |
| L4 the drag | shell/views › 3. The views |
| L5 Move to | shell/keyboard-and-labels › 4. Keyboard and accessibility |
| L6 what stays | design-only: it names what does not change |
