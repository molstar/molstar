# Draft: the stage's card, idle chrome, line, panes and tools, and the sideways reorder

Covers N40–N45 ([sources](../../../sources/README.md)). The mocks: `packages/ui`'s Storybook, `Design/Mocks/Stage`
(`packages/ui/src/_stories/design/mocks/`), deleted by the change that lands the built behavior. Not agreed yet: GATE 2.

## 1. The card (N40; mock: Card And Idle)

- **The card is the lead's**: the last item of the stage's `lead` column, under the toolbar line and any deck. Why: the
  top left has one owner, so nothing is placed by hand over something else.
- A title, a body, an optional footer (the step's arrows), Fold and Close. The body wraps and scrolls; the card's width
  is bounded by a share of the stage, its height by the room above the bottom row. Why: the lead cuts its items on one
  line, and a caption is read whole.
- **Compact** (the stage under 480 px) it starts folded: its title alone. Why: at 420 px wide the open card covers about
  half the stage's width.

## 2. The idle chrome (N41; mock: Card And Idle)

- **One state for the whole chrome**: `StageModel.idle`, read by the line, the lead, the corner and the row. Today the
  line alone has `idleHideMs`. Why: parts fading at different times read as a fault.
- Idle begins after a time with no pointer move, key or focus over the stage, and only while the app says it may (a
  playback, a presentation); any of them ends it at once. Never under reduced motion, with a menu open, or while the
  focus is in the chrome.
- An item may stay (a caption). It keeps its place: what is hidden leaves its room. Why: a card that jumps up as the
  deck fades, and down again, moves what is being read.

## 3. The line (N42; mock: Line And Tools)

- **A tool may have a menu** (`ToolbarLineTool.menu`, `badge`, `caption`): the toolbar item's own, with its corner mark. Folded
  into the one menu it is the tool's submenu. Its face is its icon alone, the choice a badge on it (`badge`) and in its
  title; with a `caption`, the choice in words. Why the icon by default: the words widen as the choice changes, and
  move the tools after it. The icon form is a square button as its neighbors are, the badge inside it and clear of the
  icon (styles §4.1). Why: the author's remark on the mock (2026-12-14): "the spacing is really off".
- **The subject has an empty form** (`LineSubject.empty`): what is drawn while nothing is selected (a path), in the
  subject's place and under its priority.
- **The chip's place is a question**: the line puts it first (stage §3.2), so the tools move right as a tool is picked,
  under the pointer that picked it. The mock puts it after the subject.

- **Every block over the stage is the line's block**: 36 high, its buttons 28, its pad, edge and radius the same; what
  is drawn beside or under the line (the subject, the deck, a pane's label) uses it and no surface of its own, and a
  button inside a block is bare, never a block in a block. Why: the author's remark on the mock (2026-12-14): "different
  height, clipped borders".
- **A slot never cuts a block's edge or shadow** (stage §2). Why: the author's remark on the same mock, of the
  background "outside" the block.

## 4. The panes (N43; mock: Panes)

- **No grid of the stage's own.** The shell's region splits and grids panes, resizes them and fills the area with one
  (shell §2.1); the mock's grid is a stand-in for it.
- What is missing is the **pane's label**: what it shows, a menu to change it, a double click to fill the area and back;
  at the top left of the pane's stage. And one toolbar, the active pane's (`toolbarShown`).
- Whether panes move together is the app's.

## 5. The tools (N44; mock: Line And Tools)

- **A tool answers a press**: `down(press, mode)` returns what it claims (`move`, `up`, `cancel`) or nothing, and then
  the canvas has the press. A click is a press released within the slop.
- **Space held, the canvas has the press**, whatever the tool.
- **Escape cancels the drag on, then ends the tool**, the selection kept. A cancelled drag leaves nothing behind.
- Modes, hint and status are the chip's (`StageTool`). The contract is `packages/ui`'s; what a press hits is the app's,
  in its own terms: the type is generic over it.

## 6. The sideways reorder (N45; mock: Strip)

- `reorderRows(list, handle, moveTo, { axis: 'x' })`: the same gesture and marks, the midpoints read along the axis,
  the line between two items drawn on their side.
- Past the list's ends it scrolls, the mark following. On both axes.
- **Escape cancels the drag on.**
- **The item moved keeps the focus.** Why: put elsewhere in the page it loses it, and the next key then does nothing;
  found in the mock.
- Alt and an arrow along the axis moves the focused item by one.

## Questions for the author

| # | Question | Recommended |
|---|---|---|
| 1 | The chip first on the line, or after the subject? | after the subject: the tools stay under the pointer |
| 2 | While idle, does the caption stay? | the app says, staying by default |
| 3 | Compact, does the card start folded? | yes |
| 4 | The panes from the shell's region, with a label added? | yes |
