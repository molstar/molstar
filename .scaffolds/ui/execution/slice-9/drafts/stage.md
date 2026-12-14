# Draft: the stage's card, idle chrome, line, panes and tools, and the sideways reorder

Covers N40–N45 ([sources](../../../sources/README.md)). The mocks: `packages/ui`'s Storybook, `Design/Mocks/Stage`
(`packages/ui/src/_stories/design/mocks/`), deleted by the change that lands the built behavior. Agreed 2026-12-14, each question as recommended.

## 1. The card (N40; mock: Card And Idle)

- **The card is the lead's**: the last item of the stage's `lead` column, under the toolbar line and any deck. Why: the
  top left has one owner, so nothing is placed by hand over something else.
- A title, a body, an optional footer (the step's arrows), Fold and Close. The body wraps and scrolls; the card's width
  is bounded by a share of the stage, its height by the room above the bottom row. Why: the lead cuts its items on one
  line, and a caption is read whole: the card is the lead's one exception, and the lead gets the bound of its height.
- **Compact** (the stage under 480 px) it starts folded: its title alone. Why: at 420 px wide the open card covers about
  half the stage's width.

## 2. The idle chrome (N41; mock: Card And Idle)

- **One state for the whole chrome**: `StageModel.idle`, read by the line, the lead, the corner and the row. Today the
  line alone has `idleHideMs`. Why: parts fading at different times read as a fault.
- Idle begins after a time with no pointer move, key or focus over the stage, and only while the app says it may (a
  playback, a presentation); any of them ends it at once. A held press, the pointer resting on the
  chrome and a notice with an action keep it awake. Never under reduced motion, with a menu open, or while the
  keyboard's focus (`:focus-visible`) is in the chrome. Why the keyboard's: a click on Play leaves the focus there, and
  idle would never begin.
- **Idle is opacity and no pointer**, never `visibility` or `inert`: all of it stays in the tab order and the
  accessibility tree, and a focus coming to it ends idle. A touch that ends idle does only that. Why: a keyboard or a
  reader would lose the controls, a touch would press what was not seen.
- The wait is the line's own (by ticks, nothing allocated a move), moved into `StageModel` on its timers.
- An item may stay (a caption). It keeps its place: what is hidden leaves its room. Why: a card that jumps up as the
  deck fades, and down again, moves what is being read.

## 3. The line (N42; mock: Line And Tools)

- **A tool may have a menu** (`ToolbarLineTool.menu`, `badge`, `caption`): the toolbar item's own, with its corner mark. Folded
  into the one menu it is the tool's submenu. Its face is its icon alone, the choice a badge on it (`badge`) and in its
  title; with a `caption`, the choice in words. Why the icon by default: the words widen as the choice changes, and
  move the tools after it. The icon form is a square button as its neighbors are, the badge inside it and clear of the
  icon (styles §4.1). Why: the author's remark on the mock (2026-12-14): "the spacing is really off".
- **The subject has an empty form** (`LineSubject.empty`): what is drawn while nothing is selected (a path), in the
  subject's place and under its priority. It gives `width`, `minWidth` and an icon form, as the fit never reads the page.
- **The chip follows the options segment, whose start the subject is, before the view** (stage §3.2, §3.3 amended). Why: first on the line, it moves the tools right as one is picked, under the
  pointer that picked it.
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
  at the top left of the pane's stage. Its menu is the shell's `paneMenu`, the app's rows first; filling is `toggleMaximize`, in the
  shell's words. The double click is on the label's block beside its button. Why: on the button the first click opens
  the menu; the menu's row is the keyboard's path. And one toolbar, the active pane's (`toolbarShown`).
- Whether panes move together is the app's.

## 5. The tools (N44; mock: Line And Tools)

- **A tool answers a press**: `down(press, mode)` returns what it claims (`move`, `up`, `cancel`) or nothing, and then
  the canvas has the press. The type is generic over what a press hits, the app's, in its own terms.
- **A press** has its point (in the stage, not clamped to it), button, modifiers and pointer type, and `hit()`, which may
  be a promise: a claim never waits for it. A claim has an `AbortSignal`, aborted as it is cancelled, so what comes late
  changes nothing. Why: a pick on the GPU answers later.
- **The stage offers a press in the capture phase on the canvas's box; claimed, the canvas gets none of its pointer,
  mouse or touch events until its release**, a cancelled one's too. Why: a canvas listens to mouse and touch events of
  its own, so a claim by pointer events alone would draw and turn the camera at once, and the end of a cancelled drag
  would read as a click.
- **`move` begins past the slop; `up` says whether it was a click.** A modifier pressed or let go during a drag repeats
  the last `move`.
- **Other buttons are the canvas's** unless the tool asks for them, and the wheel is, also during a claim. **A second
  finger cancels the claim** and the canvas has both. Why: a pinch is the camera's.
- **Outside a drag** a tool may take `hover(point)`, and it has a `cursor`, a state.
- **Space held, the canvas has the press**, whatever the tool: held only with the pointer or the focus on the canvas,
  never from a field or a button; a tap stays the keymap's, run at its release, a hold with a press in it runs nothing;
  a blur ends the hold. Why: an app may play or pause with it.
- **Escape during a drag is the drag's**, for tools and reorders alike: one listener a document, heard before any layer,
  its default prevented. The next one ends the tool, a rung of the app's own ladder; the selection is kept. Why: a layer
  that closes on Escape would close instead of the drag ending. A cancelled drag leaves nothing behind.
- **Another tool, another mode, or the stage's end cancels the claim first.**
- **A tool says its keyboard path**, or that it has none and what does the same.
- Modes, hint and status are the chip's (`StageTool`). The contract is `packages/ui`'s.

## 6. The sideways reorder (N45; mock: Strip)

- `reorderRows(list, handle, moveTo, { axis: 'x' })`: the same gesture and marks, the midpoints read along the axis,
  the line between two items drawn on their side.
- Past the list's ends it scrolls, the mark following. On both axes.
- **Escape cancels the drag on** (section 5). On touch a long press begins the drag, and before it the strip scrolls.
- **The item moved keeps the focus**, it or its grip, whichever had it, once the list shows the new order (`moveTo` may
  be async), and its place is said ("2 of 3"). Why: put elsewhere in the page it loses it, and the next key then does nothing;
  found in the mock.
- Alt and an arrow along the axis moves the focused item by one; at an end it moves nothing and its default is still
  prevented (the browser's Back).

## Questions for the author

| # | Question | Recommended |
|---|---|---|
| 1 | The chip first on the line, or after the subject? | after the subject: the tools stay under the pointer |
| 2 | While idle, does the caption stay? | the app says, staying by default |
| 3 | Compact, does the card start folded? | yes |
| 4 | The panes from the shell's region, with a label added? | yes |
