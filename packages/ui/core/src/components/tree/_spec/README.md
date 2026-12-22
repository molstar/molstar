# Tree: the specification

`@molstar/ui/components/tree/tree` (`packages/ui/core/src/components/tree/`): a tree view over a flattened row list.
Code comments cite its sections (`tree §3`).

| File              | What                                                                         |
| ----------------- | ---------------------------------------------------------------------------- |
| `tree.tsx`        | `Tree`, `TreeRowView`, `TreeProps`: the rows, the window, the fold           |
| `row.tsx`         | `rowView`: a row's `ViewRow`, toggle, press and keys; its focus kept         |
| `fold.ts`         | `foldOf`: whether a change of the rows is one node's fold (pure)             |
| `hover.ts`        | `RowHover`: the row under the pointer written to `hovered` (DOM-free)        |
| `cascade.ts`      | `cascadeShown`: a tree's eyes as a cascade (states, DOM-free)                |
| `move.ts`         | `TreeMove`, `treeMove`: rows moved between rows, by a drag and the keyboard  |
| `paint.ts`        | `paintToggles`: a toggle column painted by a drag                            |
| `tree.module.css` | the rows' placing, the fold's clip, the chevron, members, lit and muted rows |

## 1. The tree

- **A flat list in, the host's state.** The host gives the shown rows, flattened by what is open (`flattenTree`), kept
  by key (`keepRows`), with a key, a level, whether a row opens and the open keys (`expanded`). The tree draws them; a
  toggle asks the host (`onToggle`), which sets `expanded` and the rows. Why: lazy children (a Loading row), Show all, a
  search's flat matches are the host's rows; the tree needs no node model of its own.
- **A row keeps its element while its key and value stay.** A row's open state is not in the row (it is `expanded`), so
  opening a node does not make its row anew: its chevron turns on the same element. **The focus survives a row made
  anew** for a new value under its key (a layer turned on, a cell's state), and a row moved (into screen order, into a
  fold's clip and back out of it as the fold ends, one played back too): it goes back on the same control, by its
  accessible name, else its place in the row. Why: a keyboard's eye press on a layer dropped the focus to the page's
  body once its row was made again.
- **Virtualized** on `listWindow` (virtual-list): rows of one height, measured; each row placed by its own transform; no
  skeleton behind the rows. In the DOM in screen order (what a screen reader walks). It fills its part, or in a part
  that fits its content (shell §3.1) is as tall as its rows, shrinking to scroll, but at least five rows tall (a layer
  tree: a short tree keeps its place, then hugs its rows). A step of padding below its last row, so the last row never
  sits on the divider under it.
- **A tree's keyboard and focus** are `TreeNavigation`'s (`dom/tree-keys.ts`): Up, Down, Home, End; Right and Left click
  the row's `[data-tree-toggle]`. Shift+Up and Shift+Down move as Up and Down and range the selection to the row moved
  to (`TreeNavigation`'s `extend`, the selection's `extendFrom`: from the anchor, else from the row left), within the
  key, from the row a move not yet landed goes to; the focus lands in the frame as any move's. A single pick's tree
  (below) moves. Warm, the key and its frame allocate nothing but the ids array the port receives
  (`_test/extend.quick.ts`, `test:perf`). Enter is `onActivate` (else `onPick`), Space `onShowHide` (the row's eye;
  else, or where it returns false, `onPick`); where Space is the eye, Enter is the keyboard's pick, as a click: it picks
  the row, Shift+Enter adds it, and it never opens it (opening, a layer's focus of the camera and the surroundings,
  stays the double-click's and the row's Focus action; the author, 2026-12-01: "pick only"). A right-click, Shift+F10
  and the menu key `onMenu` (the same menu as the row's "…"). A press (a click, Enter, Space) is the selection's
  (`fromPointer`), or the host's own where it gives `onPick` (it gets the event: a layer list's second click unpicks
  after a wait); Mod+A and Escape are the selection's (`fromKey`), taken (stopped) only when they act, so an Escape with
  nothing selected goes on to the next rung (keys K2); a single pick's tree takes neither (below).
- **A key's move is one frame write** (`TreeNavigation`'s `inFrame`, dom §3's frame lane): the row an arrow, Home or End
  moves to is made active, scrolled to and focused in the next frame's tick, the last of that frame's moves only, found
  by its key then (rows that came or went above it meanwhile move it, not the move); so what a focus sets off (the
  pane's focus and its window's raise, the tooltip's keyboard show of a cut row) runs once a frame, and after the key:
  the tooltip's hide on a key no longer takes back the tip the key's own focus showed. A move goes on from the row moved
  to; any other key lands it first and is that row's (Enter picks the row moved to): the key goes on as it is, every
  listener seeing it once, and the tree and its rows read it as the row moved to's (`TreeNavigation.keyRow`; a row's
  keys are the tree's to call, not each row's own listener), Tab lands it and moves on from it; a pointer press, a focus
  from elsewhere or a focus leaving the tree drops it (the frame never pulls the focus back); the focus put back on the
  row itself it was on (that row made again for a new record) keeps it, a focus on a control in that row drops it. The
  tree uses roving `tabindex` (no `aria-activedescendant`), and a focus lights no row (the lit row is the pointer's,
  `hovered`). Measured in `test:browser` (`_test/tree-focus.browser.ts`, by hand): a row's focus to its frame drawn at
  most a plain button's plus 4 ms (the medians of 20). Why: a focus wrote the panes' states and laid the tip out within
  the key, once a key, then the key hid the tip.
- **The selection** (`selection?: ListSelection<string>`, selection §1): the app's, behind its port; the tree
  `aria-multiselectable`, each row `aria-selected`. The grammar's table (selection §1) runs against the tree, the tree
  of one pick, `VirtualList` and `OptionList`; their opt-outs are named there. One picked row is a selection of one
  (`selectionOfOne(picked, { rows, pick, unpick })`: a set of one key picks it, a clear unpicks, a set of many changes
  nothing): a single selection, drawn and pressed as any, but it takes no list key (Mod+A and Escape reach what handled
  them before: a layer list's own Escape unpicks, the State tree's and the kinemage panel's go on untouched) and its
  tree has no `aria-multiselectable`. Why: one grammar in every list, a canvas, a band and two lists sharing one
  selection (menus and selection M2); a single pick is its smallest case, not a second API, and moving a host onto it
  changes none of its keys.
- **How it is drawn** (styles §8.5): a member takes the selected fill and nothing else (no box, edge or border); members
  next to each other among the rows as shown are one block, their fills meeting with the corners squared where they
  meet: each member's place in its run is written on it (`data-block`: first, middle, last; none alone) from the rows,
  not read from its siblings, so a run holds across a fold's clip while it plays and across a filter (a sibling selector
  failed there, as across a group's head in an `OptionList`); a row lit from elsewhere (`TreeRowView.lit`: a member of a
  selected parent the app reports; the row `hovered` names) the lit step (`--msui-control-lit`, styles §8.5), never an
  edge. The focus is a ring on the focused row only, inside it (`:focus-visible`, inset: a ring outside ran under its
  neighbours); the anchor has no mark. Tab into the tree rings the last member (the last added) when one is shown; with
  none shown, the last-focused row (the active one), else the first (the design's "else the first" read as the cursor
  kept: Tab back lands where the person left, as the mock's cursor; agreed at the LISTS review). **A focus a layer gives
  back** (a menu or a popup, opened from the tree or over it) stays on the row it comes to, and the scroll with it: only
  a Tab looks for the last member, also one out of a layer that stays open (a dialog) or after one closed elsewhere
  (told by its key: the focus the browser moves once the key's handlers are done). Why: a menu closed on a row far from
  the selected one scrolled the list away from it. After a pointer press the ring hides (`data-pressed`, until a key)
  and the cursor stays on the pressed row, the arrows moving from it; the press ends on any release, in the tree or not,
  or when the focus leaves it; a press on a row's own control leaves the focus there. **A press keeps the scroll** where
  it began (a press on a row, not on the scrollbar): a focus it moves (the browser's own, on the press) or its pick a
  frame later that scrolled the list goes back while the focused row shows at the old scroll (its element's own box: a
  fold moves it), even cut at an edge; out of view there, the new scroll stays; forgotten after the release's frame, or
  at a cancel. Why: per-row boxes doubled their edges where members met (menus and selection M2, gate 0b); a click
  scrolled the first row out of view (gate 2).
- **A hovered row the app sets** (`hovered?: State<string | undefined>`): the tree writes the row under the pointer (one
  delegated `pointerover`, `RowHover`; a leave clears it), only when it changes, so a move over the same row writes and
  allocates nothing (`_test/hover.quick.ts`); it reads it back to light the row a hover elsewhere names (the canvas's),
  on that row's element in place. What the tree wrote it clears when that row leaves the rows (a filter, a fold) and
  when the tree goes; a hover another writer set is never its to clear. Why: a canvas and a list light each other's
  things; a write a move would wake every listener at pointer rate; a hover left on a row no list shows stays lit on the
  canvas.
- **A tree filtered** (`filterTree(roots, kidsOf, match, { keepDescendants? })`, `virtual-list/`, beside `flattenTree`):
  a node is kept when it matches or something under it is kept, so a match keeps its ancestors and the tree its places;
  with `keepDescendants` a match keeps everything under it too. Every kept node says how many of its descendants are
  kept and how many it has (`kept`, `total`: a group reads "3 of 12"). Pure, its result the roots `flattenTree` takes;
  the walk iterative (a deep tree takes no stack), a cycle not walked twice. A property test holds it: every kept node's
  ancestors kept, every match kept, the counts adding up. Why: a filtered tree keeps its places, and a group says how
  many it still holds.
- **The lists take it too**: `VirtualList`'s `selection` (a `listbox` unless its `role` says otherwise, its name
  required: warned without one; its rows `aria-selected`, a press read on the window, `data-lit` the lit step,
  neighbours one block; on a focused row ↑↓ move the focus a row, scrolled into view, Home and End to the ends,
  Shift+↑↓, Shift+Home and Shift+End range to the row moved to (a scrolled list's last row brought into view; at that
  end already, from the anchor); a row `aria-disabled` takes no press, and no range where the app's `ListSelection`
  names it `disabled`; a key on a control in a row is the control's; one Tab stop: with the focus in the list the row
  last focused (Tab leaves from it), with the focus out the last member shown, else the row last focused, else the
  first, the list itself while that row is not made, so Tab into the list rings the last member; a row given the focus
  directly (a menu or the window giving it back) keeps it; a focused row that leaves, scrolled away or filtered out,
  gives the focus to the list, whose next key moves from the stop; one made again for a new value under its key gets it
  back on its new element) and `OptionList`'s for a list of many (styles §10): it takes the app's `SelectionPort` and
  builds the grammar itself over the options it shows (a search's matches, open groups; not the unavailable), since only
  it knows them; Shift+↑↓ moves to the next option that way (over a group's head), Shift+Home and Shift+End to the first
  and last option shown, and ranges to it, and in its search field is the field's; Enter in its search toggles the first
  match (Mod's, never replacing the selection); Escape closes it and keeps the selection (it is a layer, its dismissal
  first: keys K2, shell §4; the selection is the app's, often the canvas's, never wiped from a popup).

## 2. A row

- A `ViewRow` (styles §8.5), so a tree row and a list row match: `level` indents it (`--msui-tree-indent`), the icon
  slot, the label, a muted description, what trails (the eye, "…"). `aria-level`, `aria-expanded`, `aria-selected` (a
  member, §1), `aria-posinset`/`aria-setsize` (`place`).
- **One slot**: a row that opens shows its chevron there, a leaf its kind icon. The chevron is one `chevron-down` turned
  by the row's `aria-expanded` (−90° closed, 90° in RTL) at `--msui-motion-fast`, as `Expandable`'s; never swapped for
  another icon. It is the row's toggle: a press on it opens or closes without picking the row.
- **An empty row** (`expandable` answering `'empty'`): a row that can open and holds nothing opens and closes as any
  group (`aria-expanded`, Right and Left, a press on its chevron, `onToggle`, the chevron turning) and open holds
  nothing (↓ goes to the row after it); its chevron's slot kept (the label on its siblings' column), the chevron dimmed.
  Without `expanded` the slot is kept, dimmed and inert, pointing right. Why: a reader hears a group (a folder with
  nothing in it), and a missing chevron would shift the label off the column.
- `muted` dims a row (a hidden object), `busy` marks a line that is not an item (Loading…: no pick).
- **A link** (`link`): a row that acts on the tree's own rows, never on data (a pager: "Show all (N)", "Show fewer"),
  drawn in the action's color (`--msui-accent`, styles §1) with a pointer, underlined on hover and on a key's focus (as
  an `ActionFooter`'s action), with no eye and no menu (the host draws none); a click is the host's pick, as any row's.
  Why: a row that pages the tree reads as data otherwise, and the accent is for actions.
- **An eye** (the host's, in a row's trailing part): a toggle of one name ("Visibility of <name>"), pressed while what
  it names shows, `aria-pressed` alone the state, `data-eye` its look (styles §10, the eye's column), as a legend's
  (legend §1).
- **A cascading eye** (`cascadeShown(rows, shown, keyOf, childrenOf)`, exported beside the tree): a parent's eye reads
  hidden when it or any descendant is hidden (its `shown`, `isShown(row)`); a press (`press(row)`) asks to show the row
  and every descendant when any of them is hidden, else to hide them all, as one change (`{ keys, show }`) the app
  applies in one call. A leaf, and a parent with nothing under it, read their own key. The rows are the roots and their
  children (`childrenOf`), not the flattened rows: a closed parent's eye reads what is under it too. The walks take no
  stack (a deep tree), end on a cycle (a row under itself is not walked again) and decide a row from its own copy's
  children (a key in two places reads shown only where every copy does); each row's children are asked for once a walk,
  and what reads shown is worked out once a change of the roots or `shown`, for every row: a change of what `childrenOf`
  returns is not followed (the app gives new roots for it). Why: an eye that hides only its own row leaves its children
  drawn, and a press that writes key by key wakes the app once a key.
  - **Two states, no mixed one**: a parent partly hidden (itself shown, something under it hidden) reads hidden, and its
    row's line (its description) says "some hidden" (after its own words, in the host's language), the row not dimmed
    (it draws); a view of that row elsewhere (an inspector's header) says it the same. Why: two states keep one meaning
    for a press (show all, else hide all), and the line says why the eye reads hidden on a row that draws.

## 3. The fold

Opening or closing a node by hand (its chevron, Right, Left) plays the fold; everything else is instant.

- **What plays**: the change that follows a toggle (within `ToggleMs`) when it is that node's fold (`foldOf`: its rows
  shown or hidden as one block under it, the rest the same). A first render, a scroll, a filter, an expand-all, rows
  loaded later (a lazy node's Loading row replaced) are not folds of a pressed node: instant. Why: motion is for what
  the person did and watches (styles §7).
- **One block**: the block's rows, made before it starts (nothing stands in for a row), sit in one clip at the parent's
  bottom edge and move as one; the rows below move with it, the same distance, timing and easing. Opening, they come out
  from under the parent (`--msui-motion-base`, `--msui-ease`: enter); closing, they go back under it
  (`--msui-motion-fast`, `--msui-ease-in`: exit) and are removed only after. The list keeps its height until a closing
  ends (no scroll clamp mid-way).
- **Only what shows moves**: the distance is the block's height, or to the screen's end in whole rows when the block is
  taller; rows off screen at both ends are not made. A node not on screen plays nothing.
- **Toggled back mid-way** (the same node), the fold plays back from where it is and ends as the list now is; any other
  change, or a scroll, ends it at once in its final state and goes on from there. No half state.
- Under reduced motion (the durations 0) or without Web Animations, nothing plays.

## 4. A row that may have nothing (lazily checked)

A row whose content comes from a check (a service's answer, a lazily loaded part) follows one rule, whatever the view.

- **What can be known cheaply is never offered.** A row whose applicability follows from what is already at hand (the
  entry's source and kind: an entry from a local file has no remote history) is not in the tree at all; its `when` reads
  only that. Why: a row offered and then taken away is a promise broken.
- **A runtime answer never removes the row.** What only running tells (the service lists nothing, a read is refused, the
  loaded part finds the document not covered) leaves the row where it was, `muted`, its reason its description ("Not
  available: this source has no history for this entry"), its actions (Open, the eye) disabled with the same reason as
  their tip, its body replaced by the reason, and the status line says it once. Why: a row that vanishes under the
  person's hand says nothing; a muted one says what happened and where.
- **It can be dismissed**: its ⋯ › Hide takes the row out of the view; a later load asks again (the dismissal goes with
  the document it was for).
- Two consumers, so far: an app's rows that apply only to some sources.

## 5. Move

- **Move** (`move?: TreeMove<R>`: `can(rows, target, where)` a reason or undefined, `move(rows, target, where)`, `where`
  one of `before`, `after`, `into`; `labelOf?`, `labels?`): a row pressed and dragged past the click slop (4 px) moves
  it, or the selection's shown rows when it is in it, the top-most only (a member under another member moves with it,
  never twice); a press on a row's own control (its chevron, eye, ⋯), a link or a busy line starts none. The row under
  the pointer is read from the rows each frame (its index by the content's box and the row height: a virtualised row not
  made yet is a target too), never cached; the moving rows and their subtrees are no target, and outside the viewport's
  box nothing is (a release there moves nothing). Where: a row that holds rows (`expandable` true or `'empty'`) has
  before, into and after by its quarters, an open one into for its lower half too (a line under it reads as its first
  child's place); a leaf before and after by its halves; below the last row, after the last top-level row (the end of an
  open last group is its parent's place there, not its last child's). The mark is a list reorder's (styles §8.5): the
  moving rows dimmed (`data-dragging`), a 2 px line in the accent before or after the target, a 2 px box round it for
  into (`data-drop`); a place `can` refuses has its mark struck (dashed, the muted ink, `data-drop-refused`) and its
  reason in a tip of the tooltip layer's look at the pointer, said once as it shows. A folded row rested on for 600 ms
  opens (`onToggle`, its fold played); the viewport's top and bottom 24 px scroll it, faster nearer the edge, frame by
  frame while the pointer stays (in Chromium: `_test/tree-focus.browser.ts`, by hand), and the scroll a press keeps (§1)
  is let go once the drag begins. While it drags no text is selected (`user-select: none`, the selection the press began
  dropped). A release on an accepted place is one call to `move` (the host sets the rows), and the click it makes is the
  drag's; Escape, a cancel, a lost release, the window's blur and the scope paused or ended leave the rows and clear
  every mark. Its document listeners attach once with the tree (dom §6). Touch: a finger's drag scrolls the list (the
  browser's pan, its `pointercancel` ending the press), so a touch moves rows by Move to…. Why: a file explorer's move,
  the target read each frame because the rows scroll and fold under a still pointer; a drag on a touch list is its
  scroll.
- **The keyboard's move**: Alt+↑ puts the row (or the selection's top-most shown rows) before its sibling above, Alt+↓
  after its sibling below (that sibling's subtree skipped, and a sibling that moves too passed over); at an end of its
  parent nothing moves, the key is taken (no plain arrow's move) and the focus stays; a refusal's reason is said. The
  row's menu (`onMenu`'s `more.move`, for the host to place among its rows) has Move to…: a submenu built when it opens
  (never for a menu only opened) of the rows `can` takes, each with Before, Into and After as `can` takes them ("No row
  takes it", greyed, when none does); a row's name is `labelOf(row)`, else the drawn row's label, else its key (a cheap
  read, never a row drawn for it), and names that repeat say their path (their ancestors' names, " › "); the words are
  `labels`. After a keyboard move the focus goes to the moved row once the host's rows hold it in a new place (its
  parent or its index among its siblings changed), set at once or later (a second later it no longer waits; rows changed
  with it still in its old place end the wait: the host did not move it, and nothing is said or focused), and the move
  is said then (`announce`, `labels.moved(rows, target, where)` by their names, read before the move: "Moved Page 2
  after Page 3", several "Moved 3 rows before Notes"); a drag says nothing (its marks showed it). Why: a drag is never
  the only way (WAI-ARIA), a moved row keeps the person's place, and a reader hears where a move put it.

## 6. Paint

- **Paint** (`paintToggles(container, { cell, valueOf(key), set(keys, on), keyOf?, labels? })`, exported beside the
  tree): a press on a toggle cell (`cell`, a selector: an eye's `[data-eye]`) dragged past the click slop (4 px) along
  the column sets every row crossed to the pressed row's new value (its value now, turned), drawn as it goes
  (`data-paint` on or off: ringed in the accent, an off one's icon dimmed); `set` is called once at the release (one
  step, the rows crossed in the order crossed, the pressed one first), and the release's click is the drag's. Escape
  during the drag puts them back (as a cancel, a lost release, the window's blur, the scope's end), and its release's
  click is no press. A press without a move is a press (the cell's own click). The rows crossed are read from the cells'
  boxes at each move, between the pointer's last place and this one, so a fast move skips none and rows made or scrolled
  meanwhile (a virtualised tree) are read as they are. A cell's key is its row's (`data-tree-key`, `data-key`,
  `data-id`) unless `keyOf` says; `labels.painted(count, on)` is said at the release. Its listeners attach once with the
  scope (dom §6). It takes any container: a tree's (the host's eyes), a legend's (legend §1), a plain list of `ViewRow`s
  with eyes. Why: a column of eyes set in one gesture, as layer eyes in drawing apps, in one undo step.
