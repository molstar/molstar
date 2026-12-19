# List: the specification

`@molstar/ui/components/list/grouped-list` (`packages/ui/core/src/components/list/`): a grouped list, its groups folding
under their heads and its rows opening a body in place. Code comments cite its sections (`list §2`).

| File                      | What                                                                                                              |
| ------------------------- | ----------------------------------------------------------------------------------------------------------------- |
| `grouped-list.tsx`        | `GroupedList`, `GroupedListProps`, `ListGroup`, `ListRowView`, `GroupedListHandle`                                |
| `list-layout.ts`          | `ListLayout`: the column of heads, rows and bodies and its offsets (DOM-free)                                     |
| `parts.tsx`               | `ListHead`, `ListRow`, `FoldChevron`, `listEvents`, `HoverWriter`: a head, a row, a chevron, the list's listeners |
| `fold.ts`                 | `foldReach`, `playFold`, `foldTiming`: where a fold plays, its timing, its animations                             |
| `grouped-list.module.css` | the groups' placing, the sticking head, the rows' clip, members, lit and muted rows                               |

## 1. The list

- **Groups in, the host's.** The host gives the groups in order (`ListGroup`: a key, a label, its rows, optionally the
  count its head shows: a filter's hits of a larger whole) and a row's key and view (`ListRowView`, a `ViewRow`'s parts:
  styles §8.5). A group with no rows is not drawn. Why: a group with nothing under it has nothing to fold or read.
- **A head**: a row high (`--msui-row`, 24 px), in the label style (the muted ink), its label, its count after a gap,
  its fold chevron at the end as `Expandable`'s (one `chevron-down` turned by `aria-expanded`, −90° closed, 90° in RTL).
  A press anywhere on it folds or opens its group; Enter and Space too. A treeitem of level 1, `aria-expanded`,
  `aria-posinset` and `aria-setsize` among the drawn groups.
- **Folds**: every group open by default; the folded keys are the host's when it gives `folded` (a `State`), else the
  list's own. A fold pressed plays as a tree's (tree §3): the group's rows come out from under its head, or go back
  under it, as one block in its clip, the groups below moving the same distance (`--msui-motion-base` eased out opening,
  `--msui-motion-fast` eased in closing); a closing keeps its rows until it ends; toggled back mid-way it plays back and
  ends as the list now is; any other change, or a scroll, ends it at once. Only a fold whose head is on screen plays; a
  group closed while its head sticks (§2) scrolls back to its head, instantly. Under reduced motion, or without Web
  Animations, nothing plays. Why: motion for what the person did and watches (styles §7).
- **A row that opens in place** (`detail(record)`, the row's record as a state): its body under it, its own height,
  measured; kept while its row's key stays, a new record set into its state (a field in it keeps what was typed and its
  focus: a body made anew for a new record lost both, a row's field updating the app's record being the common case); a
  chevron at the row's end (a press on it opens or closes without pressing the row), `aria-expanded` on the row and the
  chevron turned as a head's, down while open; a head's and a row's chevron turned by their own `aria-expanded` only,
  never an element's around the list (why: a descendant rule would turn an open row's chevron under any closed element
  around it); `opens(row)` says which rows can (default every row). One row open at a time: opening one closes the
  other; `openMany` keeps each. The open keys are the host's when it gives `opened`. Why one: a list stays scannable
  with one body open (the configuration).
- **Filtered to nothing**: no group with a row shows its empty line once (`empty`, the muted ink, a row high), never a
  line per group.
- **A tree filtered** (`filterTree(roots, kidsOf, match, { keepDescendants? })`, `virtual-list/`, beside `flattenTree`):
  a node is kept when it matches or something under it is kept, so a match keeps its ancestors and the tree its places;
  with `keepDescendants` a match keeps everything under it too. Every kept node says how many of its descendants are
  kept and how many it has (`kept`, `total`: a group reads "3 of 12"). Pure, its result the roots `flattenTree` takes;
  the walk iterative (a deep tree takes no stack), a cycle not walked twice. A property test holds it: every kept node's
  ancestors kept, every match kept, the counts adding up. Why: a filtered tree keeps its places, and a group says how
  many it still holds.

## 2. The window

- **One column of two heights and bodies** (`ListLayout`): heads, rows and open bodies in order, each its height (a
  head's and a row's measured from the first laid out, a body's measured each), their offsets a prefix sum, built on a
  change of what shows (the groups, a fold, an open row, a height), never on a scroll.
- **Virtualized on `listWindow`** (virtual-list), given the column's offsets (`offsets`: each entry's top and the
  column's height) in place of rows of one height: its window and policy are every list's (ahead of a scroll at its
  speed, a jump, a screenful each way at rest, its margins in rows of the mean height), a row found by core's
  `SortedArray` search. A build sets the offsets and places the window at once (`update`), so it lays out in one pass;
  the rest window (a screenful below) makes what a fold that opens uncovers. Why not a window of its own: the policy is
  the virtual lists', one place to tune it.
- **Scroll anchoring**: a change of the column (a body measured or opened, a group folded or opened by the host, rows
  filtered) keeps the entry at the top of the view where it was, as far into it as it was (its entry gone, its group's
  head); a fold pressed by hand, whose head is on screen, keeps it already. Why: a body growing above the view, or a
  fold above it, shifted what the person was reading.
- **A group is a box as tall as its head and rows**, placed by its top (a sticky head reads its box's place in the
  layout, which a transform leaves: under a transform the heads stuck at the scroll's offset from the column's top); its
  head first in it and sticky at the top, its rows (and bodies) in a clip under the head, each placed by its transform.
  So a head sticks while its group scrolls and leaves with the group's last row, by the style alone: no frame work. A
  box is in the DOM while any of its entries is in the window, its head with it. In the DOM in screen order (what a
  screen reader walks).
- **A row keeps its element while its key and value stay**; a new value under its key makes it anew.

## 3. Selection and keys

- **The selection grammar** (selection §1) over the app's port (`selection`, a `SelectionPort<string>`): the list builds
  its `ListSelection` over the rows as shown (open groups, in order; heads are never members), since only it knows them.
  A press: alone, Shift ranges from the anchor (across groups, over no folded row), Mod toggles; Shift+↑↓ moves the
  focus to the next row that way, over heads and bodies, and ranges to it (`extendFrom`: from the anchor, else from the
  row the focus left; from a head, a click); Shift+Home and Shift+End move to the first and last row (never a head) and
  range to it the same, from a row, a head or the list itself (its focused row gone); Mod+A every shown row; Escape
  clears, and with nothing selected goes on to the next rung (keys K2), taken from the list, a head or a row itself
  only: from a body (or a control in it) or a control in a row (a trailing button) they are theirs. A Shift press
  selects no page text. A range to an end and Mod+A say their count in the list's `said` words (selection §1). The
  grammar's table (selection §1) runs against the list.
- **Drawn as the tree's** (tree §1, styles §8.5): a member the selected fill and nothing else; members next to each
  other one block, the corners square where they meet (`data-block`, written from the column: a head or an open body
  between two members breaks the run); a row lit from elsewhere (`lit`, the row `hovered` names) the lit step; the focus
  a ring inside the focused row only, hidden after a pointer press until a key. Tab into the list rings the last member
  when one is shown; a press's focus is never sent on (a press lasts until its click: a touch sends its focus after its
  pointerup). The `hovered` row is written on a pointer over a row only when it changes, cleared when its row leaves the
  rows and when the list goes, if it is still the one written.
- **In a tree's roles**: a head a treeitem of level 1, a row of level 2 with its place in its group (`aria-posinset`,
  `aria-setsize`, written as laid out: a screen reader counts the group, not the window), a row's body a treeitem of
  level 3 under it (one of one), so a tree's reading mode and keys reach it; axe passes
  (`_test/accessibility.test.tsx`). Why: a `group` among treeitems was out of the reading mode's reach, and rows without
  places were counted by the window.
- **A tree's keys** (`TreeNavigation`, dom §7) over heads, rows and bodies, in order: ↑ ↓ Home End; → opens a folded
  head or a closed row, on an open head or row goes to its first child (a row, a body); ← closes an open row or head, on
  a closed row or a body goes to its parent. A move scrolls its entry into view below the sticking head. Enter is
  `onActivate`, else the row's press; Space the press; a right-click, Shift+F10 and the menu key `onMenu`. A key on a
  control inside a body is the control's.
- **A removal says where the focus goes** (dom §7), always to a named place: a focused body closed gives the focus to
  its row; a focused row folded away (or a body with it) to its group's head; a focused row filtered out or removed (or
  a body with it) to the row now in its place in its group (the one before it when it was last), else, its group gone,
  to the list (its first entry, or the list itself when empty). A focused row or body scrolled out of the window is kept
  made where it is, its focus kept. Why: each of these left the focus on the page's body, where the keys go unheard.

## 4. Performance

- A scroll frame within the window allocates nothing, warm (`_test/grouped-list.quick.ts`, `test:perf`): the position
  offered, the frame's tick, `listWindow`'s frame over the offsets and its rest re-armed. A head's sticking is the
  style's. Why: a list of every item in a large document scrolls at the display's rate.
- **A body resized moves the offsets after it in place** (`ListLayout.resize`): no column built, no key read; a head's
  or a row's height, the groups, a fold or an open row build the column anew (about 16 ms at 100,000 rows on jsdom,
  layout included: once a person's action, not a frame's; a body resized a keystroke built it, 22.9 MB a step on jsdom,
  now 0.24 MB, the rows below placed anew). A layout keeps and clears its maps. `_test/grouped-list-dom.quick.ts` guards
  a window move and a body resize on jsdom (most of their bytes jsdom's elements and style writes).

## Configuration

| Item                      | Default               | Why                                   | Alternatives |
| ------------------------- | --------------------- | ------------------------------------- | ------------ |
| `openMany`                | off                   | one open row keeps the list scannable | on           |
| `folded`                  | the list's own, empty | groups open: what they hold shows     | the host's   |
| `empty`                   | "Nothing to show"     | generic                               | the app's    |
| `headHeight`, `rowHeight` | 24 px until measured  | `--msui-row`                          | any px       |
