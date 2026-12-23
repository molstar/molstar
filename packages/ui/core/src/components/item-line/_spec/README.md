# Item line: the specification

`packages/ui/core/src/components/item-line/`: a line of items that yields when it gets narrow (a stage's tools, a view's
head). Code comments cite its sections (`item-line §2`).

| File            | What                                                                                                |
| --------------- | --------------------------------------------------------------------------------------------------- |
| `item-line.tsx` | `ItemLine`: its blocks, buttons, content and menus                                                  |
| `line-types.ts` | `LineItem` (`LineAction`, `LineContent`), `LinePlace`, `LineBlock`, `LineMenuFace`, `ItemLineProps` |
| `line-fit.ts`   | `lineFit` (pure), `LineModel`, `DefaultLineSizes`                                                   |
| `line-parts.ts` | what a fit shows and hides, the focus handed on, an item's row                                      |

## 1. The items

- **One list, in the line's order** (`items: Items<LineItem>`: a list, a reactive one, or modules' `Contributions`). An
  item is an action (action §1: a toolbar's button, with its menu, badge and caption) or content (`view(form)`: a field,
  a selection's summary; `row()`: what it is in a menu). Nothing is drawn while no item shows. Why one list: a line of
  named segments is one app's layout; what an app calls tools, options or view are only its items.
- **An item tells where it stands and how it yields** (`LinePlace`): its `block`, its `group` in it, its `priority`, its
  `forms`, whether it is kept (`keep`), a width it goes to its menu below (`menuBelow`), what it changes form with
  (`together`: a set of tools folds at once). The order of yielding is read from the items alone, across blocks.
- **A block is a surface** its items share: `block` names it, and one that needs more than a name is in `blocks` (its
  label, its own menu, `end`: at the line's end, `rest`), whose order is the blocks'. A block of `bare` content has no
  surface; a `flat` line has none at all (a view's head), and `sizes` gives a line of other sizes than a stage's.
- **One of a set** (`choice`): a radio row in a menu, its own menu a submenu led by itself, and the line's menu wears
  the icon of the one that is on.

## 2. The fit

- **By priority, never a second line** (`lineFit`, pure): each item has forms, widest first (`full`; `min`, content at
  its least; `icon`, no words; `menu`, a row), each with its width. While the line does not fit, the item with the
  lowest priority that has a next form takes it, ties to the later item. An item without a `menu` form never leaves the
  line. A line that still does not fit is one menu beside what cannot yield. The fits are pinned at 13 widths, and any
  line by a seeded test.
- **Where a row goes**: to its block's menu where the block has one, else to the line's (`menu`, at the line's start or
  its `end`), which once it shows holds every row, so there is never a menu beside it.
- **Compact** (`compact`: a stage's): the items kept (`keep`) in their last form on the line, with the one that is `on`
  of those kept so (`keep: 'on'`: the tool in use), the rest in one menu (the block's that says `rest`, else the
  line's); with none kept, one menu. Why: a narrow line keeps what the person is doing, one press from the rest.
- **Widths are told or measured once**: an action's from its caption (`measureText`, in the line's theme, once it is in
  the page), content's by its `width`, by its own `measure`, or as it is drawn, once a resize. A refit follows a write
  or a resize, never a frame, and allocates nothing while the forms stay (`_test/item-line.quick.ts`). Why nothing
  before the line is in the page: fitted by the page's tokens, a mount's first frame was wrong. Why told where it can
  be: a line that measured what it draws would fold back and forth.
- **`stretch`** content takes the room the others leave, from its `min`.

## 3. What is drawn

- **A fit swaps what shows, never rebuilds it**: buttons, content and menus stay mounted, shown or hidden (and inert) in
  one write. `data-fit` on the line says the fit.
- **The focus is never dropped**: in a part that goes, or on a button that yields, it moves to its block's first button,
  else to a menu; from the line's menu back to the line's first. A focused item that leaves the list hands it to the
  button now at its place in its block, else the one before, else the line's first.
- **Rows are made as a menu is about to open** (the items' faces now), never while it is open; a block's named groups
  are sections under their names where it has more than one.
- **The blocks are one height with one edge**, buttons bare in them, a separator between groups, whatever stands on
  either side (it goes with its group's first item, and the fit counts it). Why: blocks of different heights and cut
  edges beside each other read as a fault.

## 4. Items that come and go

A module's items are drawn while registered: the line draws a toolbar block an item, made once for it and kept while it
stays, so an item that stays keeps its button and the focus on it. An item not `visible` is not on the line, nor is one
that names a command nobody registered: no room, no surface, no row. Whether one is on is its command's word
(`keep: 'on'`, the menu's icon). An app keeps its item objects: a new object is a new item.
