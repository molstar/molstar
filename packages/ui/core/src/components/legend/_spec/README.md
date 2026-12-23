# Legend: the specification

`packages/ui/core/src/components/legend/`: a key to the marks a view draws (a color per class, a ramp per scale) that
acts on what it lists when the app asks it to. Code comments cite its sections (`legend §1`).

| File                | What                                                                                                                     |
| ------------------- | ------------------------------------------------------------------------------------------------------------------------ |
| `legend.tsx`        | `Legend`, `LegendItem`, `LegendRamp`, `LegendMenuOpen` (§1, §2)                                                          |
| `color-legend.tsx`  | `LegendView`, `legendRamp`: a Mol\* table or scale legend as these entries and ramps (a form's help draws it: params §1) |
| `legend.module.css` | its look: entries on one label column, the glyphs, its size (§2)                                                         |

## 1. Entries

- **A key by default**: a title (a button that folds the legend to it, `aria-expanded`, its chevron saying which; the
  fold the host's `folded` state, else its own), an entry per item (a mark in an icon slot, then its label: the labels
  in one column whatever the glyph), a ramp per scale (its caption, a gradient named "lo to hi", its two ends). An entry
  with none of the acting props below is a plain key: no control, no Tab stop, no role. The entries are the legend's own
  children, so a host's grid can lay them out (a form's two columns). Why: most legends only say what a color means.
- **Counts** (`LegendItem.count`): a number beside the entry's label: a muted figure, tabular and right-aligned on the
  entry's trailing column (before the ⋯ and the eye), in `formatCount`'s short form ("24.5K"), the exact count
  ("24,512") in its tip and, on an acting entry, after its label in its name. Why: a legend of classes says how many
  each holds without a second column drawn by the app; the short form keeps the column narrow and the tip keeps the
  truth.
- **An entry acts when the app passes the props for it**, each by the entry's `id` (default its label). Ids are unique
  within a legend: entries sharing one (a label repeated, no `id`) act as one, and an acting legend says so once
  (`console.warn`). Why not a position added to the label: the app keys `shown` and `selected` by ids it knows.
  - `shown` with `toggle(id)`: an **eye** at the entry's end, a toggle of one name, "Visibility of <label>", pressed
    while the entry shows: `aria-pressed` alone carries the state (`data-eye`: no pressed look, its icon says it, styles
    §10). Why one name: a name that flipped with the state ("Hide"/"Show") was read as the action and the state at once,
    and a voice user's words stopped matching it after a press. A hidden entry's eye is a state of the entry
    (`rowState`): it shows while idle; a shown one's on the entry's hover or focus, as a row's actions (styles §8.5). A
    hidden entry (`data-legend-hidden`) draws its mark and label in the muted ink, over a selected one's accent (the
    color is set on the mark's slot, so the entry's rule can set the mark's own). Why: a hidden entry reads hidden at a
    glance, as a hidden layer does, not only by its eye.
  - **Paint**: the eyes are a column painted by a drag (`paintToggles`, paint §1): a press on an eye dragged along the
    column sets each entry crossed to the pressed entry's new value, drawn as it goes; at the release
    `setShown(ids, show)` is called once with the entries crossed (one step), or without it `toggle` once for each entry
    crossed whose state changes; Escape puts them back; said "Shown: n" or "Hidden: n". Why one call: an app's undo
    takes the drag as one step.
  - `selected` with `select(id)`: the **label a button** that selects; the selected entry is `aria-current`, its label
    bold in the accent.
  - `menu(id, anchor, { keyboard, onClose })`: a **⋯** per entry on hover (`aria-haspopup="menu"`, its click never
    selects) and the entry's right-click open the app's menu on the anchor (the ⋯, else the entry); the menu is the
    app's rows (context-menu §3: a thing's one menu by its kind). The app returns the menu's close and calls `onClose`
    when it closes. Why the app's: what an entry can do (show only this, recolor, find) is the app's domain.
  - `header`: a node under the title, folded with the entries: what the legend answers, a choice of question. Made once
    and kept (hidden while folded), never drawn again.
- **Keys**: the acting entries are one Tab stop (`rovingFocus`, vertical, stopping at the ends; ↑ ↓ Home End), each a
  `group` named by its label, the controls inside out of the Tab order. On an entry, Enter selects, Space shows or hides
  (its eye), the menu key and Shift+F10 open its menu (`keyboard: true`, its first row ringed). A key's click on ⋯ is
  the keyboard's too. A control inside focused by a press gives the focus to its entry, so the keys are the entry's
  wherever the focus is in it (Space on a pressed label shows or hides; it never presses the label). Why: the list's
  keys (styles §10), one stop so a legend of many entries is not many Tab presses.
- **Entries changing under an open menu close it** (the app's close), and the focus goes to the entry in its place: the
  same entry if it stays, else the one now at its place, else the last, else the title, else the legend itself; only
  when the focus is lost (on the page's body or a removed element), never taken from where the person moved it. A menu
  closed before (`onClose`) is not closed again; the focus is no sign a menu closed (one may leave it in the legend, the
  arrows moving it). Why: a menu on an entry that is gone acts on nothing, and its close left the focus on the body (dom
  §7).

## 2. Marks and size

- **Glyphs**: `swatch` (a 12 px square, the default), `dot` (8 px), `line` (a slot wide, 4 px), `outline` (a square's 2
  px ring in the color: a boundary, an unfilled class) and `hatched` (the color's diagonal stripes, edged in it: "not
  stated", a value no source gives). A `null` color is the quiet ink (an empty mark; an outline's or hatching's ink).
  Why a pattern for "not stated": a lighter fill reads as one more class.
- **A plain legend is sized and takes the pointer as its host says** (a key: none of `shown`, `selected`, `menu`,
  `header`): its content's width, no height bound, no scroller (so no Tab stop of its own), only its title taking the
  pointer. Why: a key over a canvas leaves the canvas its hover and picks; the host knows its slot.
- **An acting legend** (any of them) is bounded: its **width** between `--msui-legend-min` (180 px) and
  `--msui-legend-max` (240 px), read with those defaults (a host sets either: a narrow slot, a form's full width); its
  **height** by `--msui-legend-max-height`, default `100%` of its slot, which bounds it only where the slot has a height
  (a corner of auto height over a canvas grows with it: the host sets the token), scrolling past it (`ScrollArea`, its
  bar in a gutter). A legend in a host's subgrid takes the grid's width (a subgrid ignores its own bounds). Its controls
  take the pointer (the entries, for their right-click too; the header; the title), its box the host's way. A unit of
  padding inside the scroller, given back by a negative margin, keeps its title's and entries' focus rings whole; its
  footprint and its text's place are unchanged. Why: a label and its mark read at every width, a long label cut rather
  than widening the legend over the canvas, and many entries scroll rather than run off the slot.
- **A long label** is cut (styles §10) and shows its whole text on hover (`data-tip-overflow`: the tooltip layer, only
  while cut); the title too.

## Configuration

| Item                                     | Default      | Why                                      | Alternatives |
| ---------------------------------------- | ------------ | ---------------------------------------- | ------------ |
| `--msui-legend-min`, `--msui-legend-max` | 180, 240 px  | a label and its mark at every width      | any px       |
| `--msui-legend-max-height`               | 100%         | the slot's height, where it has one      | any length   |
| Acting props                             | none (a key) | most legends only say what a color means | the app's    |
| The ⋯ and a shown entry's eye            | on hover     | a legend reads as its key when idle      | none         |
