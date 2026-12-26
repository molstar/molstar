# What floats: the specification

`packages/ui/core/src/components/popover/`: everything that floats by something else (a menu and its flyouts, a tip, a
popover, a select's list, a toolbar's menu, the command menu under its button). One rule places it, follows its anchor
and says when it ends. Code comments cite its sections (`popover §1`).

| File                          | What                                                                                |
| ----------------------------- | ----------------------------------------------------------------------------------- |
| `place.ts`                    | `placeFloat`, `sideWithRoom`, `roomOn`, `EdgeRoom`: where it goes, arithmetic alone |
| `follow.ts`                   | `followAnchor`, `onScrolled`: told when an element moves or goes                    |
| `float.ts`                    | `float(el, options)`: the contract; `floatMount`, `uiRootOf`, `scaleOf`             |
| `floating.tsx`, `popover.tsx` | `Floating`, the same as a component; `Popover`, a panel of controls in one          |
| `dismiss.ts`                  | `dismissable`: how it closes from a press or a key (shell §4, Escape)               |

## 1. The contract

- **`float(el, { anchor, gone, ... })`**, in a scope: `el` is shown in the top layer (a manual popover) and placed by
  its anchor until the scope ends. Why the top layer: a panel's clipping, an ancestor's `transform` or `contain` and the
  order of layers cannot hold it, so no wrapper outside the UI root is needed.
- **The anchor** is an element, a point (a pointer's: it stays), or a function that finds the element, asked again when
  the one it gave left the document (a row drawn anew has another button). With none in the document it ends (`gone`),
  at the start too, never in the window's corner.
- **It ends with its anchor and with its UI**: either out of the document is told once (`gone`), and whoever opened it
  closes it. Closed so with the focus in it, the focus goes to the nearest thing left around the anchor that takes one.
  Why: a menu over nothing, its keys still taken.
- **A `Popover` takes the focus**: its first control, or itself while it has none (a view still loading). Why: with the
  focus left on the button, Tab went past a panel opened by the keyboard.
- **Its root is its anchor's** (`floatMount`): the nearest `.msui-root` in the anchor's own document or shadow root (a
  root outside the shadow has no styles in it). For an anchor outside any, one is made in the body or the shadow root
  with the theme around the anchor, and taken away with it. Why: without a root there is no reset and there are no
  tokens, and a menu drew as the browser's buttons.
- **Never past the window**: `--msui-float-width` and `--msui-float-height` say the most it may be, in its own px, at
  any scale or zoom; its sheet takes the lesser of that and its own greatest width (a menu's 320, a popover's 340, a
  tip's 240).

## 2. Its place

- On the side asked (`below`, `above`, `left`, `right`), `gap` from the anchor; on the other where it does not fit and
  the other holds it; where neither does, on the roomier.
- Along the anchor by its start (the text's: right in right-to-left text; the top beside the anchor), its middle or its
  end; by the other end where the one asked would leave the window and the other would not; then moved inside.
- `EdgeRoom` (4 px) clear of the window's edges, one number for all.
- By whole px. A place between two blurs its text.
- **Beside another box, level with the anchor** (`beside`): a flyout by its menu, a row's tip by its panel. **A
  column**: its left edge and width.
- **A scaled root** (one shown by a transform, to fit a frame): drawn at the root's scale from its corner, placed by its
  drawn size. The page's `zoom` it has already, from its root.
- `settle` gives a place of the caller's own: a select's list over its field, one that keeps its side while its options
  change.

## 3. Following

- **Nothing is read while nothing moves.** The scrolls that move the anchor (its page's, a scroller's around it, in any
  shadow root), its resize and the window's say so themselves. A move with no event (its bar laid out again by what the
  menu ran, a panel sliding) is seen by an `IntersectionObserver` whose box is the anchor's own: the browser says that
  it left it. Then its box is read each frame until it stands still, and it is watched again. Where there is none, each
  frame. Why: an open menu read the layout sixty times a second for as long as it was open.
- **Out of sight it is not drawn**, and is back with its anchor: out of the window or of a scroller the anchor lay in as
  it opened, not drawn itself (`display: none`: its last place is kept), or by a floating part that is out of sight.
  Why: kept on screen, it was over what it has nothing to do with, or in the window's corner.
- **Meanwhile it keeps the focus**, what was typed in it and its keys (Escape closes it): it is clipped
  (`data-float-away`), not `hidden`, as a field scrolled out of its panel. Why: `hidden` drops the focus to the page,
  and a wheel over a panel lost a half-typed value. A menu closes instead, the focus back on its button (`away`). Ended
  meanwhile, it is unmarked: an element kept and floated again (one card for every item) is drawn.

## 4. The press that closes it

`dismissable` closes on a press outside. Where that closed a menu or a list (`tab`), `pressClosedMenu()` is true until
its click has come (a touch's comes late) or the next press. A surface that draws what it is clicked on (a canvas) asks
before its click does anything; a drag is still a drag, and a control elsewhere takes its press. Why: a person closing a
menu over a picture aimed at nothing in it, and lost their view or their selection.
