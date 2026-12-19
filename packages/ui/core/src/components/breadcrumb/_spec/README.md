# Breadcrumb: the specification

`packages/ui/core/src/components/breadcrumb/`: a path's steps as one line of buttons (a pick's path, selection §2; a
place in a document). Code comments cite its sections (`breadcrumb §1`).

| File             | What                                                                                     |
| ---------------- | ---------------------------------------------------------------------------------------- |
| `breadcrumb.tsx` | `Breadcrumb`, `BreadcrumbStep`, `BreadcrumbLabels`, `cutToFit`, `BreadcrumbCut` (§1, §2) |

## 1. The view

- **A `nav` of the steps** (`steps`, a state or a list of `{ id, label }`: a `PickStep` is one), each a button that
  calls the app's `go(step)`; the last is the current one (`aria-current="page"`, the text's ink; the others muted). A
  chevron between steps, hidden from readers. Buttons a row high (24 px, `--msui-row`), or their host's button height
  where it sets one (`--msui-button-height`: the toolbar line's 28, so a path there is as high as the buttons beside
  it). Why the app's `go`: where a step leads (a pick at that depth, a place) is the app's; the breadcrumb only says
  which was pressed.
- **One line that cuts**: it never wraps (`overflow: clip`). A step keeps its width (`flex: none`), so the line
  overflows and the overflow is what cuts it; only the last step shrinks, its label cut with an ellipsis; every label is
  whole on hover (`data-tip`). Why: steps that shrank on their own read "…" each before any was hidden. When the line
  does not fit, steps are hidden from the middle behind an ellipsis button (`…`, named `labels.more(n)`, the hidden
  labels on hover) whose menu (`openContextMenu`) lists them; a pick there calls `go`. The first and the last steps
  always show. Why the middle: the root says where the path starts and the last where it is; the steps between are what
  a person needs least at a glance.
- **The focus stays on the line**: a step's button, its chevron and the ellipsis are kept by the step's id, made once
  and never moved while they stay (a fit or a new path adds and removes around them), so a pressed step that stays (it
  becomes the last) keeps its element and the focus. A focused step that moves (the steps reordered) gets the focus
  back; a focused step removed (a widen dropping the last steps) gives the focus to the new last step. Why: a step
  pressed by Enter left the focus on the page's body, and the path's keys (widen, narrow) then had no target.
- **Words** through `labels` (`BreadcrumbLabels`: `path`, the nav's name; `more(n)`), `DefaultBreadcrumbLabels` English.

## 2. Fitting

- **`cutToFit(count, fits)`** (pure): nothing hidden while the line fits, else a run around the middle one step more at
  a time (`from = 1 + ⌊(count − 2 − n) / 2⌋`), until `fits(cut)` says yes; the widest cut (all but the first and the
  last) when nothing fits; a path of two or fewer steps is never cut (their labels cut instead). `fits` lays the cut out
  and measures (`scrollWidth` against `clientWidth`, a pixel of slack).
- **When**: once connected (a microtask after it is made), when the steps change, and when its own width or its slot's
  changes (`observeResize` on both). It fills its slot (`flex: 1 1 auto`, `min-width: 0`). Why the slot too: a nav sized
  by its content never sees the room its slot gains. Laid out before it is connected with nothing hidden. Why measured,
  not estimated: labels are the app's and the font is the theme's.

## Configuration

| Item          | Default       | Why                               | Alternatives |
| ------------- | ------------- | --------------------------------- | ------------ |
| Button height | a row (24 px) | the list rows' rhythm             | none         |
| Separator     | a chevron     | a path read left to right         | none         |
| What is cut   | the middle    | the root and the current one kept | none         |
| `labels`      | English       | generic                           | the app's    |
