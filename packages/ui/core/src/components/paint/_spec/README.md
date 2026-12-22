# Paint: the specification

`packages/ui/core/src/components/paint/`: a column of toggles set by one drag. Code comments cite its section
(`paint §1`).

| File       | What                                                                       |
| ---------- | -------------------------------------------------------------------------- |
| `paint.ts` | `paintToggles`, `PaintTogglesOptions`, `PaintLabels`, `DefaultPaintLabels` |

## 1. A column painted

- **Paint** (`paintToggles(container, { cell, valueOf(key), set(keys, on), keyOf?, labels? })`): a press on a toggle
  cell (`cell`, a selector: an eye's `[data-eye]`) dragged past the click slop (4 px) along the column sets every row
  crossed to the pressed row's new value (its value now, turned), drawn as it goes (`data-paint` on or off: ringed in
  the accent, an off one's icon dimmed); `set` is called once at the release (one step, the rows crossed in the order
  crossed, the pressed one first), and the release's click is the drag's. Escape during the drag puts them back (as a
  cancel, a lost release, the window's blur, the scope's end), and its release's click is no press. A press without a
  move is a press (the cell's own click). The rows crossed are read from the cells' boxes at each move, between the
  pointer's last place and this one, so a fast move skips none and rows made or scrolled meanwhile (a virtualised tree)
  are read as they are. A cell's key is its row's (`data-tree-key`, `data-key`, `data-id`) unless `keyOf` says;
  `labels.painted(count, on)` is said at the release. Its listeners attach once with the scope (dom §6). It takes any
  container: a tree's (the host's eyes), a legend's (legend §1), a plain list of `ViewRow`s with eyes. Why: a column of
  eyes set in one gesture, as layer eyes in drawing apps, in one undo step.
