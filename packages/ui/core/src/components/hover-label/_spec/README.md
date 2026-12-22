# Hover label: the specification

`packages/ui/core/src/components/hover-label/`: what is under the pointer over a drawing, in a corner of it or beside
the pointer. Code comments cite its sections (`hover-label §1`).

| File                   | What                                                                                        |
| ---------------------- | ------------------------------------------------------------------------------------------- |
| `hover-label-model.ts` | `HoverLine`, `HoverRun`, `HoverLabelModel`, `HoverAt`: what it shows and where, no DOM (§1) |
| `hover-label.tsx`      | `HoverLabel`, `HoverFollower`, `besidePointer` (§1); `relayHover` (§2)                      |

## 1. The label

- Lines of text or runs (`code`, `sub`, `sup`, `small`, `em`, `strong`, a link's look), written by `textContent` only: a
  label never parses markup. **The first line is the title**, plain or runs (one way: no role on a line); a line of runs
  may be an `item` (indented).
- **No `role="tooltip"`**: nothing it describes is focused (a tooltip is referenced by `aria-describedby`; the canvas
  under the pointer has no element to reference it). It is plain text while shown, out of the accessibility tree while
  hidden, and not live (it changes at pointer rate). What is hovered is said the app's way (a status `announce`).
- **Where it is is the host's to say** (`placement`): `corner` and `top-right` are where the host puts it, its own
  width, and do not move.
- **Beside the pointer** (`cursor`) (`besidePointer`: right of and below it, on its other side on an axis that would
  cross its layer's edge, then kept inside the layer; never under it while it fits), one read (the layer's box, the
  label's size) and one write (two offsets as custom properties, from cached `px` strings) a frame, on `frames`; the
  layer and its box are cached, read again after the layer resizes (`observeResize`), anything scrolls (a capture
  listener on the document) or the pointer comes in; 0 B a move and its frame (`_test/hover-label.quick.ts`).
- It appears at once; an emptied label stays one frame (a fast move from one item to the next swaps its text in place,
  no blink), then fades out with its last text; a held button (a drag, a rotation) hides it at once; out of the
  accessibility tree while hidden. It shows only over what it is drawn in (its canvas) and `data-msui-hover-source` (the
  band). Its listeners are attached once, scoped.

## 2. The relay

- **The relay** (`relayHover(from, area)`): pointer moves over an element outside the label's area (a band above it, a
  pane of its own) drive the label in `area` (the element it listens on, given) as a hover source inside it does (§1):
  the last move once a frame (`requestFrameCallback`), dispatched on a hidden `data-msui-hover-source` it puts in the
  area at the first move, the leaving at once; its disposer (also its scope's, when made in one) removes the listeners,
  relays a leave and takes the source out. Why: a band in a pane of its own is outside the area's element, and its hover
  is the canvas's.
