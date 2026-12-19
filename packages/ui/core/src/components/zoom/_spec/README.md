# Zoom: the specification

`packages/ui/core/src/components/zoom/`: an SVG drawing in a pane whose view the part owns: pan, zoom about the pointer,
Fit (a graph, a map, a diagram). Code comments cite its sections (`zoom §1`).

| File            | What                                                                                              |
| --------------- | ------------------------------------------------------------------------------------------------- |
| `zoom-model.ts` | `zoomModel`, `ZoomModel`, `ZoomTransform`, `ZoomRect`, `ZoomRange`, `DefaultZoomRange` (DOM-free) |
| `zoom-view.tsx` | `ZoomView`, `ZoomLabels`, `DefaultZoomLabels`, `ZoomClickSlop`, `ZoomStep`                        |

## 1. The drawing

- **The model** (`zoomModel({ range? })`, DOM-free): a translation and a scale over a box (`transform`: a drawing's
  point `p` is at `p · k + (x, y)` in the box's pixels); `zoomAt(point, factor)` keeps the drawing's point under `point`
  (a seeded property test), the scale clamped to `range` times the fit scale; `zoomBy` about the box's centre;
  `panBy(dx, dy)`; `fit(bounds, box?, padding?)` centres the bounds at the largest scale that fits (that scale is the
  fit scale), and waits for a box when it has none (the first `resize` fits); bounds not finite or of a negative size
  (an empty drawing) are ignored, the transform kept (a first fit centres the origin at scale 1); `resize` keeps the
  centre and the scale, and a box back from empty (a pane folded, a tab hidden) keeps the view: only a waiting fit fits
  then; a smaller box (a lower fit scale) and a new `range` clamp the scale about the centre, so a zoom in never zooms
  out; `viewBox()` the attribute's string, `writeViewBox(rect)` its numbers into an `SVGRect`. Why DOM-free: the math is
  tested alone, and a headless host pans the same.
- **The transform is a state the drawing reads**: `transform` is told at every change, its value the model's one record
  changed in place, and `scale` is told only when the scale changes (what a fixed-size label or radius follows). So a
  drawing redrawn every frame (a live simulation) reads it at its frames, and the view writes the view box only when the
  view changes, never per frame of the drawing. Why in place: a pan frame allocates nothing (`_test/zoom.quick.ts`, 0 B
  warm over 2,000 nodes); read the fields when told, copy to keep.
- **The view box is the view's** (`ZoomView`): the `<svg>` holds `children` (the drawing, in its own units) and the view
  writes its `viewBox`: the attribute once, then its numbers in `viewBox.baseVal` (no string a pan frame). Why the view
  box, not a transform on a group: the drawing's own nodes are never touched by a pan. The view fills its host's box (in
  a flex host it grows to it: an SVG's default 300 px never sizes it).
- **Pointers**: a press on the ground (anything in the drawing outside a `data-msui-grab` element) that moves 4 px or
  more pans from the press, the pointer captured from there; one that moves less stays a click (no capture, no pan: the
  click reaches its target); the click a pan's release makes goes nowhere (every press drops a swallow left over; a
  keyboard's click, `detail` 0, is never swallowed). Two fingers pinch: the scale by their spread, about their middle,
  which pans too; a finger lifted, the one left pans on from where it is (no jump). A press on or in a `data-msui-grab`
  element is its own (a node dragged). The wheel zooms about the pointer (its default prevented: a listener that is not
  passive; at the range's limit, where it would not change the scale, it is left to the page, which scrolls; lines and
  pages as pixels, a touchpad's pinch, `ctrlKey`, faster). A press after a lost release starts afresh. Why the capture
  only past the slop: a captured press sends its click to the `<svg>`, not to the node pressed.
- **Fit**: at open (the box's first size), when `bounds` (a state) changes, on the Fit control, on `0` and on a
  double-click on the ground (one whose default the drawing prevented, or on a grab, is the drawing's). A person's
  gesture is never undone but by Fit: once they pan or zoom, a change of `bounds` fits no more until Fit (or the next
  open). `bounds` changes only when the content's extent does: a live drawing passes its extent when it settles, or fits
  on demand (`model.fit`), never per frame. Why: a view refitted under a person's hand loses their place.
- **Keys and controls**: the view is a focusable group named `labels.drawing`; while it has the focus `+` (`=`) zooms
  in, `−` (`-`) out, by `ZoomStep` (1.5) about the centre, `0` fits; with Ctrl, ⌘ or Alt, or in a field, a key is not
  its. The controls (zoom out, zoom in, Fit) are 24 px ghost buttons on one raised block in its lower right corner, each
  naming its key (`aria-keyshortcuts`: `Plus`, ARIA's name for the key, `+` being its separator; `-`; `0`); a press on a
  control leaves the focus where it was (its `mousedown` and `pointerdown` default prevented), so the drawing keeps its
  keys.
- **Composed by the caller**: `model` when the drawing reads the transform or the caller moves the view (none: the
  view's own); `range` the caller's (set on the model); `labels` the words. The drawing's labels at a fixed size are the
  drawing's: it divides by `scale` and shows them where they fit (the story's graph does).

## Configuration

| Item           | Default                | Why                                      | Alternatives      |
| -------------- | ---------------------- | ---------------------------------------- | ----------------- |
| `range`        | 0.1 to 8 times the fit | far enough out to place it, in to a node | the caller's      |
| Fit padding    | 16 px a side           | the content clear of the edge            | `fit`'s `padding` |
| The click slop | 4 px                   | the pointer's                            | none              |
| A step         | 1.5 times              | a few presses from fit to a node         | none              |
| Controls       | lower right, 24 px     | out of a drawing's way, a row's height   | none              |
| `labels`       | English                | generic                                  | the app's         |
