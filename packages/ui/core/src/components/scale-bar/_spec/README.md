# Scale bar: the specification

`packages/ui/core/src/components/scale-bar/`: how long a length is in a picture, in the page's own type, anywhere on the
page. Code comments cite its sections (`scale-bar §1`).

| File                 | What                                                                 |
| -------------------- | -------------------------------------------------------------------- |
| `scale-bar-model.ts` | `scaleBar`: what it says and how long that is on screen, no DOM (§1) |
| `scale-bar.tsx`      | `ScaleBar`: its part (§2)                                            |

## 1. What it says

- **It is told one number**, how much a CSS pixel is in the caller's unit (`perPixel`, a state; `undefined`: nothing to
  measure), and puts it in the caller's words (`format`). It knows no camera, no picture and no unit. Why: a map, a
  sequence and a molecule each measure a pixel their own way, and a bar that asked would ask each frame.
- The length is the largest of 1, 2, 5 × 10ⁿ that fits (`niceValue`, `@molstar/core/math/misc`), in `maxWidth` (120) or
  the room it has if that is less; with less room than `minWidth` (60), none.
- The width is in whole px: a zoom too small to see writes nothing. In a zoom the model makes no object, a few boxed
  numbers at most (`_test/scale-bar.quick.ts`), and turning the camera tells it nothing; the words are made only as the
  value changes.

## 2. The part

- The words over a thin line (1 px) with a tick at each end, in the text's color, centred on it. Why thin: it is read,
  not looked at; a heavy bar competes with the picture. `role="img"`, named by `label` ("Scale") and the words; not live
  (it changes at the pointer's rate) and no pointer.
- **It takes `maxWidth` whatever it says** (less where its parent has less, `align` in it): what is beside it never
  moves as the picture is zoomed. With nothing to measure it takes none.
- **Over a picture** its words and line have a halo of `--msui-scale-bar-edge` (none by default; a stage gives its
  canvas's color): a solid pixel all round, then a soft one. Why solid: a soft one alone lets the picture's color
  through between thin strokes.
- Where it is is the host's: a row, a toolbar, a panel.
