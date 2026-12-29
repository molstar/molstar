# Draft: a view drawn smaller or larger than it is laid out

**Status: agreed 2026-12-29.** At its close it goes into the graphics scaffold's designs and `_spec/canvas.md`.

## The need

A page may lay a view out at one size and draw it at another. The case it was seen in is a **zoomable board**: many views
on one canvas, each drawn into its card's place, the places shrinking and growing with the zoom. What the canvas sizes in CSS pixels does not follow: axes, the scale
line, labels of a fixed size on screen, lines and points in pixels. In a view drawn at 12 % they keep their full size,
and the scale line is as wide as the view.

## Decision

`Canvas3D.setShownScale(scale)`, with `shownScale` to read it: the drawn size over the laid-out size, 1 by default.

- **One ratio**: the device pixels of a laid-out CSS pixel are the context's pixel ratio times the scale. That is
  `ScreenHelper.pixelRatio`, which images use already (`pixelScale`); the canvas's own frames set `pixelScale` to the
  shown scale. No second mechanism.
- **A method, not a prop**: it says where the page shows the view now, not how the view looks, so no state, snapshot or
  undo holds it. It asks for a frame where the value changed; a value that is not finite and above 0 is ignored: a place on the page
  has no size for a moment while it is laid out.
- **Of the view, not the context**: several `Canvas3D` share a context's passes and renderer, so what they hold of it is
  set at the start of each frame and each pick, never by the setter.
- **A board sets it to its zoom**, as it sets the views' places. The rule is about pixels, not about how the page zooms:
  the scale is the view's part of the buffer over its laid-out size. So it is the zoom wherever views are drawn again at
  the zoomed size, cards placed by a CSS transform included.
- **1 where the picture itself is stretched**: a canvas with a CSS transform on it keeps its buffer (`resizeCanvas` takes
  the size before the transform), and the browser shrinks the lines and labels in it with the rest. The zoom as a scale
  would shrink them twice.
- **Cheap at every step of a zoom**: it changes uniforms and the scale line, and allocates no target, compiles nothing.
  Zooming in, past 1, works alike.

## What follows it

| What | Now reads | Then |
|---|---|---|
| lines, points | `uPixelRatio`, set from `ScreenHelper.pixelRatio` | no change |
| axes and the screen layer | `ScreenHelper.pixelRatio` | no change |
| the scale line's length | the context's ratio | the view's |
| fixed-size labels and gizmos (`uCssHeight`) | the context's ratio | the view's |
| the overlay's planes | the context's ratio | the view's |
| multi-scale occlusion (`screenScale`) | 1 on the canvas | the shown scale, set each frame |
| widths of lines and points in a pick | the pick's own ratio | times the shown scale |
| a hovered bond's reach where lines are in pixels | the camera's pixel size | times the shown scale |
| the ratio told to effects with a frame | the context's ratio | the view's |

**What does not**: the size of buffers and pick targets; where the pointer is and the padding around it (the finger is as
large as ever); **levels of detail**, which go by the pixels drawn, so a small view draws less.

## Images

An image takes its scale from its height over the canvas's, which is the drawn height. The laid-out height is the drawn
one divided by the shown scale, so:

`pixelScale = frameHeight / canvasHeight × shownScale`

A screenshot is then the same whether the view is shown at 12 % or whole. The tiles' overlap uses the same laid-out
height, through one helper, or tiles would show seams in the occlusion. The image pass reads the canvas's scale at each
render, since a pass is kept between renders.

Two places need care: an image shares the canvas's overlay helper, so its camera takes the ratio from whoever draws and
keeps none; and Struct\*'s export plan works out a canvas height of its own, which has to be the laid-out one too.

**A fault this shows**: `uCssHeight` and the overlay's camera take the context's ratio in images too. So an image of twice
the canvas's height draws fixed-size labels and gizmos at half their share, while axes and lines are right. The table's
change mends it; it changes such exports, and gets a test and a changelog line of its own.

## Tests

- Quick: 1 changes no value; the scale line, `uCssHeight`, the overlay camera and occlusion's pixels at 0.12, 1 and 2;
  levels of detail unchanged by it; ignored values; not in props or a snapshot; one frame asked for a change, none for
  the same value; no target or program made over a sweep of scales.
- Quick: two views of one context at different scales, drawn and picked in turn, each with its own.
- Quick: an image's scale with the canvas at 1 and 0.12, and the tiles' reach.
- Medium, native GL and Dawn: a view drawn at half size with 0.5, against the whole view reduced by half; an image of a
  scaled view equal to one of the same view unscaled; a fixed-size label's share in an image twice as tall.

## Alternatives

- **The context's `pixelScale`**: of all its views, and it changes the buffer's resolution.
- **A prop**: saved in states, and a zoom of the page would enter the history.
- **Measured by the canvas**: a browser tells nobody of a transform, and reading the layout each frame is dear; views in
  one canvas have none to read.

## Decided

- Fixed-size labels in larger images are mended here (the maintainer).
- The board is the case the setter is for (the maintainer); a canvas that is only stretched stays at 1, by the rule above.
