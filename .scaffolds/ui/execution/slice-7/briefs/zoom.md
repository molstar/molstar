# Lane ZOOM: a zoomable drawing

**Model**: strong. Branch `ui7/zoom`. Beside you: TABS (`components/tabs/`), TABLE (`components/table/`), SMALL;
you never edit their files.

**Why**: components design C17: an SVG drawing in a pane whose view the part owns: pan, zoom about the pointer, Fit.

**Read first**: `.scaffolds/ui/design/components.md` C17 and its Defaults; the code: `components/toolbar/` and
`components/button/` (the controls), the stage's corner controls for the look, `@molstar/core`'s `math/` (check for a
2D affine or a clamp helper before writing one).

**You own**: `components/zoom/` (new: `zoom-model.ts` DOM-free, `zoom-view.tsx`, its css, `_spec/README.md`,
`_stories/`, `_test/`, `_test/zoom.quick.ts`).

**Items**:

1. **`zoomModel`** (DOM-free): a view (centre and scale) over a box; `zoomAt(point, factor)` keeps the point under it
   (a seeded property test), clamped to `range` (default 0.1 to 8 times the fit scale); `panBy(dx, dy)`;
   `fit(bounds, box, padding)`; the view box string; the scale a state.
2. **`ZoomView`**: `children` (the SVG content), `bounds: MaybeReactive<{ x; y; width; height }>`, `range?`,
   `labels?`; owns the `<svg>`'s `viewBox`; a pointer drag on the ground pans (pointer capture); the wheel zooms about
   the pointer (`preventDefault`, passive false), a two-finger pinch too; a press that moves under 4 px stays a click
   (no pan, the click reaches the target); an element with `data-msui-grab` (or inside one) keeps its own drag; Fit at
   open and when `bounds` changes; controls (zoom out, zoom in, Fit) 24 px in the lower right corner; keys + − 0 when
   the view is focused (it is a focusable group with a label); a double-click on the ground fits; the transform
   (translation and scale) a state the drawing reads, so a drawing redrawn every frame draws under it with no view
   box write per frame (a test: a drawing that reads it at each of its frames); `range` the caller's.
3. **Quick case**: `zoom.quick.ts`, 2,000 nodes, a pan frame 0 B warm (the model and the view box write).
4. **Spec**: `components/zoom/_spec/README.md`, `## 1. The drawing`, `## Configuration`.
5. **Stories**: `Components/Zoom/Graph` (a fake graph of 200 nodes, a node with `data-msui-grab` that drags itself, a
   click on a node selects it), axe clean.
6. **Size**: an entry `packages/ui/_measure/zoom.ts` and its figure (do not edit `sizes.mjs`).

The orchestrator adds the export entries for `components/zoom/zoom-view.tsx` and `_test`: name them in the report.
