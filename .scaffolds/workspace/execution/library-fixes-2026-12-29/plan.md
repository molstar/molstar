# Plan: library-fixes-2026-12-29

Faults, and waste of time and memory, found by reading and measuring the library while trajectories play and labels come
and go, and one feature: a view drawn at another size than it is laid out. Each piece is a general improvement of its
package with its own tests, a review and a commit.

**Status: agreed 2026-12-29.** What was decided is at the end.

## Done when

- Each fault below has a test that fails before its fix and passes after it.
- Labels in any mix of fonts share one glyph texture a context, sized by the glyphs drawn ([draft](drafts/font-atlas.md)).
- A view drawn at any scale looks like the whole view at that scale, and so does an image of it
  ([draft](drafts/shown-scale.md)).
- The quick and medium lanes pass; what draws passes on native GL and on WebGPU (Dawn).

## Faults

"Shown": reproduced by a run. "Read": follows from the code, reproduced first in its lane.

### Vertices written at the draw, triangles at the update (graphics, WebGPU; read)

- **Now**: a render item's `update` writes its indices and takes its draw count, but its vertex buffers are written by the
  next draw (`getVertexBuffer`). A frame drawn after the value cells change and before the scene updates joins new
  vertices with old triangles: a cartoon whose secondary structure changed is torn for that frame.
- **Fix**: `update` also writes the vertex buffers that exist and whose cells changed. A draw only creates a buffer never
  written, and never rewrites one. Buffers the GPU writes are bound as now.
- **Check in the lane**: a range moved by `update` invalidates recorded draws, as an index range does; interleaved slots;
  queue writes against commands recorded and not submitted.
- **Test**: change positions and elements, draw between the cells' change and the update: the old geometry, whole.

### A stale canvas texture copied (graphics, WebGPU; read)

- **Now**: with `setPreserveDrawingBuffer`, each submission copies the canvas's texture until a `setTimeout` clears it. The
  timer can run after the next frame begins; that frame's first submission then copies a destroyed texture and the
  browser drops the whole submission. A resting view keeps an old image.
- **Fix**: no timer. A submission saves the canvas only if it holds commands that draw into the canvas, noted where a pass
  targets the drawing buffer.
- **Test**: a stub canvas giving a new texture a frame, the timers held: no submission names an earlier frame's texture;
  the image is kept across frames.

### XTC reads what is not a whole frame (io; shown; `[5.x]`)

- **Now**: the magic number is never read (a wrong one gives frames), and the `DataView` has no end, so a file that is a view
  of a larger buffer reads past itself into its neighbour. Sizes are trusted: a negative compressed size moves the
  offset back, so the loop may not end.
- **Fix**: check the magic number, the atom count, the sizes and the smallest index, and that the frame lies in the data,
  before decoding it. A bad first frame is an error. A last frame cut short (a run that was stopped) is left out, with a
  warning. A bad frame in the middle is an error. The offset only moves forward.
- **Large systems**: the newer magic number, 2023, has a 64-bit compressed size: read it, checked against the format's
  source first.
- **Same review**: TRR also skips its magic number; the same checks if a test shows the same fault.
- **Then faster decoding**, investigated: the time a frame goes to is measured first, on frames made by an encoder in the
  test; a faster decoder lands as a commit of its own only if it gives the same numbers, bit for bit, and a gain worth
  its code. The checks stay apart, so they can go to 5.x alone.
- **Test**: small files made in the test: wrong magic, cut at every byte of the last frame, a view in a larger buffer, a
  negative size, compressed frames against known numbers.

### DCD cell angles in the wrong order (model; shown; `[5.x]`)

- **Now**: the file holds A, γ, B, β, α, C; the angles go to the cell as γ, β, α. A cell of 80°, 95°, 110° comes out as
  110°, 95°, 80°, in degrees and as cosines alike. Cells with α = γ hide it.
- **Fix**: α, β, γ in both branches. The basis branch is right and stays.
- **Test**: a cell of three different angles, in degrees and as cosines, and 0 read as 90°.

### Pointer off in a scaled Seq\* view (seq/viewer; read)

- **Now**: the canvas, the navigator, the header's gestures and its menu each take `clientX - rect.left` as local px. Under
  a CSS transform the rect is scaled and local px are not, so the residue found is not the one pointed at.
- **Fix**: one function from a client point to a local one, dividing by the shown scale (`rect.width / offsetWidth`, 1
  where there is no size), used by all four and by the lens and hover card, which measure on their own.
- **Test**: the function at scales 0.5, 1 and 2, and one pick through a scaled container.

### Pointer off in a canvas with a CSS transform (core; read)

- **Now**: `InputObserver` has the same fault: the point is taken from the transformed rect, the size from `clientWidth`,
  which is not. In a canvas shown at half size by a transform, a pick lands at half the distance from its corner.
- **Fix**: the same function as Seq\*'s, so it stands in `@molstar/core`, for the pointer and for whether it is inside. A
  canvas without a transform has scale 1 and nothing changes, a board drawn on one canvas included.
- **Test**: the pointer, the drag and the inside test on an element at 0.5, 1 and 2.

### The wheel stops over a view in a band (ui; read)

- **Now**: a scroll area has `overscroll-behavior: contain`. A band's view has one inside the band's own, so with nothing to
  scroll in the inner one the wheel moves neither.
- **Fix**: the pattern exists: `ScrollArea`'s `data-chain` lets the wheel through. The view frame sets it when placed in a
  band; no new CSS rule.
- **Test**: the attribute in a band and not elsewhere; the wheel itself tried in a browser, with a story.

### A late `Canvas3D` draws nothing until a resize (graphics; read)

- **Now**: the passes take the drawing buffer's size when the context is made. If the canvas is sized after that and before
  `Canvas3D.create`, its viewport is synced but the passes are not.
- **Fix**: `create` updates the passes' size before it syncs the viewport; no work where the size is the same.
- **Test**: a context at 300 × 150, the canvas sized, a `Canvas3D` made: targets of the new size with no `handleResize`.

### The workspace check reads Python environments (scripts; read)

- **Now**: the check's walk enters `.venv`, whose packages it reports as missing from the inventory.
- **Fix**: skip `.venv` in both of its walks.

### Looked at, no fault

- PyMOL's `//A/45/CA` reads A as the **segment**, 45 as the chain and CA as the residue. That is PyMOL's own order
  (`/object/segment/chain/residue/atom`); three slashes give chain A. The test list gains both forms, so it stays so.

## Time and memory

### One glyph texture for all labels

Designed in [drafts/font-atlas.md](drafts/font-atlas.md).

### Arrays made for each vertex write (graphics; measure first)

- **Now**: segmented vertices of an interleaved slot are flattened, then interleaved, into new arrays at each write.
- **Plan**: measure the allocation a frame on both backends. If it shows, compose straight into one array the context
  keeps, with a limit on its size; queue writes copy, so it is free again at once.
- **After** the vertex-write fix: same lines. **Test**: an allocation case in the package's opt-in tier.

### Whole frames kept by count, not size (model)

- **Now**: 16 frames made whole are kept a topology, whatever their size: 16 × 12 bytes × atoms, more with several modes.
- **Plan**: keep as many as a budget of atoms allows, counting each mode's frame, from 2 to 16. Budget: 400,000 atoms by
  default (about 5 MB of coordinates), **configurable** by the app; up to 25,000 atoms nothing changes.
- **Cost**: going back and forth over more frames than are kept in a large system makes them whole again.

### Components of an atom list made again each frame (engine)

- **Now**: a component from a bundle is built anew for each trajectory frame, with its bonds between units, though a list of
  atoms does not depend on coordinates. A static component is remapped to the frame's model instead.
- **Plan**: bundles take the same path under the same conditions (same hierarchy and operators, no dynamic bonds), one
  helper for both. Components from expressions stay as they are: they may ask about coordinates.
- **Test**: the remapped component equals one built anew, bonds included; not remapped with dynamic bonds, a moved
  operator, a changed list, or frames that bring other bonds.

## Feature: the shown scale (graphics)

`Canvas3D.setShownScale(scale)`: what is sized in CSS pixels follows the size a view is drawn at, on the canvas and in
images. Designed in [drafts/shown-scale.md](drafts/shown-scale.md). It also mends fixed-size labels in images larger than
the canvas.

## Lanes and order

Each lane: a failing test, the fix, a fresh review, its spec section and changelog entry, a commit.

1. **Small** (one lane): DCD, the Python environments, PyMOL's test cases, the late `Canvas3D`.
2. **XTC** (one lane).
3. **WebGPU** (one lane, in order): vertex writes, the canvas texture, then the arrays if measured.
4. **UI** (one lane): the two pointers, the band's wheel.
5. **Trajectories** (one lane): frames kept, bundle components.
6. **Shown scale** (one lane, design agreed first): after 1, as both touch `Canvas3D`.
7. **Font atlas** (core lane, design agreed first): after 3, as both touch WebGPU's render item.

Lanes 1, 2, 3, 4 and 5 touch different files and may run beside each other. Three pull requests: lanes 1 to 5,
the shown scale, and the atlas.

## Decided

The maintainer, 2026-12-29: the atlas and the shown scale as designed; the frame budget 400,000 atoms and configurable;
XTC's checks now and faster decoding investigated too; fixed-size labels in larger images mended with the shown scale;
other features (playback bar marks, matrix row highlights, the command menu's place) stay out.
