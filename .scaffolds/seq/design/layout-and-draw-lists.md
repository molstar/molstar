# Layout and draw lists

## Intent

The second review found no layer-type contract, no layout interface and a draw-list format named only by its primitive
kinds: no units, passes, clips, text model, hit-test index, recording format or buffer layout, and nothing about colors
and fonts without CSS. The first slice's step 3 needs all of them. This design gives the contracts; the numbers are
settled on the slice.

## Decision

### The layer-type contract (a handful of members)

```ts
interface LayerType<P, Prep, Lay> {
  readonly name: string;                         // 'letters', 'ranges', 'values'
  readonly fallback?: string;                    // the layer type a target without this one draws
  prepare(layer: ResolvedLayer<P>, model: StaticModel): Prep;                       // tier 1, cached by hash
  layout(prep: Prep, ctx: LayoutContext, data: StoreReader, overlay: Overlay, prev?: Lay): Lay;  // per viewport, into prev's buffers
  draw(lay: Lay, pass: Pass, out: DrawLists, emphasis?: Emphasis): void;
  hit(lay: Lay, x: number, y: number): Hit | undefined;
  legend?(lay: Lay): LegendSpec | undefined;
}
```

- Built-ins are written to it, as extensions will be ([extensibility.md](extensibility.md)); the previous
  implementation's more than 25 optional members are not carried over.
- `LayoutContext` holds the track's box, the axis transform (positions to x, with pieces and layout maps), the device
  pixel ratio, the density thresholds, the token table and the text measurer.
- **`prev` is the layer's last layout**, passed as an argument: the layer reuses its buffers and keeps its lanes. Why:
  an argument keeps the layer type stateless and the call pure; a state object in the context would hide what a layout
  reads.
- **Emphasis reaches `draw` as an argument**: selection and cursor over a section's band (its tracks and the gaps
  between them; or per track, `emphasis.selectionShape: 'tracks'`; the author's look, second slice), hover per layer (the hit decides its granularity). Why: the emphasis passes redraw without a layout.

- **One window per leading section** (settled by [layouts.md](layouts.md)): the frame's input carries a viewport per
  section (`FrameInput.viewports`, by section address), the one viewport record `{ start, end, top, width, pending,
  scale?, bands?, y? }`: `top` the section's vertical scroll, a new input of the layout and of its key; `bands` a band's
  own scroll and row zoom (`bandTop`, `rowScale`, read by its layer as `ctx.bandTop` and `ctx.rowScale`); `y` a grid's
  second axis. Follow reads the leader's viewport, not its transform.
- **Projected hover** (open in the first slice, built in the second): the emphasis carries `projected` (the hover's and
  the selection's projections, and the hover's own section), drawn in the `hover` and `selection` passes in their own
  look at `emphasis.projected` (0.5), on every section but the hover's own.

### The layout interface (internal)

A section layout (tracks, text, rings, dot plots) takes a section of the resolved view, the configuration and a size,
and gives the axis transform per block, each track's box, and the order of its layers; it calls the layer types. It is
internal until an outside application needs one ([ux-foundations.md](ux-foundations.md)). Its shape is
[layouts.md](layouts.md)'s: a layout cuts a section into straight strips (an axis transform, a stack of bands, a warp to
the page), a layer is laid out and hit per strip, and placement's inverse is hit-testing; the key is kept per section.
The legend member becomes `Legend` data derived from a layer's resolved channel ([themes.md](themes.md)).

### Draw lists

- **Units**: CSS pixels, origin top left. The layout snaps cell edges to the device grid it is given (the device pixel
  ratio is in the context), so backends draw what they get.
- **Passes**, each its own list, drawn in order: `background`, `data`, `highlight`, `selection`, `hover`, `cursor`,
  `labels`. Item labels (a range's name inside its mark) are drawn in `labels`, not `data`, so a label is never under
  another layer's emphasis. Selection's tint is drawn over the data (ux-foundations.md, section 6, and its open
  question). The Canvas2D backend draws `background` and `data` on a base canvas, the emphasis passes on an overlay
  canvas above it and `labels` on a third above that (SVG writes the same order; a test compares the two), so a hover redraws only the overlay (the 2 ms target, [performance.md](performance.md)). SVG writes them as
  groups in order.
- **Primitives**, each a struct of arrays in growable typed arrays reused frame to frame (nothing allocated once warm):
  - `rect`: x, y, w, h, fill, stroke, corner (`square`, or `squircle` with a radius and a mask of which ends are round:
    a mark cut at one end needs a square cut end);
  - `path`: commands and points in a shared `Float32Array` (move, line, cubic, close), fill, stroke, dash;
  - `glyphs`: a run of single letters in one font, an x per letter, one y, a color per letter or one for the run;
  - `text`: a string from an interned table, x, y, anchor, font, color, a maximum width (faded past it, never
    ellipsized, as `@molstar/ui`'s rule);
  - `image`: RGBA bytes with a width and height, for dense matrices and grids;
  - `clip` push and pop, by rect.
- **Reused buffers are compared against fresh ones**: every buffer reused across frames has a test that lays the same
  input out twice and compares the lists, once into fresh buffers and once into buffers warmed by a different, smaller
  input. Why: reuse is what lets a pure layout allocate nothing, and its bugs (a buffer that grows mid-layout without
  copying what it held) never show on small inputs into fresh buffers; purity by contract is then a test.
- **One squircle curve**: defined once as a path (`squirclePath`, each corner a cubic on the quartic superellipse
  |x|⁴ + |y|⁴ = 1) that every backend draws, so Canvas2D and SVG agree.
- **Colors** are 32-bit RGBA in the lists; a theme resolves to them through the token table.
- **The recording backend** writes one line per primitive, pass by pass, numbers rounded to two decimals
  (`rect 10 20 5.5 16 #ff0000ff squircle 3`): the format of the few committed records ([testing.md](testing.md)).

### Hit-testing

- Each layer's layout keeps a hit index: cells by arithmetic on the axis transform; items by an interval index of their
  drawn extents per lane, with lanes' y bands; marks larger than their cell by their drawn box (EC-123).
- **Every drawn mark has a hit box** (the second slice, lane U): a `ranges` layer indexes each item's own marks (every
  lane, every piece), so a run merged at `bars` from several items is hit by the item under the point.
- A hit is `{ layer, section, element?, extent?, hull?, position?, system }`: an element key (`{ owner, key }`) with its
  `extent` (a Location on the data's system) and its `hull` (its pieces on the section's system: what a focus on it
  shows), or a position on the section's system; the viewer's hit type extends it
  with a `target` (the kind of thing hit) and turns it into hover and selection
  ([viewer-models.md](viewer-models.md)).
- **An item's key** is its `id`, else its `row` (a null `id` falls back to `row`), else its tile and index; never its
  extent. A key and start seen in an earlier tile is that range again and is not drawn twice; a key repeated with
  another start, in the same tile or a later one, is another piece of one item (an inline wrapped row, the exons of a
  transcript), so readers dedupe by key and start across tiles only.

### Layer behavior past the lanes and below a pixel

- **Overflow** (`ranges.overflow`, default `extra-lanes`): only the items past the lanes collapse into a density row in
  the last lane, the rest drawn as items; `layer` makes the whole layer the density strip. Why: the lanes that fit keep
  their items readable.
- **Values aggregate** (`values.aggregate`, default `minmax`) the positions of a device column into its minimum and
  maximum, so negative extremes show; `max` takes the maximum alone.
- **`query` layers** read the whole annotation they start at; filtering belongs to the query sublanguage's slice.

### Stable lanes while data streams

- Lanes are assigned by item key and kept while the item is in view (sticky lanes); a new item takes the first lane free
  over its extent; lanes are repacked only when the view settles and the lanes have become sparse. Why: items must not
  jump when a neighboring region arrives.

### Colors without CSS

- **A token table** (`SeqTokens`: every `--seq-*` data token and the `--msui-*` tokens the draw lists use, resolved to
  colors) is part of the layout context. In the browser it is read once from the computed style of the viewer's root;
  in Node it comes from a built-in table for the light and dark themes. Its version is part of the draw lists' key, so a
  theme switch redraws.
- **Colors in a spec** are literals (CSS color strings) or token names (`token:accent`); an export resolves tokens with
  the table of its theme and writes literals.

### Fonts

- **Letters are centered in their cells** and need no measuring; their size follows the cell
  ([ux-foundations.md](ux-foundations.md)).
- **Labels are measured** through the text metrics port. The defaults are `@molstar/ui`'s font tokens (a sans stack and
  a mono stack); the browser measures with a canvas (`TextMeasure`, cleared when a web font loads, then relaid), Node
  with a bundled metrics table for an Arial-compatible sans and a fixed-advance mono. An export from Node may place a
  label's fade a few pixels differently from the browser; letters and data do not move.
- The port's `measure(font, text)` keeps one `TextMeasure` per font behind it.

## Consequences

- The first slice builds the contract with three layer types (`letters`, `ranges`, `values`), the tracks layout, the
  passes, the recording and SVG backends and a Canvas2D backend with its overlay.
- Tests: draw lists bounded by the screen (device columns × lanes), hits where marks are, lanes stable across an
  arrival, the token table's version invalidating, the recording format.

## In the specs

| Decision | Where |
|---|---|
| The layer-type contract (`name`, `fallback`, `prepare`, `layout`, `draw`, `hit`, `legend`); built-ins written to it | core/render-layer-types › Layer types |
| `LayoutContext`: the box, the transform, the ratio, densities, tokens, text | core/render-layer-types › Layer types |
| `prev` the layer's last layout, passed as an argument | core/render-layer-types › Layer types |
| Emphasis reaches `draw` as an argument; selection over a section's band or per track | core/render › A box a track |
| One window per leading section (`FrameInput.viewports`: `top`, `bands`, `y`) | core/render-layout › Section layouts |
| Projected hover and selection at `emphasis.projected` | core/render › Render › Emphasis |
| The layout interface: strips, layers per strip, the key per section | core/render-layout › Section layouts |
| Units and passes | core/render › Render › Draw lists |
| The base, overlay and labels canvases | viewer/composition › Canvas2D backend |
| Primitives as structs of arrays reused frame to frame | core/render › Primitives |
| Reused buffers compared against fresh ones | core/render › Reused buffers are tested against fresh ones |
| One squircle curve (`squirclePath`) | core/render › Every emphasis is a squircle |
| Colors 32-bit RGBA | core/render › Primitives |
| The recording backend's format | core/render-rows › Recording |
| Hit-testing: a hit index per layout; every drawn mark has a hit box; the hit's fields | core/render-bridges › Lanes and Hits |
| An item's key | core/render-layer-types › An item's key |
| Overflow past the lanes (`ranges.overflow`) | core/render-layer-types › Layer types |
| Values aggregate (`values.aggregate`, `minmax`) | core/render-layer-types › Layer types |
| `query` layers read the whole annotation; filtering later | design-only: history (data filters are built: core › Filters) |
| Sticky lanes while data streams | core/render-bridges › Sticky lanes |
| A token table in the context; its version in the key; colors in a spec literal or `token:` | core/render › Tokens |
| Fonts: letters centered, labels measured through the port, Node's bundled table | core/render › Render › Text |
