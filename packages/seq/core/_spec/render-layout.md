# @molstar/seq-core: render: section layouts, navigators

Part of the specification indexed in [README.md](README.md).

This file continues "Render", which begins in [render.md](render.md).

### Section layouts

`render/layout/`: a layout (`SectionLayoutType`: `place`, `sameKey`, `nav`, `wraps?`, `chrome`, `hitChrome?`) cuts a
section's display units into **strips** and places each on the page with a **warp**. Why: a layer type then draws one
way, over a straight axis and a box, in every layout; a layout knows strips, bands and warps, never layer kinds.

- **A strip** is one `AxisTransform` (its pieces, its window, x across a width; groups when the layout has them; its
  system the strip's), a stack of **bands** (a track a band, its top and height in the strip's frame, 0 collapsed) and a
  warp to the page. `Strips` is a struct of arrays kept frame to frame: per strip its transform, block, warp, the
  translation (`dx`, `dy`), its top and height on the page, its first display unit (its lays are kept by it); per band
  of a strip (`strip × bands + band`) its top, height and what its layers used.
- **Warps**: a translation (tracks, text), applied in place to what the strip drew (`TranslateWarp`: a text line's lays
  are kept across a scroll, only its translation changes); polar (rings, `PolarWarp`): x to an angle, y to a radius;
  what the strip drew goes through a scratch pass onto the page: a rect an annular sector (its squircle corners warped
  with it), a path's lines cut every few px so they bend, a glyph run placed letter by letter (upright or along the
  ring; a letter's center warped, 0.35 em above its baseline, the baseline put back below it in the letter's own turned
  frame: a warped baseline puts an upright letter's center off its cell, along the ring), an image refused (its layout
  reports it), a clip applied in the strip's frame before warping (a clip by path would change the lists' form for one
  case). Nothing allocated once warm.
- **The placement** (`Placement`): the section's box, its whole content's height (text: every line, for scrolling and
  export), its strips; `at(x, y)` the inverse of the warp then of the cut, into a reused `PlacePoint` (strip, band, the
  point in the strip's frame, the kind, the display unit); `offsetAt(x, y)` the nearest unit (drags, zoom anchors);
  `place(offset)` where a unit is drawn (on the page: the middle of its strip's first band with height; `at` of it gives
  the unit back). **Kinds of point**: `data`, `label` (a ring's outside label), `gutter` (the label column, text's row
  labels and numbers), `window`, `gap` (between groups or lines: no position for a hover, the nearest for a drag),
  `empty`. Held by property tests: every position in view placed once, `at` its cell's center gives it back, `offsetAt`
  monotone in reading order.
- **Labels at points are the section's** (`LayoutContext.taken`, `TakenLabels`): the `section` layers of one section,
  laid out once a section in their order, each offer their labels (a box, a tip, a weight) and the wedges no label may
  cover (`block`); once all are laid out the section settles them (`settle`): the strongest first (ties by offer order),
  a label kept only where its box meets no label kept and no wedge and its tip is its own clearance from every tip kept,
  the strongest always (a hub's wedges cover every place by it); the rest dropped, told to their layer
  (`TakenOwner.placed`). Why: two kinds of links over one ring each place their stub labels, and two stubs to one
  partner at one tip drew "chr22 · 299" and "chr22 · 24" over each other; the layer first in order is not the layer with
  the larger count. A layer laid out alone settles its own. A ring's chromosome labels are outside the ring, its stub
  labels inside its stems: they never meet (held by the kinds stories' test), so they are not offered.
- **The viewport record** (`Viewport`): `{ start, end, top?, scale?, bands?, y? }`, read by the layout: tracks `start`,
  `end` the window, `top` a vertical scroll, `bands` a band's own `bandTop` and `rowScale` (a grid's `y` its second
  axis). One record for every layout (the field's meaning is the layout's): the viewer's groups, follows and history
  stay layout-neutral.
- **Navigation** (`SectionNav`): `pan` (a scroll's px deltas: positive shows what is right and below), `zoom` (about a
  unit), `fit`, `reveal` (the least move that shows a range: the cursor, a linked selection), `focus` (optional: what a
  focus on a range gives; absent, the range itself), `step` (`left`, `right`, `up`, `down`, `home`, `end`; −1 for none),
  `clamp`, pure, over a `NavContext` (the total, the data box, cyclic, the scale's bounds, the placement), each reading
  the viewport it is given (two moves before a layout add up): what the viewer calls instead of doing arithmetic of its
  own. Tracks: the window by px, clamped at `width / maxScale` within the axis, a reveal panning to the nearer edge,
  `up` and `down` none (one line: the cursor crosses sections); with `cyclic` a window wraps, never clamped at the
  total. The viewer sets `cyclic` for a cyclic axis whose layout `wraps` (draws a window over the origin: a ring;
  tracks, as two runs, Tracks layout).
- **Chrome**: a layout's own marks a pass (`chrome`: once a section, then once a band before its layers) and their hits
  (`hitChrome`, before the bands' layers): tracks its label column, text its gutters, rings their guides, labels and a
  window.
- **A follower reads its leader's viewport** as the leader's layout reads it (`followWindow`: a ring's window, past the
  total when it wraps the origin; text its lines in view), else the leader's transform's window (tracks); a window over
  a cyclic origin is carried as two runs. A layout with `followWindow` places over the whole axis.
- **Layers a strip or a section**: a strip layer is laid out a strip at a time
  (`PlaceContext.layStrip(placement, strip, labels?)`, the layout's label sink reaching `ctx.labels`), a `section` layer
  once a section after the strips, over the placement's box on the page with the placement as its reader, drawn after
  the strips outside their warps and hit before them. A band's own scroll and row zoom (`viewport.bands`, by track
  address) reach its layers as `ctx.bandTop` and `ctx.rowScale`, and the key compares them by value.
- **The lay cache is bounded by the strips in view**: a layer's lay is kept per strip by its first display unit (tracks
  without blocks: by the layer's key alone), and a strip that leaves the view lets its lays go.

### Section scroll

- **A section scrolls past its cap, whatever its layout** (`layout/strips.ts` `capScroll`, the tracks and blocks
  layouts, `text.ts`): its box is its `height` (spec param, px; `content`: its whole content, no cap, never scrolling
  inside, a section past `canvas.maxHeight` scrolling the canvas as now), else its content's up to `section.maxPx` (600
  px; a host sizing its canvas to the content reads the box). Past it the placement is `clip`: its content scrolls
  inside, `top` px scrolled, clipped to the box. Why one cap: a reader's page should not grow by a section's data; a
  host decides the room, per view or per section. **A host's room** (`FrameInput.fillHeight`, the viewer's
  `setFillHeight`): a text with no `height` is its content up to that page height below its top instead, its lines
  scrolling inside past it (a band filling its pane as it is resized). **A host's density**
  (`FrameInput.textDensity: compact`, the viewer's `setTextDensity`): a text's bands at 70 % of their height (never
  under a letter's cell), 1 px between them, 4 px between lines; its breaking unchanged. **The most a host has**
  (`FrameInput.mostHeight`, the viewer's `setMostHeight`): what the view may grow to in a host that follows its height;
  a ring fits it (Rings layout). All three are the host's, never the spec's, and part of the frame's key.
- **Tracks**: its leading ruler tracks (`headOf`: tracks of ruler layers alone) are a fixed head; the tracks below
  scroll under it by the viewport's `top` (`TracksNav` clamps it to `[0, content − box]`), clipped to the scrolled area
  (`scrollY` to `scrollEnd`, else the box's foot): wells, data, labels, tints, the rails of its bands. A band, a header
  line, a layer's parts outside the band (`hitOutside`) outside the scrolled area are neither drawn nor hit; a header
  line not wholly in it is dropped (the DOM header parts with it). A row of blocks keeps its label row and ruler fixed
  and its foot row below the box (`scrollEnd`); a stack's rows scroll whole. **A head as tall as the box** (a `height`
  under the ruler) leaves no scrolled area: no scroll and no rail, the box its content. Text scrolls by its anchor (Text
  layout), `top` its px, read before a frame through `Placement.scrollTopAt`.
- **The one rail** (`placeSectionRail`, `SectionRail`): while the content overflows, the rows rail's geometry upright in
  the right gutter's rail slot (kept by the layout once a section scrolls, `LayoutState.sectionSlot`: the data never
  under it, nor a text's last letter: its lines break before the slot), along the scrolled area, the scrolled content
  (px) along it, its window the px in view; pan only (no grips). A rows or lanes band's rail inside it sits at its
  band's right edge, left of it, placed only while its band reaches the scrolled area.
- **An export shows all of it** (`figure`: the box its content, no rail), as a text shows every line.

### Text layout

`layout/text.ts` (`TextLayout`, `TextNav`, `textGeometry`):

- **Lines of whole groups** (EC-94): positions in groups of `group` (10; 0 none) with `text.groupGap` (half a cell)
  between them; a line holds as many whole groups as fit the width (less the label column and the number gutters, at
  most `max_width`); the last group goes on the last line, short. Breaking is arithmetic on cell widths and gaps (an
  inline group label widens the gap it sits in, so it takes part in breaking). Groups are the axis's (`groups`: a cell
  skips the gaps, a span bridges them), counted from the section's first display unit, so lines stay aligned across
  piece edges; a piece edge does not start a line (`text.pieceBreak: 'none'`), or starts one (`line`: each piece cut
  into lines of its own, the lines' first units kept in the geometry, `lineStart`, `lineEnd`, `lineOf`). Groups are
  bridged, fixed: an item or a selection is cut by a line break only (no second use for cutting at every group). A block
  (with blocks) starts a line, a one-position block flows as a chip (Blocks).
- **A strip a line in view**, translated down the page; its bands the section's tracks (in track order, their heights
  their own, else `text.heights`: thin, a ranges track 4 px reads as underlines, a values track 3 px as a strip) under a
  row of group labels (`group_labels: 'above'`), `text.bandGap` between bands, `text.lineGap` after a line.
- **Collapse** (`text.collapseEmpty`, EC-96): a band no layer used on a line (`used`) is 0 high there and the bands
  below move up (laid out again there). The lines are laid out lazily, only those in view; each line's height is kept
  per section, full until it is laid out (the text's `end` and a follower's window are estimates: a tension), and the
  anchor holds the reader's place as heights land.
- **Its viewport**: `start` the anchor (the display unit at the box's top, fractional within its line), `scale` px a
  position (the letter size, `text.scale` 12 by default, never below the letters' threshold, EC-116); `top` derived;
  `end` derived (what a follower reads: the lines in view at full heights, `followWindow`). The layout places over the
  whole axis, its viewport its own. Its key (`sameKey`): the anchor, the scale, top; a reflow (the width) is the view's
  part of the key, and starts the kept heights again.
- **Numbers** (`numbers`: `start`, `end`, `both`, `none`): a line's first (left gutter) or last (right gutter) position,
  in the numbering of the first of its layers that names one (`numbering`, as a ruler's), else 1-based on the section's
  system; a ruler band's line numbers sit on the ruler's label baseline (one row of numbers across the line), else at
  the band's middle; group labels (`above`: the group's last position over its last cell; `inline`: in the gap after it;
  `none`). The first line's bands carry their tracks' labels in the label column (faded past it), each at its band's
  middle but never closer than a font size to the label above (thin bands would stack them: the labels flow down, the
  next line's label column is empty). A line's gutter (a band's label, its numbers) hits as the band's row
  (`target: 'row'`, the track's address as its layer).
- **The box**: its `height` (`content`: every line, no cap), else its content's up to `section.maxPx` (Section scroll),
  past which it scrolls inside, its strips clipped to it; an export lays out every line (`figure`) and its box is its
  content.
- **A bound**: at most `text.maxLines` lines (100,000) are laid out; more is `seq.render.text.lines` (give a `range`).
  Why: a chromosome as text is no figure, and the line heights are kept for the whole section.
- **Navigation** (`TextNav`): a pan scrolls lines (vertical: px to the anchor through the line heights); a zoom steps
  the letter size about a unit, its line kept as many lines below the anchor (the breaking's own arithmetic at the new
  size); `fit` the preset's size from the first line; a reveal scrolls a range's lines in by the least move (above: its
  first line to the top; below: its last line's bottom to the box's); a focus brings its first line to the top, the size
  kept; `up` and `down` step a line, the same column (a shorter line's last unit), none past the first or the last; the
  anchor is clamped where the last line meets the box's bottom, the scale to the letters' threshold and `maxScale`.
- Blocks: each starts a line, chips flow like words (Blocks).

### Window

`render/window.ts`: the window mark (a ring's window over a linear detail, a navigator's, a ruler rail's), drawn in the
`window` pass: a ring's by its layout's chrome in a strip's frame through its warp, a navigator's and a rail's on the
page. One geometry for all, on `navigator.window` (the navigators design: one geometry, extended): its floor
(`floorExtent`: at least `minPx`, at most half the span, `centred` on the truth or a `thumb`, clamped inside the span; a
ring's frame has no span: it only grows about its middle), its parts (`navigatorPart`; a ring's `windowPart` the same
with no span, no `outside`): a grip as a tab just outside each end, hit over half `hitPx` there (half `touchHitPx` by
touch, at least `handlePx`) and at most a quarter of the window inside it, so a press in the middle pans; the body hit
over at least `hitPx`, centred and inside the span; `outside` the rest of the span. The `window` target with its `part`.
Its drawing (`drawNavigatorWindow`, a ring's `drawWindowArgs`): the body in `seq-window` (tinted, outlined), the grips
in `seq-grip` (`handlePx`; lit per part: an end's grip, the body both), a hairline at the true extent where the floor
drew it wider (at least a device pixel), the wash (`seq-wash`, the background at 0.2, at most 0.3: a test) over the span
outside it (a ring: none; why light: an overview's window of a few floored rows of 10,000 washes nearly the whole
picture, whose shape must still read; the window stands out by its edge and grips); idle (nothing can move) a quiet
outline, not a target; an export's an outline with its wash, no grips. Its look (fill opacities, a grip's share of the
thickness) is fixed. Its numbers reach the pass through arrays (`NavWindow`, `args`, `NavWindowFlags` read once as
numbers): a window move allocates nothing once warm.

### Navigators

`render/navigator.ts` (`NavigatorRenderer`, `railSections`, `rowsRailTracks`), `render/navigator-parts.ts` (its picture
made as a view, `navigatorBox`, `NavigatorWindow`, `windowText`: split by what changes together),
`render/navigator-picture.ts` (`NavigatorPicture`, the built-in pictures) and `render/rail.ts`:

- **Pictures** (`NavigatorPicture`, a `navigator-picture` registry entry; `navigator.content` names one): a picture says
  what a navigator draws of its system whole as spec tracks (`picture(ctx)`: the model, the view, the navigator with its
  params as written, its first bound section and that section's node, the height its tracks may fill, `zoom`, the
  config, the tracks left out; back its tracks and `rows`, the id of the track copying the bound section's rows track);
  `axes` what it can cover (a navigator over `rows` whose picture cannot draws the `rows` picture), `size` its default
  thickness or a miniature's box (`navigatorBox`; over `both` without `size` a picture's box, a thickness giving way to
  160 × 96), `fills` (made again for another height), `readout(position)` the hover's (the position's label when
  absent). The built-ins (`axis`, `tracks`, `bands`, `rows`, `BuiltInNavigatorPictures` of `render/navigator-picture`)
  are entries to the same contract, listed by the default compositions; a host's or an extension's is `<id>:<name>`, its
  params plain on the navigator (`navigator`'s `extensionParam` is `content`). `NavigatorRenderer` draws from `pictures`
  (the composition's, required) and resolves its picture with `kinds` (the composition's: a picture's track of an
  extension's layer type is drawn as that type, never as its fallback). A picture the table lacks is the axis (the fixed
  fallback: every system has an axis; the resolved view says it); a picture that draws nothing here (`undefined`) the
  axis, its zoom strip's `undefined` the axis there. Why tracks, not a draw function: as tracks a picture reads at
  `view` priority, colors by the view's held domains, draws any registered layer type and exports with no draw code of
  its own; a miniature drawn by other code drifts from the view it summarizes. A host drawing its own marks places them
  through the picture: `xRangeOf(start, end)` (a range's x, in display order, x0 ≤ x1) and `positionAtX(x)`.
- **A navigator over blocks** (`ResolvedNavigator.blocks`; genome coordinates, EC-184): with no `system` over a section
  of blocks, or `system` an assembly, its picture is a section of blocks laid out as a row (gaps, chips and runs by the
  row's arithmetic, `BlockPlacement.row`): the bound section's own `of`, `classes`, `include` and block children (the
  same block list), or the assembly's lattice whole (a bound section of it lends its block children, never its
  `include`). A window is carried by places, never along a path: identity in units where the block lists are equal
  (`sameBlocks`: a window across two chromosomes is one window over the gap), else each end's `{ system, position }`
  (`placeOfUnit`, `unitOfPlace`), the blocks the section does not reach washed (a section of one chromosome, a ring
  showing one by `include`). Its ends' systems and positions are the window's (`NavigatorWindow.s0`, `.s1`, `p0`, `p1`):
  its text names the block and the assembly, `chr17: 7,668,402–7,687,550 of GRCh38`, across blocks both ends
  `chr16:90,100,000 – chr17:1,200,000`. A hit names the block under the point, its system and the position there
  (`NavigatorHit.system`, `.block`; on the context too). The zoom strip is always there over blocks
  (`zoomStrip.overBlocks: 'always'`; `narrow`: when the window is narrower than `minPx` on the context, with a
  hysteresis; `never`) and shows the blocks the window touches (their hull: the block holding it, IGV's chromosome
  ideogram under the genome's); `markText` names them. `blockAt(section, x, context?)` gives the bound section's units
  of the block under x (a double-click fits it, a switch shows it alone). The marks (the selection's and highlights'
  ticks, the cursor) are drawn at every block showing their positions. Allocation-free on a window move where the lists
  are equal (a binary search over the blocks' offsets). Not built: `system` as a list of assemblies; an ideogram's bands
  over every chromosome (data over an assembly is read by sequence later: a `bands` picture over blocks draws what its
  one annotation reaches).
- **The square** (`render/navigator-square.ts`, `SquareNavigator`, `isSquareNavigator`: a navigator over blocks with
  `axes: both` bound to two sections of blocks, or one section on both axes, `of: [s, s]`): its lattice the assembly's
  blocks on both axes (after the assembly's `include`, never a section's; no `system`: the first bound section's `of`),
  **lazy** (`navigator-square-load.ts`: `loadSquareNavigator`, `SquareChunk`, `squareDue`; `isSquareNavigator` in
  `navigator-square-kind.ts`, no dynamic import, since one is a chunk of every bundle reaching its module): the square,
  its cells, its set and its lattice are one chunk, loaded the first time a view shows a square (an export waits for
  `NavigatorExport.ready`, `NavigatorSvgExport`'s the square's; a renderer is a type guard's `square`, never
  `instanceof`). Why: a composition whose views have no square pays nothing for one (about 16 kB); proportional to their
  display units (a cell as long as its chromosomes), each block's name above its column and left of its row where it
  fits (along x without the names' shared prefix where the column is narrow: `7`), a line at each block's edge; the
  cells a bound section does not show washed (`seq-wash`) by runs (`washRuns`: a column run of blocks the x section
  leaves out, a row run the y section leaves out over each run of shown columns; no cell twice, at most as many
  rectangles as cells), the rest plain. Past `navigator.square.maxCells` block pairs (4,096) neither lattice nor wash is
  drawn, said once (`seq.render.navigator.square`): never n² rectangles. The base (background, wash, lattice, names) is
  drawn once a size and tokens; a window move redraws the window pass alone (`rebuilt: false`). The window the first
  section's range along x and the second's along y as one rectangle (one section on both axes: on the diagonal); its
  title names its ends as places (`chr3: 1–198,295,559 of GRCh38`). A hit names the cell's two blocks and systems
  (`block`, `yBlock`, `system`, `ySystem`), its part `outside` off the window's rectangle; `pairAt` gives the hull of
  the cell's two blocks on a bound section (what a double-click fits), `cellAt` the cell, `sectionUnitAtY` a second
  section's unit along y. **What region reads add** (RG, stage 3): the cells' content: for pairs, the pairs level's
  coarsest tiles read by block (one want a block), summed into one image of block × block cells and reduced to its
  pixels by the shared reduction; for a grid source, its coarsest 2D tiles by block pair (the upper triangle when
  symmetric), at most `maxCells` wants, past it the whole-assembly level; until then the square is the lattice and what
  static data gives. Not built: its grips and drags per axis. **Over a set** (`setMode`: one section on both axes with
  `navigator.switch: include`, a ring's square): the window is the blocks the section shows, not its axis's hull on the
  lattice (a pair chr2, chr6 is not the box chr2 to chr6): a contiguous run of lattice blocks one box on the diagonal
  (`run`, `shownRun`) with grips at its two diagonal corners (`navigator.window.handlePx`), a scattered set each cell of
  two shown blocks outlined (each one's diagonal cell and the cross cells; within `maxCells`), no grips
  (`navigator-square-set.ts`, `drawShownSet`); the axis's window drawn too only where the view does not show the whole
  section (a followed ring's, EC-110). A hit's part is the run box's grip (`gripAt`, `gripOf`: `body`, `start` the left
  or top edge or top-left corner, `end` the right or bottom or bottom-right; an off-diagonal corner the nearer edge's;
  within `hitPx` / 2), else `outside`. `edgeAt`, `blockAtPoint` snap a point to a lattice edge or block along x, y or
  the diagonal; `labelAt` the block whose name is under a point; `setPreview(i0, i1)` draws a gesture's run instead of
  the shown one; `setKeyCell(i, j)` the keyboard's cell in the accent, inset and rounded (a cursor, never read as the
  window). A drag frame allocates nothing (a gesture's point in `pointer`, read by `blockAtPointer` and `edgeAtPointer`;
  the windows' placing kept while their section, units and the lattice's box hold; the set's paint through an array).
  **A picture's cells** (`navigator-square-cells.ts`, `SquarePictureCells`; the pictures' contract): when the
  navigator's `content` names a registered picture and the square is given the store and the composition (`data`,
  `text`, `types`, `layouts`, `pictures`, `kinds`: the viewer's and an export's), the picture's first track is laid out
  as a hidden section over the lattice's assembly (every block) by a renderer of its own, and when its first layer's
  type has `square` (`LayerType.square`, `SquareCells`: `draw(lay, out, lattice)`, `text(lay, i, j, lattice)`,
  `pending(lay)`, `note(lay)`: the words the square says while its cells have nothing to show, drawn as the pending
  hatch over the lattice's box with the words in its middle; `SquareLattice` its blocks' systems and names,
  `edge(k, horizontal)` and the tokens) its cells are drawn in the base pass under the wash and the lines, never bounded
  by `maxCells`; `cellText(i, j)` is its words. The hidden section is laid out again only when the base is (a size, the
  tokens), the store's settled state moves, or its cells still wait (`pending`): a window's move or a gesture's preview
  lays out nothing. Its wants are the navigator's (a frame whose cells changed is `rebuilt`). A square made again over a
  new view or model (`previous`: the one it replaces; an edit elsewhere, the ring's `include` on a release of the
  square's box) keeps the previous one's cells when they are made of the same: the hidden section's node (its hash), the
  spec's `data` (by identity) resolved the same (the models' systems, maps, sources, annotations and assemblies: the
  resolver's entries, by identity), the store, the text metrics, the types, layouts, kinds and config; made again they
  were read and counted anew (12k pairs a release on the ring). Without a picture with cells (the `axis`, a reader
  without the extension) the lattice alone. The base's key is numbers (its size, pixel ratio and tokens), never a string
  a frame.
- **The window stays the navigator's**, whatever the picture: its geometry, floor, parts, gestures, keys, idle rule,
  zoom strip and announcements. A host that draws its own navigator keeps them through the viewer's `NavigatorModel`.
- **The picture**: a navigator lays its system whole out (the fit window, in the bound section's display order;
  `direction: genomic` up whatever the section's) as a view of its own over the spec's data, resolved like any
  (`resolveViewNode` with the composition's layer kinds), through the tracks layout with its own renderer and lists (no
  inset, label column or direction mark; the view's image cache, `images`): `axis` no track, `tracks` the section's
  tracks (`tracks`, else all but rulers) at `navigator.trackScale` of their height and lanes (at least `trackMinPx`)
  with no labels, `bands` one `bands` track filling it, `rows` the section's first rows track with no header (no tree,
  numbers or row columns: a narrow picture would hide the columns and draw their chip) filling what the other tracks
  leave (an overview's whole column), its rows fitted to the band (`rowScale` the band's height over the rows shown, the
  view's folds); a picture that fills is made again for another height. The same system with no `system` param: the
  bound section's own axis. Colors are the view's: the picture reads the view's renderer's held domains (`domains`, its
  `layoutState`, a picture key mapped to the view's), never a domain of its own over the whole axis, so a value has one
  color in both. Why the layout interface: a miniature drawn by other code drifts from the view it summarizes.
- **What no summary serves is left out, said once**: a lazy alignment's rows (`seq.render.navigator.rows`: left out), a
  ranges layer on a source with no coarse level whose whole axis passes the store's tile bound (the store's settings,
  `storeSettings`; `seq.render.navigator.layer`); a ranges layer reads its coarse level when the source serves one. Its
  wants are `view` priority only (an export waits for them).
- **The windows**: each bound section's viewport as the view's last layout placed it, carried as positions along the
  path to the navigator's system and placed on the picture (a follower's is its own shown range, so a leader's and its
  followers' windows are drawn together; a scroll group's sections share one), in the picture's display order (a section
  whose order the path turns against the picture's: its start is the picture's right end); over a cyclic origin two
  pieces, a grip at each true end (where a piece meets the axis's end it is body); what the section cannot reach (a
  region within its chromosome) washed, fixed; the floor within the picture, not that span (a region's window on its
  chromosome is seen, its hairline the truth). Rows: the band's rows in view on the picture's rows. A window's ends back
  in its section's own display units (`sectionUnitAt`) through the inverse path; past the picture's ends at the rate the
  path carries the edge (a protein position three nucleotides). `moves` says per section which axes can move (0 idle:
  quiet); absent, an export's outlines.
- **The zoom strip** (`zoomStrip`, `DefaultZoomStrip`: `minPx` 48, `heightPx` 16; the viewer's `navigator.zoomStrip`, an
  export's `navigator` option): a positions navigator along the view (`top`, `bottom`: a side part's length is the
  view's height, not its axis; none there) whose reachable span is narrower than `minPx` on the picture (a fixed
  property of the section: no hysteresis) or that is over blocks (above) is context and a zoom strip, one navigator (one
  renderer, hit, frame and draw list set). The span: the hull of its bound sections' pieces, on a cyclic axis the
  shorter arc covering them (over the origin its end past the total); a bound section on the navigator's own axis is the
  whole axis; known limit: two far-apart regions make a wide hull, so no strip. The picture's view gets a second
  section, the same form over the same system (an ideogram's bands; else the axis, a ruler), its viewport the span's
  units (over a cyclic origin past the total: its pieces twice, the strip runs on over the origin), laid out below the
  box at the box's bottom whatever the context's content (`zoomHeight`, exactly `heightPx`: a gap of at most
  `ZoomGapPx`, 6, and at most half, then the strip's track; over blocks the track at least a ruler's height,
  `heights.ruler`, and the strip's section `labels: none`: its ruler in bases, ticks and labels inside it, the context
  naming the blocks; the author, 2026-11-21: nothing clipped; `heightPx: 0` is off; the frame's `size` is the box, the
  lists the box and the strip; an export stacks both). The windows, their wash, floor, grips, marks, hits and
  `sectionUnitAt` are the zoom strip's (a drag moves the view at its scale); the context draws the span as a mark in the
  `window` pass (an outline at least `window.minPx` wide, always centred on the truth whatever `window.floor`, so the
  truth is inside it, its hairline at the truth; over a cyclic origin two pieces; no grips, no wash) and two connector
  hairlines (`seq-window` at the quiet alpha, `IdleAlpha` 0.4) from its ends to the strip's; a hit on the context is
  `context` (`mark` over it, else `outside`), part `outside`, no target; the gap below the context is the strip's (a
  finger a few px above it lands on it); `markText` names the span (over the origin the arc, `chr:59,001–1,000`). Made
  again when it comes or goes (`ZoomHysteresisPx` (8) only under `overBlocks: 'narrow'`); the span read each frame
  (none, a bound section pending: the last kept, mark and connectors with it); the span moving resets the strip's
  viewport. The tokens last set are the renderer's own, so a picture made again keeps them. Why: a region on its
  chromosome is a few kb of tens of Mb, a window there can neither show a move nor take a drag; the chromosome's context
  and a working window are two scales.
- **The look** (`navigator.window.strokePx`, `.idleAlpha`, `navigator.zoomStrip.funnel`, `NavWindowFlags.quiet`): one
  stroke weight (1 CSS px) for every line of the part (the window, the mark, the connectors, an idle frame, a sweep), a
  lit window said by its fill and grips only; two inks from `seq-window`: the control at full strength, every "where"
  mark (the context's mark, the connectors, an idle frame) at the quiet alpha. A window at the fit (`atFit`: it moves
  along x alone and covers all it can reach) is drawn as the idle frame, no grips, and is no target: its whole row is
  `outside`, so a drag sweeps (`navigator.zoom-to`) and a double-click zooms there.
- **Draw lists**: the base (`background`, `data`) is the picture's, keyed as any frame; the `window` pass draws the
  washes, the windows (the one the pointer last acted on on top) and a sweep's outline; then the marks: the selection's
  and the highlights' ticks at the picture's foot (`navigator.marks`), the keyboard cursor's hairline, the pointer's
  hairline. A navigator never draws in a section's lists.
- **Hits** (`hit`): the window part under a point, its section and axis, the position on the navigator's system, the
  display row, a band's name (the `bands` layer's hit `state`). A navigator's hover is its own: a readout.
- **The ruler rail** (`Rail`, `FrameInput.rails` and `railsActive`, by section address, `key`; the viewer's): drawn just
  below the first shown ruler's bottom border, in a row of its own (`SlimRailPx`) its well grows by, never over the
  ruler's ticks or labels (decided, the author, 2026-11-19: "Below the border"); the row only where a rail is drawn live
  (the canvas with rails on; with the rail toggle off none), never in an export ("Leave it out of exports": a figure has
  no empty strip, and its included rails lie on the border), else in a slim row of its own under the section's tracks
  (`SlimRailPx`, 12, fixed: the form's size, the least a rail and its grips need; a hidden ruler too; under, not above:
  the tracks keep their place); the whole axis across the data box (its ends inset by the well's corner radius, so the
  rail never passes the rounded corner: every reader of `Rail.x` and `width` maps the inset axis), a hairline, the
  window a heavier segment on it with a round knob at each end where the box zooms (a disc centred on the window's end
  at every size, a 1 px ring in `msui-bg`, growing about its centre while used; none on a pan-only rail, whose segment
  has round caps; over a cyclic origin two pieces, a knob at each true end, the axis's ends body), collapsed breaks a
  notch; the segment in a mid ink (`msui-text` at 55%, `navigator.rail.tint: accent` the accent's), full ink while used;
  at the fit the segment is the hairline's weight and colour with small knobs (the loudest case quiet, still grabbable;
  `navigator.rail.atFit: shown` draws it there as at any zoom and grows it on a hover, no place marked: a host whose
  rail is its only zoom control, always in view); a rail's hover is its own: no hover card, no data hover, no track's
  header actions; its grab zone the ruler's height, up from the rail row's foot (on an alignment's columns its lower
  `grabShare`: above it a drag selects columns), the slim row whole; grown (`grownPx`) while hovered or dragged
  (`Emphasis.drag`); idle (not active) a quiet hairline with no knobs and no target (at the fit it reads as the line);
  in a figure (an export) a plain segment, no knobs, no idle state. Its hit is the `window` target with
  `navigator: 'rail'` (touch the wider hit: `hitView`'s `touch`), its unit `railUnitAt`; a window over the whole axis
  (the fit) has no body to drag, so its body is a place as outside a window (part `outside`; the author, 2026-11-21: the
  rail stays interactive at the fit): its hover marks the position (a 1.5 px tick, `Rail.markAt`) and names it, never
  the rail grown or lit; a sweep zooms to the region; its grips keep their own hover. Over a run of small blocks the
  rail's place carries the run's `count` and `state`. On a section of blocks its hit names the block under the unit, its
  system and its position (`block`), never the section's units. Rails are part of a section's key by identity (a slim
  row takes room); which can move is not: the renderer sets it on the rails each frame, an emphasis redraw too (an idle
  flip redraws the window pass alone). `railSections(view, hosted, mode)`: every tracks section (`always`, the default:
  a declared navigator is the picture, the rail the precise control, both drawn against one window); `unlessNavigator`:
  those no shown navigator binds along its positions (a declared navigator and a host's replace its rail, a hidden one
  brings it back); `none`: no section (the viewer's `navigator.positionsRail`). **Where**: `FrameInput.rails`'s value
  for a section is its row, or a list of rows (`railRows(view, sections, hosted, place)`, the viewer's
  `navigator.railPlace`, one place or a list: a rail each, `SectionLayout.rails`, `rail` the first; all on the one
  window, so a drag on any moves the others in the same frame; the fallbacks first, then duplicates dropped:
  `[ruler, ruler]`, or `ruler` with no ruler beside `bottom`, is one rail): `ruler` (below the ruler's border; a section
  with no ruler shown takes `bottom`), `bottom` (the slim row under the last track), `top` (a slim row above the
  section's first track, below its header: what `navigator` gives a section a declared `top` navigator binds along its
  positions, `bottom` for a `bottom` one, else `ruler`; a vertical overview is no horizontal navigator), `pinned`
  (`Rail.pinned`: a slim row at the bottom edge of the frame (`size.height`), outside the scrolled rows; the frame's
  foot is kept free of it (`ViewLayout.pinnedPx`: the fill band stops above it, a content-sized canvas grows by it;
  sections with one stack up from the foot, the first lowest), drawn on its own ground, and its press and hit are the
  section's wherever the page point is); in a figure the border whatever the row, and no pinned row. Why `top`: the
  navigator is a part the host places, outside the canvas; the canvas's first row is the one directly under a top
  navigator, so the rail beside it reads as its precise control. Why `pinned`: a tall view keeps its horizontal control
  in reach at any scroll, as the ruler is kept at the top.
- **The rows rail** (`placeRowsRail`, `SectionLayout.rowsRails`; `FrameInput.rails` by the rows track's address): the
  same `Rail` upright (`vertical`: along the page's y, its line and grab zone across on x; one geometry, drawn and hit
  by the same code, the coordinates turned at the rect and at the hit), `SlimRailPx` wide at the right edge (right of
  the last numbers' gutter: the gutter widened by it while any rows rail is on, so the data keeps its width idle or
  live), along the band's scrolled area below its pinned rows, in display rows below the pinned band; its window the
  rows in view. Idle only while every row is shown and the rows cannot zoom in (the idle rule: a rail zoomed out to the
  whole band keeps its grips, so a grip drags it smaller again) (`whole`, the layout's: every row shown and still at
  `MaxRowScale`, 40 px a row, the rows' zoom-in limit with `MinRowScale`, 1/64, their least; the renderer sets `active`
  only when the viewer says it can move and not `whole`). The bounds are the host's (`FrameInput.rowsZoom`, `RowsZoom`:
  the viewer's `rows.zoom`, defaults those constants; part of the layout's key by identity): `rail.rowMin` the larger of
  its `minPx` and the source's floor (`RowsLay.rowFloor`: a lazy alignment serves no row levels yet, so a device pixel a
  row, `1 / dpr`, below which `readLazy` draws the neutral fill: the zoom-out stops there, the window never reaches a
  blank band; a held one 0), `whole` against its `maxPx`; `enabled: false` sets `rail.pan` (no grips drawn or hit, the
  window's ends body, `whole` when every row is shown). Why: the limits are a host's choice (a view that must not resize
  its rows), and a state nothing can draw is not reachable. Its hit is the `window` target with `navigator: 'rows-rail'`
  (`RowsRail`), its `layer` the track, `position` the display row. `rowsRailTracks(view, hosted, mode)`: each tracks
  section's tracks with a rows layer shown; by `mode` (the viewer's `navigator.rowsRail`) drawn beside a shown navigator
  over the section's rows too (`always`, the default), replaced by one (`unlessOverview`: a hidden one brings it back),
  or never (`none`). Why: the design's "simple slider navigator for vertical scrolling", the rail a linear section has,
  so a tall alignment can be scrolled and zoomed with no declared part; kept beside an overview because the overview is
  a picture and the rail the precise control (the positions rail keeps that default too, `positionsRail: always`; its
  old replace rule is `unlessNavigator`).
- **A narrow frame** (`render/narrow.ts`: `narrowColumns`, `overviewWidth`; `ViewLayout.narrow`): what gives way when
  the plot (the data's width) runs short, keyed on the plot's width, never the frame's, each rule with a floor (the
  ruler's: never a column squeezed to nothing), cheapest first: (1) a vertical overview at its form's size beside the
  canvas narrows from 96 toward `navigator.overview.minPx` (48) to keep the plot `navigator.overview.minPlotPx` (160)
  wide; (2) below that it is hidden, the rows rail kept (the way to move is never lost); (3) the label column shrinks to
  its floor (`labelColumn.min`, 80, or its own width if less), then the tree collapses to its toggle
  (`LayoutContext.treePx`: 0; `RowsLay.toggleX`: a small tree in the branches' ink and width at the band's top, the
  labels after it, hit as `tree-toggle`; a band's `tree`, the reader's opening, session state, keeps the tree whole:
  `treeKept`, the least width then holding it); (4) the plot keeps its floor and the frame scrolls: `narrow.minWidth` is
  the least frame width with the columns at their floors. `narrow.plotPx` and `.columnsPx` are at the columns' own
  widths (row columns ungranted too, whatever the frame), so a navigator reading them beside the canvas never flips with
  the columns it caused to shrink. A view with a tracks section has it. Why the order: a miniature before names, names
  before data.

### Lens

`render/lens-picture.ts` (`LensPicture`, `TracksLensPicture`, `resolveLensPicture`, `lensTracks`): what a small view
over a place of another view draws, by the navigator pictures' contract: spec tracks, resolved off the spec.

- `picture(ctx)` answers with tracks, `undefined` (the next is asked) or `null` (no lens here). A track node of the
  section's as it stands is that track: named by its address (`tracks`), colored by the view's held domains (`viewKey`),
  its height the lens's (`LensRows`: letters and ruler 20 px, a track 26, 18 when there are several), so the lens keeps
  its size as it moves. Another node is the picture's own.
- The result is one view of one section on the place's own system (a block's, else the section's) with the place's axis
  (its direction, its pieces), in the tracks layout whatever the section's is. It stands for the block
  (`ResolvedSection.stands`), so a color by `block` or `system` is the same in both.
- The built-in, `tracks`: the ruler, the letters (the section's, else the system's own), then the tracks the application
  chose of those a lens can draw (`lensTracks`): none with a second axis (rows, a grid), no arcs (`pairs`), whose other
  end is elsewhere; none that a block has nothing of. With no letters and no tracks it answers `undefined`: never an
  empty box.

### Rings layout

`layout/rings.ts` (`RingsLayout`, `RingPlacement`, `RingsNav`):

- **Rings outside in** (EC-108): the first track the outermost ring, each its track's height (scaled down together to
  keep a hole of at least `rings.hole` of the radius), round the section's whole axis; the diameter fits the box's width
  less the labels' room (`height` when the section has one), capped at `rings.maxDiameter`, and, a written `height` too,
  at what is left of the host's `mostHeight` below the section's top (at least 48 px): a circle cut off by its host is
  no picture, and not the room as it is now, which follows the ring, so it would never grow again; the origin at
  `rotation` (degrees clockwise from the top, a spec param, 0), display units clockwise (a reversed section's positions
  run counterclockwise). **A ruler's ring** is deep enough for its widest label lying along the radius
  (`ringRulerHeight`; a track's `height` wins) and is not scaled (it would have no room for its labels): what it takes
  past a line's ruler comes from the hole first (`HoleGive`, a quarter of its radius), then from the other rings down to
  a third of their heights (`DataShare`); on a smaller ring it gives its labels' room back over the next 15% of the
  depth (`GiveBack`), to a line's ruler scaled with the others, the labels that do not fit skipped. Every ring's height
  is continuous in the radius: a resize moves no ring by a step. Why the hole first: a ring of data a few px thinner
  drops a lane, and its items' names.
- **A strip a block, one warp**: the unrolled frame is the outer circumference wide (so a layer reduces per angular
  column at the outer ring; inner rings are finer than their pixels, never coarser), x the arc length from the origin,
  so every strip shares one `PolarWarp`. Blocks are arcs with gaps between them by the share rule (Blocks: at most
  `rings.blockGap` each, at most `rings.gapShare` of the circle together, a group's `rings.groupGap` first, none inside
  a run); a whole cyclic section is the full circle with no gap, its seam no break. A collapsed piece edge is zero
  width, its hairline marking it.
- **Labels outside with leaders**: the strips' layers give their items' labels to the layout's sink (`ctx.labels`: text,
  extent on the strip's system, element, the item's hit, order); placed when the ring is laid out (never on a window
  move or a hover): each at its item's middle angle (an item over the origin, its rows meeting there, one arc), per side
  (right: angles in [0, π)) sorted by height and spread a line apart within the box, hugging a circle
  `labelGap + leaderBend` past the rings, its leader out along its angle to the bend then to the label; past what a side
  holds, dropped by order (a block's label first, then the bands outside in) then the shorter item. A placed label hits
  as its item (`hitChrome`, the hit the sink was given: never a second hit at an anchor). `labels: 'none'` gives no
  sink. **A dense fan is one label** (`rings.cluster`: more than `over` of one layer's labels within `degrees`, found
  sweeping from the layer's largest angular gap, so a run across the origin is one): the grouped label ("n items", at
  the run's middle angle) is placed, and so is the fan of its members as if no group existed (`placement.fan`), both
  with the layout. The grouped label hits as the group (`target: 'group'`, `members`: its card lists them, a click
  selects them all); a hover on it or on a member draws the fan over the labels in the `tip` pass (the grouped label
  covered, each member on a ground of its own) and the fan's labels hit as their items while it is open; an export draws
  the grouped form. Why precomputed: the layout never runs on a hover, and nothing else moves. A fan opens for a group
  of up to `rings.cluster.fanMax` members (12) and pivots about the group's middle angle: its members a line apart at
  the bend (`labelLine / (r + labelGap)` radians, or their own spacing if wider), in their order along the ring, each
  leader from its member's own angle; a larger group opens no fan, its card lists every member (no "more": the card is
  its only opening). Why: a dozen leaders over the group's own few degrees run together; past a dozen lines a fan cannot
  be read.
- **The hole holds the title** (the section's `center`, else `rings.center`: `title`): the system's name and its length
  (`bp`, `aa`; a section of assemblies their names and the blocks' length in bases, `GRCh38`, `3.1 Gb`; another section
  of blocks its id and its units).
- **The window** (`window` on the layout type, set on a kept placement too): the section's viewport (a ring that
  follows, its leader's range on its own axis), drawn in the `window` pass through the warp: a faint sector over the
  rings, and on a 12 px rim outside the outer ring (the design's least hit) its body and grips (`render/window.ts`), hit
  there as the `window` target with its `part`, so the data under the window stays hit; a grip is hit across the origin
  from either side. A narrow window grows about its middle, its sector and its rim alike. Shown with
  `rings.window: 'followed'` only while a section follows the ring (or the ring follows), `always` idle otherwise; a
  window over the whole ring (nowhere to go: the fit view) is idle too, quiet with no wash, grips or hover; an export
  draws it only with `windows` (`export.window`, `renderSvg`'s `window`).
- **The rim's room only where a window can show**: a ring with no labels reserves its 4 px margin and, only where its
  window can show (as above: followed, following, or `always`; in an export only with `windows`), the 12 px rim each
  side (`PlaceContext.windowless` otherwise). So a ring of `height: 72` alone is a box of 80 px. Why: a small ring an
  application lays beside another view takes no room for a window it never draws.
- **Out of the key**: `sameKey` is always true (rotation and size are the section's and the view's), so a pan of a
  follower lays out the follower alone and draws the ring from its kept lays; its labels are not placed again.
- **Its viewport** is the window: `RingsNav` pans it by px of the box's width, zooms about a unit, reveals a range round
  the origin (unchanged when the range is in the window across the origin), steps wrapping, clamps by `clampWindow` (a
  cyclic window wraps, never clamped at the total; one as wide as the axis is the fit, from 0: a whole turn from
  elsewhere would put the origin mid-window).
- **An image is drawn as runs**: each sample row of an image (a density strip: a ranges layer past its lanes, its
  overflow row, a variants count; a matrix's states) is a band, each run of one color in it an annular sector through
  the warp, so a matrix's states are thin concentric rings (Circos's heatmap tracks). Why runs and not a polar bitmap:
  the bitmap is a second drawing path, canvas only, its SVG an embedded PNG; runs reuse the warp and the export.
  Bounded: `rings.imageRuns` a frame; past it an image's rows are taken a step of 2, 4, … apart, each standing for the
  rows of its step (`seq.render.ring.image`, info, said once a section by the frame). An image of no rows is refused
  (the warp counts it). A run is traced from its columns' edges' angles, computed once an image (cut so no piece spans
  more than the warp's step): a ring of 40 states at a run a column lays out and draws under 8 ms (heavy lane).
- `at` is `atan2` and the radius through the warp's inverse (a label before the rings; the rim `window` while active;
  the hole and outside `empty`; between blocks `gap`); `offsetAt` the nearest block's edge in a gap; both monotone in
  angle from the origin. Held by property tests over rotations.
