# @molstar/seq-core: render: rows, backends, export

Part of the specification indexed in [README.md](README.md).

This file continues "Render", which begins in [render.md](render.md).

### The rows layer

`render/rows.ts` (the layer type) and `render/rows-model.ts` (what it computes without drawing: clades, display rows,
measures, consensus, the profile); beside them, a concern each, `rows-lay.ts` (what the layer keeps, its rows'
transform), `rows-read.ts` (held, lazy, joined), `rows-cells.ts`, `rows-header.ts` (the tree, labels, numbers),
`rows-hit.ts`, `rows-draw.ts`, `rows-emphasis.ts` (Emphasis along y), `rows-columns.ts` (Row columns). An alignment's
rows over its columns, its own y inside its band (`axes: 2`).

- **Data**: the alignment's `cells` on its rows system. Held when rows × columns is within `maxBlockValues` (2^24: the
  10,000 × 300 alignment is held): every tile wanted at level 1 and joined once (kept by the entries' versions); larger
  ones are lazy: the rows in view only, in data order (another order is `seq.render.rows.order`, info: ordering needs
  every row's field), a row not held labeled `row 5,124` and drawn pending; below a device pixel a row, a lazy source
  with no row bins draws a neutral fill (`seq.render.rows.reduced`, info; never a pending stripe that never resolves).
  Pins and hidden rows are by key, and a lazy row's key comes with its tile: on a lazy alignment neither applies
  (`seq.render.rows.lazy`, info).
- **Order** (`order`): `data`, `tree` (the tree's leaf order, rows no leaf names after them in data order), or a field
  of the rows table (`label`, `first`, an own field, a joined one, a measure: Row columns; numbers by value, text by
  code points, missing last in either direction, ties in data order; built again when the joined fields come and on
  every edit of the layer). Clades fold only in tree order.
- **Display rows** (`DisplayRows`): what each display row shows (a data row, or `-1 − clade` for a folded clade's
  summary row) and where each data row is shown; pinned rows (`pinned`, by label) first in a band of their own and kept
  in their place too (`rows.pinInPlace`, marked `·`; `placeRow` its place in the order: the tree's leaf, the hover and
  the selection are there too); hidden rows (`hidden_rows`) out, counted in a chip ("3 hidden") at the header's foot; a
  clade's "+n" counts its shown rows, one with none goes, one with one folds to that row. Data order with nothing
  pinned, hidden or folded is arithmetic (no arrays): a million lazy rows cost what ten do. Held by property tests over
  random trees and folds (every shown row placed once, found where it is drawn).
- **Clades** (`buildClades`): a tree's nodes over the rows, each a run of its leaf order; named by the node's label
  where it is unique in the tree (leaves counted) and not support (a number, or numbers joined by `/` or `|`, IQ-TREE's
  `87.3/95`: a reinferred tree changes them), else `first..last` (its first and last leaves' labels), so a name survives
  a reorder and two clades never share one (support values as inner labels, `((A,B)95,(C,D)95)`: a hover, a fold and
  `clades.keep` reach each); a `collapsed` name no clade has is said once (`seq.render.rows.clade`, info), never dropped
  silently; `allClades`, `cladesAtDepth`, `cladesWithin(height)` (every largest clade whose leaves lie within `height`
  of its node by branch length) and `cladesHolding(row)` are what the clade commands fold and open.
- **Folds** are the band's (`Viewport.bands[track].folds`, by name: session state, compared by identity and part of the
  section's key), else the layer's `collapsed` (the opening state).
- **The transform**: `rowScale` (px a row; `RowHeight`, 20, fixed, when the band gives none) and `bandTop` (the band's
  top in display rows below the pinned band, fractional, as a step's view declares it; the layout turns it into px,
  clamped so the last rows fill the band) from the band; the pinned band fixed at the top, the rest scrolled under it;
  display rows in view by arithmetic. The band's height: `height` a number of rows, else `fill` (the section's room left
  on the page, at least `heights.rows`, 240, at most every display row at `RowHeight` with its title row when the rows
  are counted; a figure takes the default). Why the cap: a page as tall as its content gives the last frame's content as
  the room, so a band taking it grew by the sections below on every frame, an empty well under its rows.
- **A kept window** (`keyAt`, `topOf`): the row at a band's top by its key (a held row's label, a lazy row's `#n`) and
  the fraction scrolled past it; back to a top under any folds and zoom, clamped: a folded row at its summary row, a
  hidden one at the nearest row shown in the order (`DisplayRows.nearestRow`). What the viewer's history keeps, and what
  keeps the window's top row across a fold. `rowsAxis()`: the rows system as an axis in display order (Shift+click
  extends along it).
- **Drawing**: from 3 device px a cell on both axes, a rect a cell (a run of one fill on a row merged at the cells
  step), letters from `density.letters` (10 px) on both axes, ink by the fill; a cell's fill is the `color` channel at
  its letter and column (the alphabet's scheme by default; the column measures registered for its themes), a gap none. A
  summary row's cells are its clade's consensus (`summary: consensus`, the majority letter opaque by its share; `bar`,
  the non-gap share), computed exactly from the cells when first drawn and kept by the display's version. Below 3 device
  px the shared reduction over the scrolled display rows' theme classes (a class a distinct fill; factor 4, row and
  column levels apart) at the level pair whose sample is at least a device pixel, drawn as image tiles (256 × 256
  samples, opaque by the majority's share; the base level holds none: whole) in the shared image cache, offset from the
  pinned band. While the view moves a level not built yet is built `rows.buildBudget` cells a frame (2^18, about 4 ms;
  `Pyramid.levelWithin`, its finer levels first) and the level pair drawn last stays drawn meanwhile, its tiles placed
  at the new zoom (the rows in view drawn pending while no level of the base is drawn yet, a zoom out of the letters or
  a fold: never an empty band, EC-169); a settled frame builds the rest (`rows-levels.ts`). Why: a 10,000 × 300 level
  from its base took two frames of about 100 ms each zoom. A level whose sample covers under 64 rows counts its cells'
  classes exactly, from the base; a larger one is the majority of the majorities below it (shares averaged), approximate
  within the measured tolerance, tested over seeds 1 to 12: the share within 0.05 on average and 0.3 at worst, the
  letter exact where the exact winner leads by more than 0.25. Why: a majority is not mergeable across levels, and a
  majority of majorities is wrong for small blocks (measured on an unbiased generator, seeds 1 to 12: the letter missed
  at leads up to 0.41, shares off by up to 0.41); a few rows a sample are cheap to count; and below 3 device px a cell
  the shade reads, not the letter. The pinned rows are drawn on their own over a band that does not scroll (rects past
  `pinnedFrom`), the scrolled rows clipped below it. The reducer is the theme's classes, fixed (no item, decided by the
  author 2026-11-20); a reduction by letter is in the package's TODO.
- **The header**, in the label column: the tree (`tree_width`, 120) and the first residue numbers widen the view's label
  column by their width (the widest of its tracks sections, so every section's data starts at one x), the labels keep
  the column's own; the tree by branch lengths, else depth, a folded clade a wedge at its summary row, its geometry in
  display rows kept by the display's version (a pan makes nothing sized by the nodes). **The tree's look**: every branch
  one width, whole device pixels, its edges snapped to them (a branch runs half its width past each end, so it meets its
  node's vertical square); the tree inset by half a branch each side, so every stroke lies inside the tree column (the
  header's clip is the column's edge: a vertical centred on it drew half its width); a wedge a triangle from the clade's
  node to its deepest leaf's x (by branch length, 6 px at least, started 6 px before its node at the tree's edge), its
  far side half the row high, its corners softened by the shape rule, filled with a light tint of the branch ink (0.18
  of its opacity, 0.36 hovered) and outlined in it at the branches' width; its hit the summary row's middle 0.8 from the
  node to that x. Why: a 1 px rect centred on a fractional x smeared over two device pixels, so widths varied, and the
  solid triangle at the tree's full width read as a heavy blade. The tree is drawn down to the clades whose rows take
  `TreeMinPx` (4, fixed): a node's segments, the branch to it and a folded clade's wedge only then (by its shown rows,
  kept with the geometry; a node's vertical spans the node and its drawn children only, none when none is drawn), so
  zoomed out the deep clades end in their branch's tip. Why: below it branches sit under 2 px apart, and 10,000 leaves
  at the band's whole zoom drew a solid dark slab (every leaf's branch). Labels in the items' font (a row's label is
  data; a Pfam label, `NAME/1-147`, reads whole) from `rows.labelMinPx` (8 px a row), the label column empty below it
  (no label, number, chip or icon a row), cut with an ellipsis past their room, a summary row "first +n" (its first
  label cut, never its count: the count is what it says); the first residue numbers right-aligned before the data box
  and the last after it, in a right gutter the view keeps when a rows layer draws numbers (`numbers: gutters`): the
  numbers of the residues **in view** (the columns the cells are drawn for: a pan and a zoom change them; a gap is never
  counted; a row with no residue in view has none), the row's own at the fit view (kept per data, or per lazy row once).
  The right gutter is clipped to the band vertically, as the labels and cells are: a partly shown last row ends at the
  band's foot on every side.
- **Row columns** (`columns`: a list of `{ field, side, as, width, title }`, `rowColumnsOf`; `render/rows-columns.ts`):
  data columns beside each row's header. `left` (the default) in the header between the label and the first numbers, the
  label column widened by them (a text figure's too); `right` after the last numbers' gutter, the right gutter widened
  by them and by a gap before a rows rail; a gap (`rows.columns.gapPx`, 6) before each. `as`: `text` (the default, cut
  with an ellipsis), `number` (right-aligned; an integer whole, else two decimals; the measure `identity` a percent:
  formatted by the field's origin, never its name), `bar` (the value's share of the column's range from 0, in the
  accent) or `chip` (a swatch of its category's color, `seq-cat-*` by the category's index in code-point order, and its
  text); `width` by `as` (text 96, number 44, bar 56, chip 56), `title` the field. A column whose values all read as
  numbers (numbers, or text that parses as a finite number: a `#=GS` TAXID, an untyped table's field) draws and orders
  as numbers (`numericValues`), one holding digits past 2^53 − 1 as text in exact order ([data.md](data.md) "Data", Long
  integers); the data's own types are unchanged. Why: a Stockholm or TSV field is text, and a bar or an order over it
  means its numbers. **Fields** (`RowsLay.fieldValue`, by origin): `label`, `first`, the rows' own (`HeldCells.fields`:
  `#=GS` tags, an inline table's other columns), the measures (`length` the residues; `gaps` the row's `-`; `identity`
  to the reference row: the same residues over the columns where either row has one, a gap against a residue a mismatch,
  gap against gap and an insert on either side, a lowercase letter or a `.`, left out; `ColumnMeasures.row*`), then the
  fields of a records source whose system is the rows system (its `system` param, or its records' `target`:
  `/data/aln/(rows)`) joined by row key (a record's `id` names a held row by label, else its position is the row). Why
  that identity (PID1-like, over aligned positions): it does not inflate a fragment's identity by the columns it lacks,
  and an insert is no aligned position; the author may choose another. Only the fields a column or the order names are
  joined; one an own field or a measure shadows, or that a second source has, is not read and said once
  (`seq.render.rows.field`, info). The join is kept by the held rows, the prep and the entries' versions, compared in
  place. A missing value is an empty cell, a summary row's cells are empty; a field no held row has is said once
  (`seq.render.rows.column`, info) once no source that could join (its `system` the rows system, a runtime bound) is
  still to attach, or the view has settled (a source that failed holds nothing). Columns read held rows only (a lazy
  alignment's are empty). **The title row**: a rows layer with columns keeps a row of its own above its rows
  (`rows.columns.titlePx`, 16: its track grows by it; a `fill` band's rows take what is left; a text figure's every
  line), the titles in it (a figure's first line only), muted, the ordered field's marked `↑` or `↓`. Why its own: the
  titles never reach the track above, nor leave the page when the rows are a section's first track. A title hits as
  `column-title` by its drawn text (`state` its field: the viewer orders the rows by it). **Narrow** (EC-107,
  `fitRowColumns` in the view's layout, kept while the view, the width and the room it read are): what the view lacks
  for the data's least width (`rows.columns.dataMinPx`, 200) with every column at its own width is taken from the
  columns, the right ones first and then the left, each from the last written, down to `rows.columns.floorPx` (32) and
  then hidden; the label keeps its room. A chip in the title row names those hidden ("Species, Identity hidden";
  "Species +1 hidden" short of room, else its first name cut, its count kept, in the roomier band; no room for a name,
  the count alone, "2 hidden": a column is never hidden with no chip), on the side they live and never over the data
  box: hidden on the right only, at the end of the right columns' band (from the numbers' gutter at the least; the right
  titles cut for it); else, or with no room there, in the label column's title band, ending before its first left title
  shown (else at the label column's end). Why: a count of "columns" beside an alignment read as alignment columns, and
  the chip hung over the data. It hits as `columns-hidden` (`state` its text: the viewer's card lists each hidden column
  and why, "no room at this width"; a click does nothing: showing them is not designed). The widths reach the layer as
  `LayoutContext.rowColumns` (with the right columns' x); a text section's lines leave the right columns their room; an
  export attaches the sources that could join. A cell's text, its cut (kept by the column's room) and its widths are
  made once a row and kept with the resolved values: a layout once warm, a draw and a hover allocate nothing
  (`rows.quick.ts`).
- **Hits** (the header's through the band's gutter: a layer of two axes is asked there), written into one scratch hit (a
  hover allocates no hit object; a clade's element and extent made once a display): a cell is `cell` with its column
  (`position`) and row (`ySystem`, `yPosition`); a header's label is `row` (its `position` the data row on the rows
  system; on a row column's cell, left or right, the same with `state` naming its value, `Species: Homo sapiens`, made
  at layout); a column's title `column-title`, the hidden-columns chip `columns-hidden` (`LayerType.hitOutside`: what a
  layer draws outside its band, asked by `hitView` before a layout's chrome and the bands); a summary row `summary-row`,
  and `tree-node` the inner node whose branch segment is nearest within `TreeHitPx` (8, fixed: decided: a junction's
  size, a target a pointer finds) by distance to the segment, a wedge included (a leaf's branch hits none), each its
  element `{ owner: <alignment>, key: <clade name> }` and its extent the clade's rows.
- **One rows layer a section** (`seq.render.rows.second`, warning: the cursor has one row order); a rows layer draws in
  tracks and text sections only (`seq.render.rows.layout`, warning, elsewhere).
- **In a text section** (the ESPript figure's lines repeat the rows): the band is every shown row (its height the
  display rows times the layout's `heights.rows`), every clade unfolded (`seq.render.rows.text.unfolded`, info, when
  some are folded), no tree, no scroll; a lazy alignment there is drawn pending. Why: a fold would differ per line.
- **Hover** (a clade): a hit on a tree node or a summary row (`tree-node`, `summary-row`: its element the clade) lights
  the clade: its branches and wedges in the hover ink, one band over each run of its rows in the order (a folded clade's
  summary row alone; a pinned row's band at both its places, the scrolled rows' bands never over the pinned band). Why:
  the element is hovered, here and on linked sections.
- **Emphasis along y**: the hover tints its row's band (a pinned row's at both its places) and its column within the
  band and outlines the cell, and draws a column cell cut short whole in the `tip` pass only while the pointer is on
  that cell, on the copy under it (a pinned row kept in place is shown twice: the layer's last hit says which; the
  cursor on the row's header: all of them, on every copy it outlines), never from a hover on the row's data: on an
  opaque surface (the page's background, then the track's well, outlined in the hover ink, a squircle by the shape
  rule), growing right up to the view's edge where a longer text ends in an ellipsis (a number column's grows left); the
  selection's parts on the rows system as row bands, its rects of rows × columns as their cells, read over the display
  rows in view only (a binary search a row: a selection of any size costs the rows in view); a summary row draws the
  partial mark (the tint over the share of its rows selected, the outline when all are); the cursor with a row
  (`Emphasis.cursor.ySystem`) outlines its cell, or on its `part` `header` the row's label column (`labelX` to
  `numberX`), a squircle as the strip's (`squircleRadius`), on its own section only (`Emphasis.cursor.section`: another
  section of the system marks its column, as the strip draws a cursor without a row, and nothing while it is on a
  header); on the row it stands on (`cursorRow`: its own, a folded row's summary row, a hidden or filtered row's nearest
  shown), a pinned row's in the band and in its place. `displayLabel` is a display row's label whole (a summary row's
  `first +n`, `summaryMore` its count, which the header elides apart); `hitRow` the display row of the last hit (which
  copy of a pinned row a click was on).

### The logo

`render/logo.ts`: a conservation logo over an alignment's columns, a fixed track (`heights.logo`, 48) above its rows.
Each column's letters stacked lowest first by `logo_scale` (`bits`: log2(k) − H, k 20 for protein and 4 for nucleotides,
less the small-sample correction `(k − 1) / (2 ln 2 n)` with `correction: small-sample`; or `probability`), the band's
height the full scale; each letter placed and stretched with the glyph runs' per-letter y and vertical scale (its cap
height, 0.72 of its size). Its profile (letter frequencies a column, `gaps: ignore` or `count`) is computed from the
held cells, joined once and shared with the rows layer on one store (`readHeld`), kept by their version; over a lazy
alignment it is a source's to serve, and none is read yet (`seq.render.logo.profile`, info). Below 2 device px a column,
one bar a device column, the tallest stack there (the shared reduction's one-axis max, factor 2), in its top letter's
color. Its color is the alphabet's scheme by default, each letter's (and bar's) color made a glyph (`glyphAgainst`): its
oklab chroma raised, hue kept, to the floor `seq-logo-chroma` (a number token, `SeqTokens.logoChroma`: 0.12 in light,
0.10 in dark, `--seq-logo-chroma` in CSS) clipped to the sRGB gamut at its lightness, then moved in lightness to 3:1
against the track's surface (`seq-track`) by the `ink` rule; a color above the floor keeps its chroma, a grey (chroma
under 0.02: a gap, `missing`, a neutral) stays grey and only moves in lightness. Why a floor and not a second strong
color a class: a scheme names one color a class, and a pale cell fill has little chroma, so lightness alone is muddy.
Once per color and token table (the table's version, which hashes the floor, keys the memo). Hit: the column, the letter
under the point as the hit's `state`. It reads every row (a logo of the rows shown is not built: the package's TODO).

### The key

- `Renderer.frame` keys a frame by the model's hash, the view, the size and device pixel ratio, the viewport, the token
  table's version, the text metrics' version, the overlay's version, whether the view settled, the config, and the
  versions of the entries (and the coverages) the last layout read. An equal key keeps the layout and the lists and
  redraws the emphasis passes alone; anything else lays out again into the same buffers. Same inputs, same lists.
- **Per section** (`LayoutState.sections`): a section whose layout, view parts (model, size, ratio, tokens, text,
  overlay, settled, config, types, themes, held domains), top, transform, viewport (through its layout's `sameKey`:
  tracks start, end, top and bands) and reads (the entries and coverages it read, at their versions) hold is not laid
  out again: its placement and lays are drawn again into the frame's lists (one list a pass for the frame: a backend and
  every reader stay as they are; drawing kept lays is a draw, not a layout).
- The check compares the parts as they are (and the reads as arrays), building nothing: a hover allocates nothing. The
  key's text (`Frame.key`, `DrawLists.key`) is made when it is first read, of the lists as they are then: a caller that
  compares keys reads each before the next `frame` call. An emphasis redraw returns one kept `Frame` record, its fields
  set again. So a frame is valid until the next `frame` call (the lists are reused too): a caller copies what it keeps.

### Tooltips

`render/tooltips.ts` (`tooltipsAt(ctx, place, out, cap)`) and `render/tooltip-wants.ts`: the spec's words at a hovered
mark, as data; the viewer's `seq:tooltips` provider and an export's titles read them.

- **Tooltip tables wanted with what they decorate**: a `ranges` table no layer draws is wanted by no one, so each layout
  wants its tiles beside every section's axis (a strip's, a block's) on the table's system or reaching it by a path,
  carried back, at the level a layer there reads, its wants carrying the tooltip's address (bounded together, as a
  layer's), kept as the view's are. A view with no table wants nothing more. An export opens them with the view's
  sources (`viewSources`).
- **The place** (`TooltipPlace`): the hit's layer and item (by data) and the stretches under the mark (`parts`: the
  pointer's position on it, a cell's two, a pair's two ends, a bin's stretch).
- **By data**: the hit's item's own row, when the hit's layer is the tooltip's or its data is (a query over it too):
  looked up by key and start in the loaded list tile of its source holding it, its fields read by name.
- **By range**: every row meeting a part (overlap of one position or more; a zero-length row its position), a part
  carried onto the table's system through the model's paths (a note on the protein answers on its gene's codons); a
  `ranges` table at the finest level whose tile there holds a list, through the entry's interval index (built at its
  first lookup, kept with the entry: `meetingInto`, the matches past the buffer counted); an `address` table and MVS's
  rows (each an `(elements …)` form of its schema's columns alone, `rowAddress`) and `on` addresses located by the
  caller's `locate`, once a model (their addresses made once a model too). A row met by two parts (a cell's two
  positions, a pair's two ends) shows and counts once (EC-258). A tooltip's rows are in position order.
- **Rows**: a tooltip's one match a plain row, never cut; several are item rows (`item`), at most `cap` made, the rest
  counted in `out.more` (the card's `+k more`). The row's label is the tooltip's `label`, else the text itself. A table
  not yet come gives a `loading` row (EC-169); a failed one no rows, its tooltip in `out.failed` (EC-174).
- **Texts**: the template over the row's fields (`{}` the tooltip's `field`), a missing or empty one no row, cut at
  1,000. Markdown is the template's only: each value not a number has Markdown's escapable characters backslash-escaped
  first. The parse (`parseMarkdownInline`) is cached by text (64); its text nodes are cleaned after it (C0 and C1
  controls but tab and newline, U+202A to U+202E, U+2066 to U+2069), and a link is kept only in Seq*'s grammar
  (`!seq-…`, `isSeqLink`), any other is its text. `value` is the plain text (`markdownInlineText`), `rich` the tree when
  it has a mark or a link.

### The overlay's sources

- `OverlaySources(store, assets).sync(overlay, view)`: a dynamic annotation's inline rows are attached as a `seq` source
  under the node's address, and the nested sources the view's templates need (`overlay.nested`) through their runtimes;
  each kept while its node is the same store entry, detached when it goes (or changes), so a node's data lives as long
  as the node. One that cannot be opened is an issue (`issues`) while its node is held, opened again at the next sync,
  cleared when it opens or its node goes; `renderSvg` reports those left at its end. `hold(nodes)` holds in the store
  the nodes a layout shows and lets go of those it no longer shows (`dispose` lets go of all). On a shared store the
  overlay sources (a viewer's, an export's reading through it) share what one of them attached, never replace it: each
  claims what it needs, and the last claim let go detaches it, so an export ending never takes away a source the live
  view reads (and cancels its reads). One attached by another consumer (not an overlay's) is left alone.

### Backends

- **Recording** (`recordDrawLists`): a line a primitive, pass by pass, numbers to two decimals, colors `#rrggbbaa`
  (`none` for no color): the committed records' format.
- **SVG** (`drawListsToSvg`): a string, no DOM; passes as groups, clips as clip paths (a squircle clip the core's path,
  as the Canvas2D backend traces it), squircles as the core's path, images as `<image>`s
  (`image-rendering="optimizeSpeed"`: crisp; an attribute, since resvg ignores a style it cannot read) of a PNG data URL
  (`render/png.ts`: stored deflate blocks, synchronous, no DOM), fades as gradient masks, metadata as `data-*`
  attributes. Every text and attribute from a spec or data is escaped; a character XML forbids (a control but tab,
  newline and return, U+FFFE and U+FFFF, a lone surrogate) becomes U+FFFD, one for one, so a glyph run stays aligned
  with its x list. Ids take a prefix (`idPrefix`, name characters only), a metadata key is written only as a plain name.
  Held by hostile labels, ids, titles, fonts and metadata parsed back as XML (`_test/svg-escaping.test.ts`).
- **Accessibility** (`accessibility.ts`, `accessibleOf`; `SvgOptions.accessible`): an export's root is `role="figure"`,
  `aria-labelledby` its `<title>` (the spec's `title`, else `Sequence view`) and `<desc>` (the sections, their systems
  and track counts, and how many items are not named); over the picture a group `data-seq-accessible` holds a
  `role="group"` a track (`aria-label` and `<title>`: its label, its item count and its section) and in it a
  `role="img"` a named item (`LayerType.items`, which the ranges, secondary, variants, rows (a row an item: its label; a
  folded clade's summary row by its summary label, `HBA +12`) and pairs (a pair an item) layers have: the label, else
  the key, with its extent, 1-based and inclusive: `DNA-binding, p53 94–292`, its system by its name, one a source's
  node brought too, `systemName`: a transcript's protein, never its address nor its row's index, `itemWords`), then a
  `role="img"` a highlight (`Highlight 1: 10 positions, p53 11–20`). A track names at most `MaxNamedItemsPerTrack` (200)
  items and a figure `MaxNamedItems` (2,000), saying "n more not named" on the track and in the description (a figure of
  2,000 named items adds about 190 bytes each: roughly the size of the picture itself for dense ranges). Each box is
  `fill="none" pointer-events="none"`: the layer never takes a pointer from the picture beneath. Why boxes over the
  picture and not marks with names: the draw lists carry no semantics, and a layer's items are already what the hit test
  names. **Ids**: the default `idPrefix` is a hash of the spec, the title, the size, the token table, the view, the
  highlights and the selection, so exports that differ in them can share a page; two equal exports share their ids, and
  a host inlining both passes each its own `idPrefix`. The viewer's announcements use the same words (viewer `_spec`,
  Announcements). A values layer's reference lines are said in its layer's ARIA description (`LayerType.summary`:
  "reference line at 7.3 (genome-wide)" a drawn line, Layer types, `values`).
- **PNG** (`renderPng`, `export-png.ts`): the SVG export rasterized, so a PNG is the SVG's picture (the same options,
  the same figure); the rasterizer is a port (`Rasterizer`: the SVG string and its size and `scale` × `dpr` to PNG
  bytes) so the core carries no native code, and the application composes one (the render CLI's, `cli/seq-render`, over
  resvg). The SVG paints its own background, so the pixels are opaque. A rasterizer loads no system fonts: the text is
  drawn with fonts bundled for the metrics the layouts measure with (Liberation Sans and Mono for the bundled table's
  Arial and 600-advance mono), so the same SVG draws the same on every machine. Why rasterize the SVG and not draw the
  lists again: one picture, one set of tests; a second renderer would drift. Held by the render CLI's probe pixels per
  track in both themes (`cli/seq-render/src/_test/png.test.ts`).
- **The render CLI** (`seq-render`, `cli/seq-render`): a spec file (JSON, S-expression or MessagePack, by content) to an
  SVG or a PNG, its assets read under `headlessAssetPolicy` (files under the spec's folder, no network unless
  `--allow-host`; a spec's `uri` is untrusted), its issues printed one a line to stderr, exit codes 0 done, 1 spec, 2
  usage, 3 unsettled, 4 file, 5 internal. Cold start, process start to a written file for p53's tracks, under 1 s (about
  0.12 s), held in the heavy lane.

### Export

- **Navigators** (`navigators`, else the view's `export.navigators`, else `omit`): included, each shown navigator is
  stacked by `place` around the view (top and bottom across it, left and right along it, a miniature at its size) as a
  group with its windows' `<title>` (`Window: chr17:7,666,403–7,672,402 of chr17`) and `data-navigator` its id, its
  windows outlines and wash, no handles, hover or idle state; the rails drawn as plain windows (no grips, no idle
  state); the export opens the navigators' sources and waits for their wants, colors by the view's held domains.
  Omitted, no rail either (no slim row: a viewer's export is its picture without its chrome). Why omitted by default: a
  window is session, not a figure.
- **Titles** (`titles`, else the view's `export.titles`, else `name`; `render/export-titles.ts`): an exported item's
  named box (its `<title>` the tooltip and the accessible name) says its name, or with `card` its composed card as plain
  text, a line a row: a viewer's providers (`cardTitle`, the viewer passes its own), else the spec's tooltips alone
  (`tooltipsAt` over the item's extent). Items only: bins, image tiles and summaries get none (a bin's rows depend on
  the zoom the figure froze). A provider call an item, once an export, never a frame's; its size about the rows' text an
  item. Why `name` by default: a figure's size as before.
- **What the layouts place** (`figure`): a text section draws every line, its box its content; `size.height: 'auto'` is
  the sections' content's height (measured from a first layout); a ring's window only with `window` (the view's
  `export.window` when absent, false: an exported map is a figure).
- `exportSvg(spec, { size, types, layouts, navigatorExport?, … })` draws with what it is given (none of a kind when
  absent: each layer said); `renderSvg(spec, options)` is `exportSvg` with the built-ins (`BuiltInLayerTypes`,
  `BuiltInLayouts`; `NavigatorSvgExport` and `BuiltInNavigatorPictures` a lazy chunk, loaded when the export may include
  navigators: `navigators: include`, or a view's `export.navigators: include` and no `omit`; why: a figure with none
  bundles none of their drawing) unless the options name their own. Included navigators are drawn by the
  `navigatorExport` part (`render/navigator-export`); without one an export asked to include them leaves them out,
  `seq.render.navigator.export`. `pictures` is the one source of what a `content` may name: given, or with
  `navigatorExport` (none: `{}`), the view is resolved with `kinds.pictures` its names, so a picture drawn as the axis
  is always said.
- **Call options** (`RenderSvgOptions`; options of a call, none a viewer setting or a spec param):

  | Option                                                                      | Default                                                         | Why the default; the alternatives                                                                           |
  | --------------------------------------------------------------------------- | --------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
  | `size`                                                                      | required                                                        | CSS px; `height: 'auto'` the sections' content's                                                            |
  | `viewport`, `viewports`                                                     | the fit view                                                    | a window of display units for every leading section, or positions a section; a viewer's sections by address |
  | `view`                                                                      | the spec's first view                                           | an export names one view                                                                                    |
  | `window`                                                                    | the view's `export.window`                                      | a ring's window drawn; false: an exported map is a figure                                                   |
  | `legend`                                                                    | the view's `export.legend`                                      | `none`, `below`, `right`                                                                                    |
  | `navigators`, `navigator`                                                   | the view's `export.navigators`, else `omit`; `DefaultZoomStrip` | a window is session, not a figure; `include` stacks them by `place`                                         |
  | `cvdSafe`                                                                   | false                                                           | an export draws the figure's colors unless asked for the reader's substitution                              |
  | `folds`                                                                     | each rows layer's `collapsed`                                   | a viewer passes its own, as it passes the selection                                                         |
  | `selection`, `emphasis`                                                     | none                                                            | an address resolved by the export once settled; emphasis as the viewer draws it                             |
  | `idPrefix`                                                                  | `s` and a hash of what the export depends on                    | exports that differ can be inlined in one page; equal ones share ids                                        |
  | `theme`, `tokens`, `text`, `dpr`                                            | `light`, the built-in tokens, the bundled metrics, 1            | a reader's theme and metrics                                                                                |
  | `config`, `resolve`, `bounds`                                               | the defaults (`DefaultRenderConfig`, `DefaultSpecBounds`)       | overrides field by field                                                                                    |
  | `runtimes`, `assets`                                                        | inline data through `seq` only; `NoAssets`                      | nothing read unless the caller allows it (security)                                                         |
  | `timeoutMs`, `clock`, `store`                                               | 10 s, real timers, a new store                                  | one deadline; a viewer's store and clock to share its data                                                  |
  | `types`, `layouts`, `sizings`, `trackSizing`, `registry`, `navigatorExport` | the built-ins in `renderSvg`, none in `exportSvg`               | the composition's registry; a minimal composition passes its own                                            |

- `renderSvg(spec, { size, viewport?, runtimes, … })`: checks the spec and opens its model (`openModel`,
  `scope: 'view'`: the sources its view reads, `attachSources`: inline data through `seq`, a source node through its
  runtime, a template's source, the source of a numbering a layer names, which no layer's data does: a ruler's; assets
  refused unless a reader is given, `NoAssets`), wants through a want set of its own (EC-125), each round reads the
  overlay and syncs its sources (let go at the end), lays out until its wants and the store's node version hold, waits
  for them to settle, and draws once more with the view settled. It waits for its view's wants alone, never their
  margins.
- **A spec with an error** is drawn as the canvas draws it (what resolves), its errors said in the picture's `<desc>`
  (`code at address: message`); a spec past the bounds (`seq.lang.bound.*`) stays a blank document with the issues, for
  resolving it is what the bounds guard. Why: a picture of what a spec says beats none while the author fixes a mistake.
- **One deadline** (`timeoutMs`, 10 s, on `clock`: real timers by default, a shared store's clock or a fake one) covers
  opening the sources and settling; past it the opens are aborted and the export is `seq.render.unsettled`. The model
  and view resolved again are taken only when the opening wins the race with the deadline: a source that opens later
  never swaps the model under a render (the first resolve's, its lengths pending, is drawn).
- **A selection as an address** (`selection`): resolved by the export itself once its data settled, over its own store's
  nodes (`overlayQueryModel`), and drawn with `emphasis.selection`; what it named is `selection` in the result (absent
  with its issues when it named nothing). Why: an export is a consumer of an address of its own, not a copy of a
  viewer's Location.
- **The selection drawn is projected** onto the linked sections by the export (`projectOntoView`), unless the caller
  gives `emphasis.projected.selection`: the export shows on the gene what a viewer shows there.
- **A viewport in positions** (`viewport: { positions: { <section>: [start, end] } }`): each section's window read
  through its axis (`nearestOffsetOf`, its direction and pieces), so a caller (the render CLI) needs no knowledge of
  them; the frame's `viewports` by section address. A section of blocks takes `{ system, position }` ends
  (`[{ system: chr16, position: 90.1e6 }, { system: chr17, position: 1.2e6 }]`), read through its places (`unitOfPlace`:
  a position no block shows, the nearest shown edge). Offsets (`{ start, end }`) as before.
- It answers `{ svg, settled, issues, lists }`; the SVG records whether it settled and the open domains it computed, an
  empty `<g data-section data-direction data-pieces data-y data-height>` a section (the draw lists are grouped by pass,
  not by section: these say what each axis is), a section of blocks' holding an empty
  `<g data-block data-system data-direction data-scale>` a block (`data-assembly` its assembly's address on a section of
  assemblies), and its ids take a prefix (`idPrefix`, by default `s` and a hash of the spec). On a shared store it
  reports only the issues of the sources it attached.
- **Folds** (`folds`, by a rows layer's track address): the clades the export folds (a viewer passes its own, as it
  passes the selection), else the layer's `collapsed`; a frame's `FrameInput.folds`, part of its key by identity.
- **A ring's window** (`window`, the view's `export.window` when absent, false): an export is a figure (`figure`), so a
  ring's window is drawn only when asked.
- **Legends** (`legend`: `none` by default, `below`, `right`; a view's `export.legend` when the option is absent): a
  band outside the data box with the view's merged legends; each shared scale's domain as drawn is recorded
  (`data-seq-scale-<id>`). `cvdSafe` draws the reader's substitution.

### Issues

- `seq.render.*` (`RenderIssues`): `rows.reduced` (info), `rows.clade` (info), `rows.text.unfolded` (info),
  `logo.profile` (info), `rows.order` (info), `rows.lazy` (info), `pairs.limit` (info), `pairs.filter` (info),
  `pairs.systems`, `grid.systems`, `layer.axes`, `rows.layout`, `rows.second`, `view`, `color`, `theme.channel`,
  `theme.scheme`, `theme.measure`, `theme.color`, `scale.log` (info), `reference.outside` (info), `legend.unlisted`
  (info), `filter`, `line-style` (info), `numbering`, `numbering.fallback`, `numbering.limit`, `numbering.source`,
  `numbering.rows`, `layer.type`, `layout`, `layer.letters`, `axis.pending` (info), `text.lines`, `follow.leader`,
  `follow.blocks`, `ring.image`, `follow.cycle`, `source`, `template.limit`, `unsettled`, `navigator.of`,
  `navigator.path`, `navigator.rows` (info), `navigator.layer` (info), `navigator.export`, `layer.hover` (refused at
  registration: Emphasis, The hover contract); a test checks the catalog.
