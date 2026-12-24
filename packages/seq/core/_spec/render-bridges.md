# @molstar/seq-core: render: bridges, pairs, grids

Part of the specification indexed in [README.md](README.md).

This file continues "Render", which begins in [render.md](render.md).

### Bridges

A bridge's band and its ribbons (Resolved view, Bridges). The bridge chunk (`bridges.ts`, `layout/bridge.ts`,
`pairs-ribbons*.ts`) is lazy and composed: the built-ins call `registerBridges` (`bridge-load.ts`: the band's room, the
pairs layer's region reader, and the chunk and the view's pass loaded through `withViewKind('bridge', …)`, Resolve, Lazy
kinds), so a model whose spec holds a bridge waits for them as for the genome chunk, a view without one loads none of
it, and a composition without the built-ins (the minimal viewer) holds none of it: the layout reads `BridgeHooks`
(`bridge-hooks.ts`), empty there. Eager are the language's kind, the `ResolvedView` fields, the hooks in the layout, the
draw, the hit and the export (one optional call each, on `ViewLayout.bridges`), and `Hit.bridge`. The chunk takes the
pairs layer's prepared form and its region reader through the composition (`types.pairs.prepare`, `BridgeHooks.region`,
`.state`), so it imports none of the pairs modules (a module the entry shares would be loaded with the entry); its code
`seq.render.bridge.unplaced` is its own catalog (`RibbonIssues`).

- **Its room**: a placed, shown bridge takes its `height` (`bridges.height`, 96, when absent) and a section gap above
  the section below it in the stack; its band is the box from the upper side's foot to the lower side's top across the
  data box (both gaps included). Hidden or not placed: no room, the sections stacked with their gap.
- **Laid out after its sides** (`layoutBridges`), each layer of `scope: 'bridge'` (`RibbonsType`, the `pairs` layer in a
  bridge; drawn where the composition has `pairs`) with a `BridgeLayoutContext`: `box` the band, `section` and `axis`
  its `a` side's, `bridge` its `BridgePlacement` (the band, two `BridgeSide`s: the y of the edge facing the band, the
  page x of a range on a system the side shows), its index and id. Its key is its sides' layouts and its prep: a pan of
  one side lays out that side and the bridge only (counted); a source read by region is laid out each frame.
- **An end's x** (`BridgeSide.extentInto`): each place of a block showing the system (every block over the range, a
  block's pieces clipped; a reversed block's first position the larger x), through the row's `xInto` (a section without
  blocks: its transform's `x`); past the window toward its true x, clamped one data box past the side's edge (EC-129); a
  part in a hidden stretch at its break's hairline; no block over it: no place.
- **Which side an end is on**: the data's `a` end on the bridge's `a` side when that side shows its system and the other
  side the `b` end's; else turned when the sides show it so; `mirror` adds the swap (one genome against itself). An end
  on a system neither side shows: not drawn, counted, `seq.render.bridge.unplaced` (info, once a layer, the first
  systems). Its system shown and its range on no block: a **stub**, a taper from the placed end into the band for
  `ribbons.stubShare` of its height, hit as the pair.
- **A ribbon**: its sides cubics with vertical tangents, controls at a third and two thirds of the height, so a side's x
  at height `u` is `x_a + (x_b − x_a)·S(u)`, `S(u) = 3u² − 2u³`; a side joins corresponding positions (the `a` end's
  first to `b`'s first when the strands' product is 1, to `b`'s last when −1): crossed exactly where GA's rule says, by
  geometry (EC-206). Each end at least `ribbons.minPx` device px, widened about its middle; both under it, one curve
  (`shape: line` forces it). **An alignment's blocks merge under a pixel**: consecutive items of one alignment (one
  `row`, read from its key `r<row>|…`, RR's identity) of one orientation and strand, on the same blocks, under one
  device px apart on both sides are one ribbon, their hull on each side (its rank their sum); where a gap reaches a px
  it parts. Filled at `ribbons.fillOpacity` in the layer's colour, no outline, widest first (by its ends' widths), so
  narrow ones lie on top. Colour by default `field block` of the end on the bridge's `a` side over that side's block
  domain (EC-218: a side without blocks is one block, one colour); a ribbon's built-in fields are `block`, `system` and
  `orientation` (`same`, or `inverted` where its ends' strands differ: a crossed ribbon), a palette listing no values
  over `orientation` taking both in that order, so its legend keys both whichever is drawn; a column of the data named
  `orientation` wins (its values, its painted list), the built-in read only where the data has none. Why a field: a
  reader tells an inversion from a same-strand block or a translocation by its colour, keyed as every other channel is;
  a bin by its weight (`ribbons.binOpacity`, square root over the bins). Past `pairs.maxArcs` **a side** (its reads'
  ribbons after ownership; each side its own, so a side at the fit never pushes the zoomed side's items out) the most
  aligned length is kept (its length, a bin's weight; ties by width), the rest a density strip along each edge
  (`seq.render.pairs.limit`).
- **The hit, closed form** (`hitRibbons`): at the point's height `S(u)` is one value; each ribbon's sides are one
  multiply-add, the point in it when its x lies between them (widened to `pairs.hitPx` for a thin one), scanned last
  drawn first; nothing allocated (a property test: the hit is the sampled polygon's topmost cover). The hit is the drawn
  run: the pair's element (a merged ribbon's first block) and both ends' extent (a merged ribbon's hull, made on its
  first hit), its card's and its selection's.
- **Emphasis**: the hovered ribbon at full opacity outlined in `seq-hover`; the ribbons with an end at a hovered
  position or in the projected hover outlined; the selected (its elements, or an end in the selection) in the accent.
  Clipped to the band. Warm draw and hover allocate nothing (`bridge.quick.ts`); 4,096 ribbons a frame under 8 ms and a
  hover under 2 ms (heavy, `bridge-time.test.ts`).
- **Reads** (`pairs-ribbons-read.ts`): held pairs and a segments map's runs whole. A source's pairs by region **on each
  side**, on the systems it shows (its name in the source; over assemblies each block in view its own sequence's read,
  `pairs-assembly.ts`), its window at its own level (bins, or items once they fit: the pairs layer's reader, a state a
  side), the wants of both one layer's (`maxTilesPerLayer` over both). A **sided source** (`SystemInfo.side`) is read on
  the end the side shows: the access plan carries the side (`AccessPlan.side`, `LayerSource.side`, the wants' `side`),
  an assembly's sequences on its end's side (one genome against itself: either, by the bridge's side, each side's names
  planned apart, `AnnotationEntry.bySystemB`: `chr17` on one side may be `17` on the other), and a listed name's unit is
  keyed by its side and name (`sidedName`), so `chr1` of two genomes stays two. `mirror` over one genome's sided source:
  each side reads both ends, each read drawing the ribbons whose end on its side is the end it read. **Each pair drawn
  once, by ownership**, by data system: the near side is the finer read (items finest), the bridge's `a` on a tie; `R`
  its windows as its reader read them (`RegionState.windows`: `dataRegions`, projected through `back`, sorted and merged
  near, so a few a system on a collapsed axis, EC-33) widened outward to the far level's grid (items: the windows), read
  again over `R` at the near side's own level (the reader's `over`: no gate, never coarser than the far level, a state
  of its own), its wants asked only when they fit the layer's bounds beside its others (a refusal for them would
  flicker). While that read is not whole (pending, failed, past `maxTilesPerWant` or the layer's bounds) the widening is
  the far side's own bins: `R` is the near window shrunk to the far grid, and the near side also draws a pair anchored
  in its window whose far bin is out of the far window, so nothing is owned and unread, nothing drawn twice. The near
  side draws every ribbon whose end on it starts in `R`, the far side those whose end on it starts in its window and
  whose near end does not start in `R` (a binary search a system). A side with nothing read (its tiles pending, failed
  or refused), or no block in view (never a read kept from before), takes no part: the other draws all it reads. **An
  assembly read's prepared rows are kept by its key**: the mode, the level, each entry's unit, tile and version, **and
  the positions in view**: the rows hold only those with an end in view (rows kept by the tiles alone, ownership cutting
  them by the windows, let a side pending beside the loaded one draw rows out of view: `bridge-sides.test.ts`), so the
  same tiles under a moved window build again, a pan's cost (FX28: rows kept past their window left ribbons missing on
  the canvas, the export laying out afresh). Levels nested, so no far bin straddles `R`: property tests (every block
  over a whole far side drawn exactly once, by its item or its bin; over two genomes at every pair of windows and
  levels). A side of blocks over no assembly: one read, on the `a` side's window. **Pending** (EC-169): each side's
  bins' tiles not loaded (`RegionState.pending`) are the pending hatch along its edge (4 px stripes every 8 px,
  `seq-pending`), so a bridge waiting is never an empty band. Not built: the items gate per side after ownership (a
  side's bins are counted before it), an assembly side's hatch.
- **Export**: a bridge is an empty group (`data-bridge`, `data-a`, `data-b`, `data-y`, `data-height`, `data-count`)
  after the sections' (written by the chunk, `BridgesLayout.svg`); its ribbons are the passes' paths (two cubics joined
  by lines, closed).
- **Its ribbons as data** (`BridgeLayout.ribbons()`, `BridgeRibbon`): each ribbon drawn, topmost last, by the bridge's
  sides: its system, positions (a merged ribbon's hull) and drawn px extent on `a` and on `b`, `reversed`, its pair's
  key and its aligned length, a stub's unplaced end (`stub`), a bin pair's level and count (`bin`, `count`). Made on
  each call (a command's, never a frame's): what the viewer's align, select across and cursor read, so the viewer never
  reads the ribbons' arrays; `ribbon(key)` builds the topmost of one pair alone (a hover's card).
- **A ribbon joins corresponding positions**: each place of its `a` end (a block's piece of it) is joined to its image
  on `b` through the pair's own linear map (reversed on a minus strand), cut by `b`'s places in turn, so a pair over
  block edges on both sides is a ribbon a corresponding piece, never the cross product of the ends' pieces; a piece of
  `a` whose image no block shows is a stub. An end on a sequence of an assembly the side shows that its `include` leaves
  out is a stub too (`BridgeSide.holds`), never unplaced.
- **Kept across frames**: a bridge's layer is laid out again only when a side's layout, its prep or (a source read by
  region) the store entries it read (their versions, recorded as it reads) or `settled` changed; kept, it says what it
  said and wants what it wanted. So a pan of an unrelated section lays out that section alone.
- **The bands' room** (`bridgeRooms`) is the chunk's: a view with a bridge waits for it. A composition listing the pairs
  type without `registerBridges` resolves a bridge to `seq.view.bridge.unregistered` (a warning), its sides stacked.

### A liftover

`render/lift.ts`, loaded with the genome chunk (a liftover is over assemblies). Two doors, one a layer: the view's,
`liftedData` in `view/layer-data.ts` (`view/lift.ts`'s `liftOf`, placing a layer lifted), and the render's, `Lift` in
`render/layer-data.ts` (its source, its items, its projection and its places). Why two: the view is below the render, so
the render's door cannot serve it. A lifted layer's items (Resolved view, A lifted layer), read by `readItems` as any
items layer's, its rows on the block's system. Why lazy: a reader that never opens a genome pays nothing (the door's
cost to the minimal viewer is the names the chunk imports from it).

- **The runs by the near end**: the map's source read as items tiles on the block's system by `lift.side`
  (`RegionRequest.side`: `b`, the map's `to`), the window's span at the finest level whose tiles a want's bound holds;
  each row a run from its far end to its near end (its direction the ends' relative strand), once across tiles (by
  `row`); a row of unequal ends is no run, left out and said (`seq.render.lift.run`, info, by count). Why the near end:
  the block's window asks for the runs that land in it, and the `seq` runtime indexes both ends, so it is the bridge's
  read again (no second read).
- **The data along them**: the window carried back along each far system's runs onto that system, the data read there as
  items (its plan by the far system: `bySystem` of the data's annotation, matched to the runs by the name the map's
  source lists), each row carried forward: a row an image, an item's images its rows (EC-20, a duplicated stretch drawn
  in both places), a part with no image not drawn (EC-21: a deletion), an inverted run's image in its order. A row's
  images joined where its runs' targets meet in one direction (one image across adjacent runs). Its coordinate fields
  carried too: `thick_start`/`thick_end` through the runs, clipped to each image (an image with none of it is thin); its
  strand (the field, else the table's) turned by an inverted run; the other fields as they are. Why: the gene line draws
  the thick part and the chevrons from them, and the card reads the strand (in old coordinates they would draw wrong).
  Pending and failed spans are the runs' and the far reads' carried onto the block. No density tables: the far data is
  read as items. Not built: a lifted item's ends drawn square where a run cuts it (each image is round), lifting over
  single sequences (assemblies only), `mapSummary` and the builder's `liftover()` (deferred).
- **Kept** by the entries read: the runs (by-far maps, their `RunsLinear`) while the runs' entries are the same, the
  carried rows while the far reads' entries are too; a layout with neither changed copies the kept rows. A pan of the
  new section lays out that section and the bridge only, and costs no more than the same layer read directly.
- **Its track's height**: a lifted layer's lanes are known as a source's are (Track heights: partial, grown as the view
  settles, under its blocks' one key). Not by its reachable region: that would read the runs and the far data over the
  whole section again.
- **Projection** (`lift-project.ts`, `regionProjector(store)`: a `RegionProjector`, Resolved view, Projection): a part
  on one end's sequence carried to the other's through the runs in the items tiles the store holds at any level, read by
  that end (the lifted layer's and the bridge's reads: no want of its own, so a hover never reads), its version the
  store's; its answers kept for that version (a ring of the last ranges), so a warm hover allocates nothing. Both ways,
  and symmetric (EC-20): an old gene lights each image; an image lights the old gene and, through it, the item's other
  images (one step back and out: `projectOntoView` carries a part onto its own system through `regions` too). Its
  `places` name an item's places for a card, the same from the item or any image (at least two; a place a colinear chain
  of its runs: in the source's order, on one sequence, one direction, each after the last on both ends; a run over a
  source position already placed (a duplication), another sequence, a turn or a step back starts another. So an
  insertion on the new side longer than the item splits none, and a duplication starts a second. Why by the runs, not by
  distance: a distance rule splits an item an insertion longer than it crosses).

### Lanes and Hits

- **Sticky lanes** (`StickyLanes`): an item keeps its lane while it is in view; a new item takes the first lane free
  over its extent; repacked only when the view settled and a fresh packing needs fewer lanes, or places an item packed
  first (`assign`'s `first`: the gene line's `marked`, a canonical transcript) higher than its kept lane. Why: items
  must not jump when a neighboring region arrives; but the packing order is the data's word (a canonical item first in
  its gene's stack), so one that arrived after its neighbours (a file read a page at a time) takes its place once the
  view rests, as an export of the view lays it out (the storybook's `lanes-twin.test.ts`: every story's settled canvas
  and SVG, item by item).
- **Hits go through the placement**: the section under the point, its layout's own marks (`hitChrome`), then the point
  placed (`at`, reading the page point from an array as a layer's `hit` does, and the strip-frame x through the axis's
  `inGapOf` and `unitInto`: a number passed to or returned from a call that is not inlined is boxed, so placing a point
  allocates nothing on any axis, grouped too, and a grid cell's `hitView` nothing past its caller's call; a text
  section's `hitView` still allocates in its other hit paths, the package's TODO) and the band's layers, topmost first,
  each `hit` with the point in the strip's frame; a layer's hit box is in its strip's frame, so every drawn mark keeps
  its hit box through the warp. `system` is the strip's; `block` its index in the section when the section has blocks;
  `target` `window` (with its `part`) or `row` (a gutter's row) for a layout's marks.
- **A bin hit** carries `bin`, the level read in positions (absent at 1): a pairs bin's, flat, so a card computes the
  bin's ranges and a hit allocates nothing.
- **A bridge's hit** carries `bridge`, its index in `ResolvedView.bridges` (absent elsewhere), `section` the bridge's
  id: a page point in a band is the bridge's (its topmost ribbon, else none), tried before the sections; `bridgeAt`
  gives the band under a point (−1 none) for the viewer's pointer over a band where no ribbon is hit (Bridges).
- **Hits** are `{ layer, section, element?, extent?, hull?, position?, system, ySystem?, yPosition?, target? }` (flat: a
  hit of two axes, a rows cell or a grid cell, is the target `cell` with `ySystem` and `yPosition` set, so it allocates
  nothing; `row` a rows header, `tree-node` a tree's node and `summary-row` a folded clade's row, their element the
  clade; `column-title` a rows layer's column title, `state` its field; `columns-hidden` its hidden-columns chip,
  `state` its text; `header-slot`, `header-state`, `header-label` and `section-header` a header's parts, `state` the
  entry's name, `layer` the track's or the section's address: Track headers): `layer` the layer's key (its address, else
  its track's and `:index`), `section` the section's id, `element` an item's `{ owner, key }` with its `extent` (a
  Location on the data's system), `position` on the section's system. Cells by arithmetic on the axis; items by
  `LaneIndex` (a lane's marks by left edge with a running maximum of right edges). In a track, the topmost layer with an
  element under the point wins, else the topmost with a position.
- **Targets are closed**: `HitTarget` (`render/layer-type.ts`) is a closed union of the built-in layouts' and layers'
  targets; an extension's layer type answers `hit` with an element, a position or both, never a target of its own. Why:
  the viewer's behaviors switch on the targets, and an extension's gestures are its own behaviors over its own commands.
- **What a break hides is not dropped** (fixed): a `ranges` layer reads the stretches its breaks in view hide too
  (`dataRegions(src, axis, true)`), and its items wholly in one draw one tick on the break a lane in the break ink,
  whatever their number (`ticks`: x, lane, count, the hidden stretch), hit as the break (its `count`); a Location there
  (a projected hover, a selection, a highlight) lights the break. An end of a range on a piece's edge at a break is cut
  there (square). Why: drawing is checked against the data, an item in view with no mark is a lost item, and one tick a
  lane keeps the marks bounded by the screen.
- **A break** is hit within 3 CSS px of its notch above the band (and on a tick of the items it hides):
  `{ target: 'break', layer: <section address>, section, system, position, extent }`, `position` the section's position
  at its edge, `extent` the hidden stretch (`breakHit`); on data the cells and items beside it win (they touch; the
  hairline has no width of its own).
- **Every drawn mark has a hit box.** A `ranges` layer indexes each item's own marks (every lane, every piece), not the
  drawn ones: at `bars` a run merged from several items is hit by the item under the point, its gaps (under a device
  pixel) by the nearest within a device pixel, and the hover outlines that item's own marks inside the run. An item's
  hit carries its `hull` on the section's system (every piece carried along the layer's path): what a focus on it shows,
  where its extent is on the data's system (a domain on its gene, a transcript's domains from a nested source). Why: a
  run drawn as one mark but named by no item was a box with no hit and no hover.

### The pairs layer

`render/pairs.ts` (`PairsType`, `scope: 'section'`, fallback `ranges`): a `pairs` entry's items, each two ends.

- **A segments map as its data** (`pairs-lay.ts`, `segmentPairs`): its runs as held pairs, `a` on its `from` system and
  `b` on its `to` (Resolved view, Bridges), owned by the map's address: arcs in a track, ribbons in a bridge.

- **By region** (`pairs-region.ts`: a `pairs` node with a `source`): the frame's pairs are read through the store on the
  layer's first system: bins at a pixel's level, always; items once the gate opens (Data, the level rules), drawn with
  no gap (bins until they land, EC-169); every row of the tiles read (a tile is uncut: a pan inside its tiles builds
  nothing, and an arc across the view is drawn), each once across tiles by the **anchor rule**: a tile holds every row
  with an end on the layer's system in it, so a row is taken by the first loaded tile (by start) that holds it, no key
  made (the gate's counts over the view use it too, so a layout allocates nothing a row read); a pair found from its
  other end turned round. A **bin pair** is one arc between its bins, stroked by its count (`pairs.binStroke`, 1 to 6
  CSS px, the square root over the counts in view), twisted where its relative strand is −1, its extent both bins, its
  hit `bin` the level; past `pairs.maxArcs` the strongest are kept (by count, ties by span), the rest the density strip.
  What is read is kept while the entries read are the same (a warm frame builds nothing).
- **Over an assembly** (`pairs-assembly.ts`: `pairs.a` an assembly, read from a source): each block in view (a strip; a
  block under a device pixel has none, the joint small-blocks rule) reads its own sequence's tiles; one level for every
  block (the finest a block in view needs: a section unit's pixels over its block's scale), coarser while the blocks'
  wants together do not fit the store's layer bounds, then "zoom in"; the gate as on one system. A row is found from
  either end's block and taken once (an item by its id and ends, never its row: a source numbers each sequence's rows
  apart; a bin pair by its bins), each end on the unit its listed name is (`PairsData.aUnit`, `bUnit` over the
  sequences' systems, `PairsPrep.endUnits`), so a chord joins two chromosomes (the genome ring) or two genomes. Inline
  pairs over an assembly (`a_name`, `b_name`) are held (Resolve, Assemblies), each end on its sequence's unit.
- **Held pairs past the gate** (`pairs-held.ts`): a held table (no complex's units, no grid; over an assembly on its
  blocks, each end on its unit) whose pairs the arcs reach (an end in view, across it, or both within `reach` past one
  edge: never fewer than the layout draws, so the window crossing the gate never bins by device column) pass
  `pairs.maxArcs` is binned as the store's summaries bin a level-1 source (levels `summaries.factor` apart up to the
  longest system, each from the one below, only those halving the rows below kept), at the level a source's bins are
  read at (`boundedLevel`: the coarsest kept no wider than `pairs.binPx` device pixels, over blocks the finest block's),
  a bin pair an arc stroked by its count. The pyramid is a prep's (the pairs the filter shows: rebuilt with it), each
  level built when first read and kept; the assembly's part (units as the bins' systems, the blocks' scale) loads with
  the genome chunk (`OverAssembly`). Why: a held table and the same pairs from a file are one picture (one reader,
  region-reads Decided 7).
- **The reader** (`pairs-reader.ts`, `readPairs`, `PairsReader`): the three reads above are one reader of a pairs node,
  the layer reading through it with the pairs config and an extension's layer type with its own numbers
  (`PairsReadOptions`: `binPx`, `gate`, `hysteresis`, `sum`; `pairsLevels` takes the gate beside the bin width and
  returns it). `sum` names a numeric field held bins sum beside their counts (a column of its name in the bins' data, a
  pyramid a field): what an extension's layer may be wide by. A no-op for bins read by region (a source's bins carry no
  sum: the layer counts, and says so). Its state is its owner's (a lay, a bridge side, a `PairsReader`), so two readers
  of one layer at two gates never share a read. It gives `PairsRead`: the rows, the bins' level and counts (absent:
  items), over an assembly the ends' units; `waiting` says a bins' tile it wanted is still to come (a region's or a
  block's; a failed one is not waiting), so a layer tells pending from empty when the view has settled before this
  frame's wants were asked; `failed` says one failed (a source whose opening failed among them), so a layer tells failed
  from pending. Why one reader: what the pairs layer draws and what an extension draws over the same data are the same
  bins and items, read once each by one rule (the extension's gate its own: it gates at what it draws).
- **A bin pair's element** (`Key.key`, what a selection and a bookmark keep):
  `bin:<a>:<aBin>|<b>:<bBin>|<strand>|<category>`, `<a>` and `<b>` the ends' system names as the source gives them
  (empty: the request's system), `<aBin>` and `<bBin>` the bins' indices at the level read (positions `bin × level` to
  `(bin + 1) × level`), `<strand>` the relative strand (−1, 0 or 1), `<category>` the bin's `category` (empty: none).
  Why the level is not in the key: the hit carries it (`Hit.bin`), and a selection made of a bin is its rect, not its
  key (`(rect …)`, the design's).
- **Arcs**: each end placed with `ctx.place` (page x), the apex in its band (`side`: `above`, `below`), never flat; the
  height by span against the widest in view (`height: span`), so nested arcs nest and the widest fills the band. On one
  line (a track, or a row of blocks whose strips share a top, `dy` and the pairs' band) an end past the window (its unit
  outside it) is taken past the edge it lies beyond by its distance in units at the section's px a unit
  (`AxisTransform.scale`), clamped to at most `reach` (0.25) of the data box's width past it, the control between the
  feet: a partner off the window is an arc toward that edge, never a caret, and a pair across the window is the widest
  arc over it. The end meets its drawn x as it crosses the edge (the strip holding the window's edge unit reaches the
  box's edge), so it moves continuously; not through the frame of the strip it lies on: a block entering is a sliver
  snapped to the device grid whose transform's px a unit is far from the row's, and a block out of view has none. The
  widest counts the pairs within reach (an end in view, or both within `reach` past one edge, not drawn), so as a pan
  brings a partner or the widest arc in or out, every arc moves continuously (EC-129). An end on a scaled block is at
  its position times the block's scale. Why: a caret at the band's foot, or a scale that snaps, reads as data that
  changed with the view. `reach` is the previous Seq\*'s `ARC_MARGIN` (0.25 of the window); its `ARC_PAST` (4 px, a
  piece cut at the edge drawn that far past it so the stroke's cap lies outside the clip) is not kept: the whole cubic
  is drawn to its virtual ends and clipped to the data box, so no cap falls at the edge. On a polar strip the apex goes
  toward the centre (`side: below` reaches the hole): a chord, its depth by span, its span and its control's place the
  shorter way round (a ring shows its whole axis, so its first and last units are neighbours: a chord between them is
  short and stays at the rim, never bent across the hole). An end not placed in the view, or the ends on different lines
  without `across_lines`, draws a caret at the placed end, never a dangling arc. A curve is one cubic (`curveArgs`),
  clipped to the data box.
- **Crossing pairs** (`crossing`): `same` draws them crossing; `split` the largest nested subset on `side`, the rest on
  the other (`splitCrossing`: exact up to `SplitExact`, 2,000 pairs, by an interval DP over the sorted ends; greedy past
  it, fixed: the exact subset is quadratic and no figure asks for another bound). On one system only.
- **A complex's links** (`pairs` under a complex): each end on its row's unit (`PairsData.aUnit`, `bUnit` into the
  entry's `units`), placed on the block showing that unit, or on the block a merged copy of it is merged into (its
  `systems`); its hit's extent on the two units.
- **Ends on blocks** (`render/pairs-ends.ts`): an end is on the first block showing its system: the block of its system
  or its row's unit, the block a merged copy of it is merged into, or a block of a unit of it (a sequence or a molecule
  reaches every unit over it, EC-48, by the resolver's step down to the unit: within its range). A pair whose ends are
  on one block of one system is drawn again on each copy of that block (`ResolvedBlock.copy`, the resolver's copy
  groups: one copy group, or one system and one range and form), a caret a copy where its other end is on no block:
  split copies each show a pair within one molecule, a unit named by the data shows it alone, a zoom block (another
  range) is no copy. A pair between two systems with an end on split copies its data names no unit of is drawn on no
  copy, never a guessed one, and `seq.render.pairs.copy` (warning, once a layer) gives the pairs shown so (a filter's
  left out) and each system with its copies; one whose other end is on no block also says `seq.render.pairs.systems`.
  Why: the data says a pair within one system holds on every copy; across two it does not say which copies touch, and a
  contact drawn on the wrong copy states a fact the data does not hold (derive contacts per pair of units).
- **Bounded by the screen**: past `pairs.maxArcs` (pairs not binned by a level: items read by region, held pairs at the
  items' level, a complex's links), arcs binned by their ends' device columns, one a bin (widest first), the rest a
  density strip of ends, said once (`seq.render.pairs.limit`, info). Ends on two systems that are not the section's own
  report `seq.render.pairs.systems`.
- **Feet**: on the band's edge toward the sequence (`above`: its bottom, the arcs rising; `below`: its top), inset by
  the stroke so the whole arc is in its band; with `split`, on the band's middle, each side half the band. A view puts
  the pairs track on the letters' side (the tRNA's: over its letters).
- **On an alignment's columns** (`pairs.a` an alignment, a family's `SS_cons`): the section of the alignment is the
  pairs' own system, so its arcs stand over the rows, a foot over the column each end names (the rows' hit there names
  it, at any zoom and across an image tile's edge); a hover on a rows cell lights the arcs ending in its column, and a
  pair's extent is on the columns, carried to a chain's section through its map onto a seed row (and a residue's hover
  back onto the arcs); a chain's ranges show on the columns along that map, as any layer's data on its path. Pairs are
  not projected: on another system's section they are `seq.render.pairs.systems`.
- **Dots** (with `ctx.axisY`, in a grid; `pairs-dots.ts`): each pair's ends on their own systems (`aOf`, `bOf`: an
  assembly's sequences, a complex's units), so over blocks a strip draws the pairs of its block pair alone, silently on
  the others (a dot plot of two genomes, EC-209; read by region on the x blocks as over an assembly, each strip its lay;
  the pairs on a strip's two systems listed once a data, strip and `mirror`, so a warm frame scans none). Bins (past the
  gate): a rect a bin pair at its two bins' extent (at least 4 CSS px), its opacity by count, the square root over the
  bins on the strip, within `ribbons.binOpacity` (as a bridge's), `mirror` and `triangle` as items. Items: a rect a pair
  of single positions at every zoom, at least 4 CSS px, outlined in the text's ink (it reads over any cell color in both
  themes); a diagonal segment a stretch, with its partner when both ends are on one strand (`a_strand`, `b_strand`),
  against it otherwise; `mirror` (false: a pair is drawn where its data puts it; the tRNA builder sets it) adds (j, i),
  a self-pair once; `triangle` keeps a side, as the grid layer's (`stripKeep`). Pairs at one cell share it side by side
  (EC-63).
- **Themes and filter**: its `color` channel (`channelForms`, held extents, its legend), by default `field type` (a
  categorical palette fixed by value; the builder lists an inline table's kinds, as for ranges' `category`); a pair the
  channel gives no color takes the ranges' ink. The layer's data filter (`<pairs>/(except :of (item :type …))`) is read
  pair by pair at prepare (`id`, `type`, `label`, the strands and ends as fields), and on pairs read by region as their
  items land (`withData`: the base and the filter kept on the prep); bins read by region carry no fields, so neither is
  read on them (every bin is drawn, said once: `seq.render.pairs.filter`, info); a pair left out is not drawn, split or
  hit, counted on its track's "n filtered" (a `section` layer's too); a form not read pair by pair is
  `seq.render.filter`.
- **Split order**: at one place the others' closing ends, each self-pair's two ends, then opening ends; equal intervals
  nest: a self-pair, a duplicate and a shared end cross nothing (held against a brute force).
- **Hit**: candidates by hull over the point's x, then distance to the curve (`pairs.hitPx`), and the carets by the
  distance to their boxes, a tie the later drawn (the carets after the arcs); the pair's element, its extent both ends.
  **Hover**: the hovered pair alone (its arc and its caret); as arcs, every pair with an end at a hovered position (a
  base, or either position of a cell) or in the hover projected onto the section, another layer's hovered item too (a
  score box over a ligand lights the arcs its position lights: the hover contract, Emphasis); as dots, the pair at the
  hovered cell. **Highlight**: the pairs a highlight channel lists by key (`EmphasisHighlight.elements`) drawn over in
  the channel's color in the `highlight` pass, as the selection's in the accent (a pair two channels list: the later's);
  the pairs each channel lights are made again only when the channels change (by identity), into a reused array. The
  pairs pass ignores `EmphasisHighlight.style`: a pair is a stroke over its arc or dot in any style (a tint or a band
  has no room on a curve).

### The grid layer

`render/grid.ts` (`GridType`, `axes: 2`): a `grid` entry's values over the strip's x and `ctx.axisY`.

- **Only on its own systems**: x and y of the section must be the grid's (`seq.render.grid.systems`); no strip y is
  `seq.render.layer.axes`. Why: a grid is not projected; a generator computes it on the systems it is drawn on. Over
  blocks a grid draws on the strips of its own pair of systems only, silently on the others: a matrix over the complex
  is one grid node a pair of chains. A lay on another pair's strip is `off`: it draws nothing, its emphasis neither.
- **Drawn**: at `grid.rectMinPx` a cell and above, rects with outlines; below, `image` tiles (`ImageTile`, 256 × 256
  samples, never smoothed) from the shared 2D reduction (`render/pyramid.ts`: square levels, factor 2, `aggregate`'s
  reducer `mean`, `max` or `min`; a triangle's over its own cells alone, the others missing, so a coarse sample on the
  diagonal keeps its half and mixes in none of the other), one a resolved layer, at the level whose sample is at least a
  device pixel; tiles in the shared image LRU (`render/images.ts`) by layer, level, tile, the pyramid's and the colors'
  versions and the triangle; a tile's box on the device grid, so neighbours share a whole pixel edge (no seam). A frame
  not settled builds at most `grid.buildBudget` samples, drawing a held coarser tile meanwhile (else the first coarser
  within the budget, else the coarsest); a settled frame builds the rest. An axis reversed flips its side of the plot
  (EC-145).
- **By region** (`render/grid-region.ts`): a `grid` node with a `source` is read through the store in 2D tiles at
  `gridLevel`'s level (`grid.binPx`), a ring of `grid.marginTiles` round the view; each store tile one image tile (a
  sparse tile's `fill` under its cells, a symmetric grid's mirror tile drawn transposed from the served one), in the
  image LRU by layer, the entry's region and version, the mirror, the colors' version and the triangle. A tile not
  loaded draws the finest held coarser level under it; with none held, a pending rect (`seq-pending`), never empty
  (EC-169). Its wants carry the layer's key, so over blocks every block pair's are bounded together (`maxTilesPerLayer`,
  `maxBytesPerLayer`: past them the band's "zoom in"). The color domain is the range of the tiles drawn (a closed domain
  is kept), as the view holds it. The colors' version in an image key (a grid's, a region grid's, a matrix's) is the
  compiled channel's id (`channelId`), never a count per lay: a frame's lay is new, and a tile drawn before a domain was
  held (saturated) would be read back under the domain held after. A cell hit carries `bin`, the level read.
- **Over an assembly** (`grid.x` an assembly): the grid section follows the genome's section, a strip a block pair; the
  layer on a strip reads its x block's plan, its y the y block's listed name (made once a y block), so every pair of
  chromosomes is read by its tiles (Hi-C over the genome). A symmetric grid's pair below the diagonal reads the pair
  above, its tiles transposed (the store: a pair the source serves the other way round is that pair's mirror). The
  whole-assembly level cut into block pairs is not read yet: at the fit each pair reads its own coarse tiles.
- **Categorical axes** (EC-35; `render/members.ts`, `Members`): the order's permutation (`order`, a display offset's
  member) and its inverse (`rank`), both `Int32Array`, with the members' labels (an inline alignment's row labels, an
  inline matrix's `states`, else `row 1`, `state 1`) and a version; made once a node, length and order. `tree` reads a
  `tree` node of the alignment (leaves by label, rows it lacks after them in data order); `{ field, direction }` an
  inline row field or `label` (numbers by value, text by code points, missing last, ties in data order). The axis
  transform holds them (`AxisTransform.members`: its pieces one a member in display order, a member's piece its rank, no
  breaks), so cells, emphasis and hits read members through it unchanged; the image tiles read the reduction in display
  order (`orderedPyramid`: built when first drawn as tiles, kept by the prepared layer and its key, the orders'
  versions, the axes' directions and the strip's triangle (`GridLay.orderKey`, made when they change), a few a layer:
  two layers on one grid, one layer in a data-order and a tree-order section, each build once), so a reorder builds it
  once. The grid's own reduction is built the same way, lazily: a grid drawn as rects builds none. A warm frame computes
  no order: `Members` are kept by the resolved axis, the labels' advances by their labels, font and metrics. **Lazy**
  (`members-hooks.ts`): `members.ts` and the labels' chrome load the first time a spec holds a section whose `of` or
  `of_y` is a rows system (`withViewKind('section', …, when)`), the model waiting for them as for the bridge chunk. Why:
  a categorical axis is rare; a view without one pays nothing for its orders and labels.
- **Color**: the value's field theme (`value`), its domain the grid's range; a missing value (NaN) transparent;
  `triangle` keeps `upper` (y before x, above the diagonal) or `lower` (y after x).
- **Triangles** (`render/triangle.ts`, `stripKeep`): a triangle halves one system against itself along the diagonal as
  drawn: a cell by its display ranks (a categorical axis's rank, a reversed axis's position negated). Over one section
  of blocks a pair of two blocks is whole on the side the triangle keeps (y's block before x's for `upper`) and empty on
  the other; over two sections of blocks, or on two systems (chr1 × chr4), nothing is halved. Why: positions of one axis
  are no positions of another, and comparing them cut a pair in half.
- **Hit**: any point on the plot is the cell under it (`target: 'cell'`, `position` on x, `ySystem`, `yPosition`), drawn
  or not (outside a triangle too). Why: the crosshair reads the two positions everywhere on the plot.
- **Emphasis along y** (the crosshair, EC-145): for the hover, the selection, its projected part and every highlight
  channel, a column at each lit x (the strip's x painting) and a row at each lit y (the layer's own, through its y
  transform, across x's extent); the hovered cell outlined, its row and column tinted and edged in the hover's ink
  (`seq-hover`, the theme's contrast token: they read on either end of a palette); a selected rect drawn as its rect,
  and on a section showing both its systems never its sides projected back (`rectOver`: the strip's x painting and the
  layer's rows skip them). Linked sections light both positions (the hover's location has a y part). Nothing allocated
  once warm: positions and colors go through typed scratch; a hit reads its point from `at`
  (`AxisTransform.positionOf`). Over blocks the hover's column is painted on every strip of its x system, its row on
  every strip of its y system, the cell outlined on the one strip of both.
- **The selection's boxes** (rows and rects): each piece is a range's extent per axis piece, cut to its cell (the axes'
  data boxes: where a block's gap ends it), its outline a stroke inset by half its width (a stroke centred on the edge
  overhangs the gap), a row's fill left out where the strip's column band tints (a cell is tinted once, both outlines
  kept). Why: a box that meets the cells' edges reads as the cells' selection, not a bar across the gaps. Test:
  `grid-selection-boxes.test.ts`.
- **A summary over a rect** (`gridSummary(view, rect)`, `view` a model and a resolved view): the mean, least and
  greatest value and the count of the cells inside the Location's rects of every grid a grid layer of the view draws
  (each grid once, on a rect of its two systems), each cell once however many rects hold it (an added drag's overlap),
  within the layer's `triangle`, missing values left out; NaN with no cell. A library function, no state: a host's
  readout reads it (a selected rect's mean PAE).

### Row names

`render/row-names.ts` (`addName`, `drawNames`): the names of a rows system in the label column, one part for every layer
whose rows are a system's members: the rows layer's labels (an alignment's sequences) and the matrix layer's states (a
VCF's samples, a methylation matrix's samples).

- **What**: a name a row in view, at the items' font (`itemFont`), the text ink (`msui-text`), from the column's inset,
  cut with an ellipsis within the column (`elide`, the column's room less the gap); drawn in the `labels` pass, clipped
  to the column and the band. A row under `rows.labelMinPx` (8 px) has none: a band is then no longer than it can name
  (a track of 40 samples is 320 px or more for every name).
- **Laid out with the layer**, for the rows in view only (no frame's work past them); a layer holds its names in its own
  lists (`LayerType.rowNames` says whether it names its rows), so a hover or a pan allocates nothing the layout did not.
- **The track's label**: a track whose layer names its rows shows the names in place of its own label
  (`TrackLayout.labelText` is empty): the label column holds one or the other, as a rows track's holds its rows. The
  label returns when no row is named: rows under `rows.labelMinPx` (a band too short for its states, a view zoomed out
  of its rows), states with no names, or a later strip of blocks. The legend's title and the track's address keep the
  name.
- **The first strip's**: a section of blocks lays its layers a strip at a time; only the first strip is at the label
  column (a later strip's data starts mid-page), so a later strip names none.
- **Why one part**: a second would drift in font, room and elision from the first; a reader moving from an alignment to
  a genotype matrix reads names the same way.

### The matrix layer

`render/matrix.ts` (`MatrixType`, `shape: 'matrix'`, fallback `values`): a `matrix` entry's items × states in a track's
band (EC-220 to EC-222), inline or a source's, read through the store either way.

- **States as rows**: a state a row in the band, scrolled by the band's `bandTop` and zoomed by its `rowScale` (the rows
  layer's band state), the states fit to the band when it says none; the count the states system's length, else the
  tables'. What is past the band is clipped.
- **Items at the finest level**: an item a rect a state row at its own extent (at least a device pixel), a long one (a
  deletion) one solid rect across the columns it covers, drawn before the short ones (they read over it). An items tile
  holds every item with an end in it, uncut: an item starting before an earlier loaded tile's end is that tile's, drawn
  once.
- **Bins at a coarser level** (`layerLevel`): a store tile one image tile (bins × states, never smoothed) in the shared
  image LRU by layer, the tile and its version, the colors' version and the axis's direction, placed on the device grid.
- **Color**: values by the layer's `color` channel by value (its open domain the range of the tiles read), a missing
  value (NaN: a cell, or a bin of none) `seq-missing`, as an uncalled genotype is (at least 2:1 against the ramp's low
  end and the page in both themes; never the ramp's low end: on a dark page a dark ramp's low end and a clear cell were
  one colour; never 0, EC-221); codes by class (`0` `seq-genotype-0`, `1` `seq-genotype-1`, `2` `seq-genotype-2`, `3`
  `seq-genotype-3`; tokens of their own, so a theme changing the value ramp leaves genotypes alone), uncalled (`255`)
  `seq-missing`; a bin's code its majority class at its share's strength (the colour's alpha × share).
- **Names**: the states' names (inline `states`, else the coverage's) in the label column, the rows layer's part (Row
  names): a name a state row in view from `rows.labelMinPx` on; unnamed states none (a hover says `state 3`).
- **Legend**: values the `color` channel's; codes their classes as swatches in the cells' colours (`no copy`,
  `some copies`, `every copy`, `partly called`, `uncalled`), never a ramp: a code is a class, not a value. The classes'
  tokens are `seq-genotype-*`.
- **Pending**: a region not loaded is the pending fill across the band, never empty (EC-169); the layer's wants are
  bounded together (`readTiles`'s layer key: past them the band's "zoom in").
- **Hit**: `target: 'cell'`, `position` on x, `ySystem` the states system, `yPosition` the state; `bin` at a coarse
  level.
- **Emphasis** (`render/matrix-emphasis.ts`): a member of the states system selected (its own part, else the projected
  one, lighter) lights its state's row across the band, a tint with an outline; a hover on another layer's hit naming
  one (a kinship grid's label, an alignment's row) or a projected hover outlines it. Rows in view only, cut at the band.
  Why: one rows system, one member, every layer of it.

### Hover texts by region

`render/region-hover.ts`: what a hover over data read by region says, as text only (`RegionHover`: a title, rows of
label and value, the sentence), read on a hover from what the frame drew; a host's card lays it out.

- **A pairs bin** (`pairsBinHover`, its `bin:` key): its two bin ranges, its count (with its kind when the bins keep
  one), its level (`binsText`: `1 kb bins`), `reversed` when a bin's strand is −1, "zoom in to see them"; never a pair.
- **A region grid's cell** (`gridCellHover`): its bin on each axis, in bases (`chr1 88.5–89.0 Mb`, kb or Mb once past
  10,000: `baseSpanText`; rows `Across` and `Down`, never bin indices) and its value from the tiles drawn at the level
  read (a mirror's cell the served one's, a sparse tile's unlisted cell its `fill`), NaN `no data`, a tile not loaded
  `loading`; undefined for a held grid (the viewer's own words).
- **A matrix cell** (`matrixCellHover`): its item (its `id` when the table keeps one, its extent; the shortest item
  there, a SNP over a deletion), titled by its name (`label`, a VCF record's `ID`), else its kind at its extent
  (`Deletion at chr1:20,001–20,601`), else the item: never an allele's id alone (`20001:601:f95ba8e6>C`) — and its
  sample (inline `states`, else the coverage's), one `Sample` row `S11 · 0|1 (heterozygous)`. A genotype cell with a
  recorded call (`MatrixItems.calls`, `callTexts`: the VCF's) says **the call as the file wrote it** with what it is
  (`callWords`): all alleles missing `no call`, some `partly called`; a haploid call `reference` or `alternate` (no
  zygosity); else `homozygous reference` or `homozygous alternate` when the alleles agree, `heterozygous` when they
  differ (`1/2` too, on each ALT's column alike: a call is the sample's, not the allele's). A cell with none (inline
  codes, a bin's majority) says its class (`genotypeWords`: `no copy`, `some copies`, `every copy`, `partly called`,
  `uncalled`), never written as a call; a value its number, `no data` for NaN. The sentence
  `Sample S11 · 0|1 (heterozygous)`; at a coarse level its bin, the sample with its mean or its majority class and its
  share (`73% of the bin`), and its level. Never `State` or `Value`: a state is a sample to a reader.

### Tensions (pairs and grids)

- **Images in SVG**: an `image` is runs of rects, so a zoomed-out large grid exports large; a PNG inside SVG needs an
  encoder in core. Rects in this slice; measured with the PNG export, which decides.
- **No navigator for a grid's own y window**: a grid whose y has its own window has no navigator over y; open until a
  Hi-C view needs one.
- **One read a strip** in a dot plot over blocks: each block pair's lay reads the x blocks' pairs and keeps its own;
  bounded by the screen's strips, measured at the gate; a read shared by the section's strips if it shows.
- **Emphasis along y** is the two-axis layers' own, through the y path (`axes: 2`).
