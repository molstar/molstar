# @molstar/seq-core: render: blocks and tracks

Part of the specification indexed in [README.md](README.md).

This file continues "Render", which begins in [render.md](render.md).

### Blocks

- **A block** (`block` children of a section: `of`, `range`, `label`; the resolved view's `blocks`): a piece of a
  section on a system of its own; a strip a block in every layout, its transform on the block's system, its layers the
  block's (a path a block), a hit naming its `block`.
- **Tracks** (`layout/blocks.ts`, `BlockPlacement`): `arrange: 'row'` (the default) lays the blocks end to end along one
  viewport with a gap between two (at most 12 px, the gaps inside the window sharing at most a quarter of the width,
  however many: EC-102); `stack` a block a row of the section's tracks, aligned at their first position, one zoom
  (EC-102, EC-115). Each block's label in a row above its tracks, faded at its strip's width; with
  `blocks.labels: ruler` a row whose first track draws a ruler has no label row: each label is on that ruler's line at
  its block's start clear of the ruler well's rounded corner (`rulerInset`: the squircle rule over the well's height, at
  least 2 px; as a letter sits in its cell, never on the well's edge), on the numbers' baseline in their size, bold
  (`RulerNameFont`, `bold 10px sans`: one line of names and numbers, the name the stronger; the label font's larger caps
  stood above the numbers), in the text's ink, and the ruler's numbers clear it (`Placement.rulerLabels`, seeded into
  the ruler's fit; a chip's label is in its pill where its letters drew one, never on the line too, else (no letters
  track, no letter, a pending tile) on the line in the middle of its slot, no tick and no number under it (a part of one
  position is counted by nobody): one test, what the laid strip says, `BlockPlacement.pill`), each fitted to the room it
  is drawn in, the stride's rule unchanged; the runs' labels go on that line too, the groups' brackets and the closing
  run stay in the foot. Why an option: a band (a structure's chains over a canvas) wants one compact row; a figure of
  blocks keeps names and numbers apart. Lays are kept by the block and its first unit, so a pan keeps them (by the block
  too: a stack's blocks all start at 0).
- **A chip** (`isChip`): a block of form `whole` (a molecule's default: its every residue in one slot) or of one
  position. A chip is **one unit** of its section however many residues it stands for (`blockUnits`): its strip shows
  its first position's cell, its pill and its hit stand for every position (the hit's `extent`), and a pair's end on it
  is drawn at its middle. Why one unit: the window, the rail and the navigators skip a chip as a gap, and 200 residues
  of a glycan never take the polymers' share.
- **A one-position block is a chip** (`isChip`, `chipWidth`, `chipSlots`, `Strips.chip`): a fixed slot its label's width
  (its label with its `×N` in the label font, `BlockMetrics.chipPad` 5 px either side), never a position's share: zoom
  does not scale it, so it reads at the fit view. Why: a one-position share is a sliver at the fit view (the Complex's
  ATP) and the floor (a 2 px mark, unlabeled) says nothing. **A floor**: the chips take at most half the width
  (`chipShare`; a ring: half its circle) together; past it they shrink by one factor, never below `chipMin` (16 px, less
  only when even that would pass the half), their labels elided; the polymers keep the rest.
- **A row** (`BlockRow`): each block's edges in view on the device grid (`snap`, a chip's kept: its slot is its label's
  width), as a grid's row under it, so the two align at any dpr; a block left none wide has no strip (nothing of it
  drawn or hit; a hit beside it names the block next to it). The row's x of a unit and unit of an x read each block's
  own px per unit as laid (its snapped width over its units), what its strip's transform reads: on the row's scale a
  block of a few px in a run read past its end. A chip stands where its block does (a ligand after the chains). The
  chips in view take their px from the width as the gaps do, so the row's x is not linear over a chip (EC-102); the
  window, the rail and the navigators read the section's units, a chip one unit, as across a gap. The row is continuous
  in its window: a chip partly in view takes px by the part of it in view, a gap by its boundary's distance to the
  nearer edge (none at the edge, whole 12 px in), so a pan moves nothing by a jump. **Pan and zoom go through the row's
  inverse** (`rowPan`, `rowZoom`, by bisection on the window's start): a pan brings the unit `dx` px from a reference
  point (the middle less half the move, moved past a gap) to it, so what is under the pointer moves with it while
  nothing enters or leaves; a zoom keeps its anchor's px as chips and gaps enter or leave. Why: a linear
  `dx · span / width` jumps over a chip.
- **A stack**: the chips share one row after the other blocks', side by side from the first position's x, whatever the
  window. A row's ground and its track labels are drawn once, at its first strip (a later chip's would paint over the
  pill before it).
- **The pill**: a letters layer on a chip draws its label in a pill over its cell (`LayoutContext.chip`, by the rule of
  a label inside a mark, `longestCut`: whole, or cut keeping at least `labels.minChars` letters, else the pill without
  text, its label in the card; the label row above follows the same rule): the cell's fill with the letter cells'
  hairline (`seq-cell-edge`, dark), its ink the tokens' when it holds 4.5:1 against the fill, else black or white; one
  pill over a chip's cells. A molecule's cells take the layer's `color` once a block, its theme reading the molecule's
  fields (`class`, `name`, `component`: its first residue's code), so one letters layer colors each chip on its own
  (`(rule (eq component ATP) …)`); a rule that holds for none gives the layer's default. A chip is hit as its whole
  block (the hit's `extent` its every position, made once a layout: a hover over it is one hover), so a click selects
  every residue and, through the atoms map, every atom. The label row above a chip is empty only where a pill was drawn
  (a letter laid out on a band with height); else (no letters track, a pending tile, bars, a collapsed band) the label
  is there. Another layer draws its mark across the chip where it has something at the position, else nothing.
- **Labels**: a block's label above its tracks is elided to its strip's width, dropped when nothing of it fits: never
  over the next block's. Hit, hover, selection and a link read a chip as its one position; `place` at a unit where one
  strip ends and the next starts gives the next (a chip at its own first unit is the chip). Contacts (where a ligand
  binds) are a `pairs` layer a builder or an application adds, never drawn by default.
- **Text**: every block starts a line on its own system (its lines from its first unit, `blockStarts`); a run of chips
  flows like words, as many on a line as fit, each its slot (at most a line) with a word's gap (`text.groupGap`)
  between. The placement reads a line's units from its first section unit (`StripPlacement.lineBlocks`), a line's chips
  by x. A block's label is inline on its first line (EC-95): its width and a word's gap taken from that line
  (`TextBlocks.lead`, the line's units fewer, its letters after the label), so it takes part in the breaking; its
  continuation lines have none. A chip's label is its pill.
- **Rings**: a block an arc (above); a chip a fixed-angle arc its slot on the outer ring (the frame's px), its letters
  ring a pill, the other blocks sharing the rest of the circle by their display units (their lengths times their
  scales), the gaps by the share rule above.
- **A block's own direction and scale** (Resolved view, Blocks): its strip's transform is over its positions in its
  direction, its window those of the section's units it shows divided by its scale (`Strips.scale`, what `at`,
  `offsetIn`, `place` and a ring's frame read: a section unit `u` is the strip's `(u − first) / scale`). So its ruler
  counts down within a reversed block and at its own density in a scaled one, its letters complement by the axis's rule
  per strip, and on a ring it runs counterclockwise within its arc. Its label says it (`blockLabel`): the direction mark
  `←` where it reads right to left (`axis.directionMark`), `×N` where its scale is not 1 (`chr4 ←`, `chr17 ×10`). In a
  row a label is whole, else its first word (`chr2 inv ←` as `chr2 ←`), else short: its name less the prefix the
  section's names share (`blockNamePrefix`, letters only and only where the tails are non-empty and distinct: `chr`,
  `Pp`), the mark and scale whole after it (`11`, `X ←`); never cut (the author, 2026-11-21: precedents' ideograms show
  `11`, `X`); where even that does not fit, each run of such blocks is thinned by a regular stride from its first (1, 2,
  4 …: `thinLabels`), a strided label shown past its block up to the next label shown (`labelRoom`), never two
  colliding; the rest hidden. A ring's label is short where its arc is narrower than its whole label. The hover card and
  the readout keep the whole name. Its strings made once per resolved block. A block's ruler takes ticks as close as
  half its width (at least 24 px, at most `ruler.labelGap`), so a block a few labels wide still counts its own
  positions.
- **Gaps at scale, one rule for rows and rings** (EC-102): the gaps in view share at most `blocks.gapShare` of the row
  (`rings.gapShare` of the circle), each at most the layout's gap (12 px; `rings.blockGap`, 1°), so
  `gap = min(max, share × length / gaps in view)` with no floor: at 3,000 blocks a ring's gaps are 0.03° each and three
  quarters of the circle stays positions. A group's boundary (two assemblies) takes `blocks.groupGap` block gaps
  (`rings.groupGap`, 4°) first, fixed.
- **Runs of small blocks** (both layouts): two or more consecutive blocks of one group, no chips, each under
  `blocks.runPx` (2 CSS px) at the zoom (on a ring at the outer radius) are one run: no gaps inside, one band in
  `seq-wash` over their extent with a hairline at each end under the tracks' data, labelled with its count where it has
  room ("2,841 contigs"; a ring's among its outside labels). Found again on a zoom (a walk over the blocks, O(blocks)),
  never on a pan (the zoom is the window's width over its span). **The joint rule with region reads**: inside a run a
  block is laid out, read and drawn while at least `blocks.readPx` device px wide (1); under it it has no strip (nothing
  read, nothing hit but the run's band: `BlockPlacement.runAt` names the block under a point and the run's count, the
  hit `target: 'run'` with `block` and `count`, its hover "chrUn_KI270302v1, one of 2,841, not read at this zoom"). A
  block in a run has no label of its own. Why: below two px a gap and a label are noise, and under a device pixel a
  block's data is more requests than pixels; pairs survive through their other end (RR).
- **Groups** (a section of several assemblies, EC-210): a row draws a bracket a group under its tracks (a hairline, a
  tick at each end, the assembly's name below, `msui-text` on `msui-text-muted`); a ring an arc just outside its outer
  ring (the block labels and their leaders starting past a band of `RingMetrics.groupBand`, 16 px) and the name upright
  in the label font in `msui-text`, at the arc's middle angle, out along it to the first place its box meets no placed
  block label, no other name and no arc (the ring keeps as much again of room outside its labels for it), so a name
  never sits over an arc or among the block labels; the ring's hole the assemblies' names and their total length in
  bases (`3.1 Gb`). **The closing run** past `maxAssemblyBlocks` is said at the row's end under its tracks ("+96,312
  sequences not shown") and in a ring's subtitle.
- **Follow**: sections whose block lists are equal (`sameBlocks`: systems, ranges, directions, scales in order) follow
  by identity in units: the follower's window is the leader's (a ring of the genome and its linear detail, two sections
  of one assembly). A section of blocks on more than one system with an unequal list neither follows nor is followed
  (`seq.render.follow.blocks`, it shows its own range): which block's map a window carries is a figure's choice no rule
  makes. Blocks on one system follow as one axis.

### Tracks layout

- **Its modules**: `render/tracks.ts` (the layout pass, `layoutView`, and the public names) and beside it, a concern
  each, `tracks-types.ts` (its input, its layouts, `LayoutState`), `tracks-axes.ts` (a section's axis, a follower's),
  `tracks-cache.ts` (a section's reuse), `tracks-strips.ts`, `tracks-columns.ts` (the label column),
  `tracks-templates.ts`, `tracks-heights.ts` (Track heights), `tracks-headers.ts` (Track headers: the facts and the
  lines), `tracks-draw.ts`, `tracks-emphasis.ts` (Emphasis) and `tracks-hit.ts`; the header line's own modules are
  `headers.ts` (its parts and geometry) and `headers-draw.ts` (drawn and hit).
- **A cyclic axis's window past its total** (a linear view panned across its origin, `wraps`): the transform takes the
  whole system twice, so the window's units go on over the origin (two runs, no break between; a position drawn, read
  and hovered in the turn that is in view); a follower of it wraps as of a ring's window.
- **On the interface** (`layout/tracks.ts`): one strip a section (a block in view with blocks: Blocks), translated by
  nothing (its frame the page), its bands the tracks stacked with `trackGap`; its chrome the label column (each track's
  label and header line, the section's header line, the direction mark: Track headers). Its draw lists are the same
  before and after the restatement but for the `window` pass's header: the committed records are its guard.
- Sections stacked; each an `AxisTransform`: its pieces (`[start, end, …]` in display order) end to end as display units
  in its direction (a reversed piece `[s, e)` shows `e − 1 − k` at its offset `k`, EC-32), the viewport a window of them
  (`{ start, end }`, all by default; `viewports` by section address before it) across the data box. Both ways: a
  position's cell (`cell`, its x extents left to right), a span's x extents per piece (`spanIn`, `spans`) with the cut
  flags on the screen's sides (on a reversed piece a range's start is on the right), the position under x
  (`positionAt`), the positions in view (`visible`), the breaks in view (`breaks`). Lookups are binary searches over the
  pieces, and a layer's loop over the pieces a range touches is `piecesIn`'s (the pieces in view it may touch): a pan
  over a reversed axis of 150,000 pieces (EC-33) never scans them. A span that only touches the view's edge is not in
  view (a boundary on the edge is). Marks mirror with the axis: an item's real ends are round wherever they land, a
  piece's cut ends square (the frame rule).
- **Leaders first**: axes are made in the order of `follow`, so a follower placed above its leader follows it; a leader
  not in the view is `seq.render.follow.leader`, a cycle `seq.render.follow.cycle`, and the section shows its own range.
- **A follower follows continuously**: its window is the images of its leader's window edges as offsets along its own
  pieces in its direction (`followWindow`, the viewer's too: one implementation); a window over a cyclic follower's
  origin is drawn over the arc's pieces (`followRange`, `followArc`).
- A section whose length is unknown takes the length its source's coverage gives once attached, else waits
  (`seq.render.axis.pending`).
- **Templates** are expanded here over the frame's overlay (`expandTemplate`), at most `maxTemplateTracks` instances
  (the first in order; more is `seq.render.template.limit`, so the work is bounded before it starts); a template's
  source region in view, on the section's system as the source names it, is wanted at the level that fits, so the nodes
  it brings arrive; that level and a nested source's (below) are bounded as a layer's is (coarser while the view would
  want more than `maxTilesPerWant` tiles), so a long nested system at the fit is a coarse tile, never refused. The
  overlay's issues are the layout's. A template below its source also wants each nested source's systems (`systemNamed`)
  in view, carried along the overlay's path from the section, so a nested source that sends its nodes by region is asked
  for them.
- **Shown nodes** (`nodes.holdShown`, true): the layout lists the nodes it shows (`ViewLayout.shown`: the data and the
  path systems of each laid-out layer, through `overlay.holds`), for its owner to hold in the store; with `false`, none.
  Why: a node stays while it is shown, not only while the region that brought it is cached. **Shown means in view**: a
  template's instance is laid out only while its node's region is in view: the node's top node (the one of the
  template's source it came under) is listed up front in that source's coverage, or is carried by a loaded tile of that
  source over the view at any level whose tiles there are within the store's bound; while the template's tiles over the
  view are pending (a zoom's new level), an instance shown last stays. Out of view its track goes and its hold with it;
  the node is evicted as any other when the store needs room. Why: an instance held its node, so every place browsed
  left its track (29 empty after five places on a chromosome); a track whose node's region is on screen never vanishes,
  a zoom included.
- **One label column for every track of a view** (`labelColumn`, measured over the view's own track labels between 80
  and 160 px, an ellipsis past it, never a hard clip: a template's instances, named once expanded, and a direction mark
  fade or end in an ellipsis at its end, so a reverse or an arriving region never moves the data box); a track's label
  is centred on its well (its padding with it), in tracks and on a text's first line; sections `sectionGap` (20) apart,
  tracks `trackGap` (4). Why measured: a fixed column clipped real names (the defaults audit). Cell edges snap to the
  device grid (`snap`).
- **A track's padding** (its `padding`, else `trackPadding`): px inside its well above and below its data, never left or
  right. The well (`TrackLayout.well`) is the track's height plus its padding; its data's band (`TrackLayout.box`, the
  strips' `bandY`, `bandH`: what every layer lays out, hits and emphasizes in) is inset by it, and `Strips.padT`, `padB`
  say by how much a band (`PlaceContext.pads`, set by each layout). A point in the padding is in no band: no item. Rows
  and blocks stack wells with `trackGap` between them; text lines hold them (a collapsed band drops its padding too); a
  ring's padding is radial, scaled with its rings; a grid's plot is inset by its bands' largest padding.

### Track headers

- **Parts given, geometry laid out.** A header is a track's line in the label column, or a section's line above its
  first track. Its parts come from `LayoutInput.headers` (`HeaderPartsOf`: facts in, parts out, once a layout a header;
  part of the key by identity, `FrameInput.headers`, `RenderSvgOptions.headers`): `slots` (an entry's name, label, icon
  as path data in a 24-unit box, enabled), `states` (name, text, count, the address it is about), `menu` (any entry
  applies) and `hosted` (a host's DOM parts draw them over the laid-out boxes). The facts (`HeaderInputFacts`; the
  viewer's own facts are its entries') are DOM-free: the layers a filter thinned with their counts, the hidden layers,
  the section's hidden tracks read from the spec (each once, in spec order). Absent, `builtInHeaderStates`: a track's
  `seq:filtered` ("n filtered", every thinned layer's rows) and `seq:hidden-layers` ("1 layer hidden", "n layers
  hidden"); a section has none (hidden tracks are the application's: the view draws no chip, no line and no stub for
  one, so a hide moves only what lies below it, by the track's height); no slots, no menu. Why given: which entries
  apply and whether they run is the viewer's (its registry and commands); where they go is the layout's, so a canvas and
  a host's DOM parts agree. A navigator's picture lays out no header.
- **Where** (`header.*`): `actionColumns`: the "⋯" at the label column's right end, `header.slots` columns of
  `header.slotPx` left of it, as many slots as leave three columns of label (an 80 px column holds one), none under
  `header.actions.show: never`; one set a view, counted from the "⋯" leftwards (the first slot next to it), so a slot's
  x is never the label's and every track's eye is in one column whatever its line's count. Why the "⋯" last: a kebab
  menu is looked for at the row's end (Mol\*'s order; the author's). The slots are the first given
  (`HeaderSlotBox.part`); the "⋯" when `menu`. A line reserves only the slots it has (`HeaderLine.actions`: its slots
  and the "⋯"): a line with none has its chips up to the "⋯". Why: at the default 112 px a reservation of every column
  left "1 filtered" a mark. A track under `header.minHeightPx` (`short`) takes no slots and its states are marks (6 px
  accent squircles, their words the card's). States beside the label end before the line's own actions when it has any,
  else at the column's end, the last nearest; a state with no room left is a mark, so a slot never overlaps a state: **a
  narrow column draws its states as marks** (decided: an 80 px column with actions holds one slot, its chips marks), and
  a mark with no room left in the column is left out (never left of it; its words the card's). **States beside the
  label** (FX29: a hide made "Sequence" read "S…" and a square): `trackHeaderLine`'s `labelW` (the measured label and
  its indent) is the floor of a chip beside it (a chip with no room beside the whole label is a mark), and a state that
  `yields` (`HeaderStatePart.yields`: "n layers hidden", which appears with a hide and is the legend's eye and the
  menus' to say) has a chip or a mark only where the label stays whole, else none (the label then keeps its column); a
  state that does not yield (a filter's) is a mark that may cut the label, as before. On a track two lines high the
  states take a line of their own under the label (the label whole, the two lines centred together; lower by the slot's
  half when the header has actions, so the line clears them). The label fades before what is beside it
  (`HeaderLine.label`). **A rows track** draws no states and no slots and gives no label hit: its label column is its
  tree and row labels, hit as before; its header is its title row's (not built, the TODO).
- **A collapsed section** (`collapsedSection`: no track left in the view, no blocks, no grid axis: every track hidden)
  takes no room: height 0, no gap before it, no line (even under `always`), no rail; what lies below moves up by what
  the section had.
- **The section's line** (`section.header`: `auto` when a section entry gives it a slot (a state or a menu-only entry
  never draws one) or a reader can fold it (Track groups, A folded section: the open header line), `always`, `none`):
  `header.sectionPx` high above its first track, the tracks moved down by it (`SectionLayout.header`). Why `auto`: no
  line that says nothing, and a hidden track never adds one (the author, 2026-11-21: hiding must not move the UI; the
  application lists and restores hidden tracks, viewer _spec "Hidden tracks").
- **Drawn**: the states in the labels pass (always: facts about the picture; a stack of blocks draws them once, on a
  track's first row, where they are hit), the actions in the tip pass over a backdrop of the label column's background
  (`msui-bg`: the column has no well) covering the label's tail (the label never moves; where the backdrop cuts the
  label's text it makes room for an ellipsis in the label font on its left and draws one, `HeaderLine.ellipsis`; the
  viewer's DOM parts do the same from `HeaderGeometry.labelEnd`): each slot's icon stroked in the muted ink (an entry
  not enabled in the line ink, the hovered one in the accent; no icon: its label's first letter), the "⋯" three dots.
  Actions show for `always`, or on `hover` for the track the hover's hit is in (its label line, its slots, its states,
  its data; a section's line only its own hits) and the cursor's header (`cursor.part: 'header'`, `cursor.track`): an
  emphasis redraw, no layout, nothing allocated (`headers.quick.ts`). No emphasis field of its own: the hover drives it.
  A header's hover lights none of its track's items (EC-146: refused by default). A figure (`figure`) lays out no slots
  and no "⋯"; its states as drawn, none with `header.states.export: none`. A `hosted` line (a host's DOM parts) draws
  nothing in its slot, "⋯" and chip boxes (the parts are the DOM's); a figure of it draws its states.
- **Hit** (`hitChrome(section, x, y, hover, touch)`, before the bands): a slot or the "⋯" `header-slot` wherever a mouse
  is (its point is on its own line, whatever the last hover was), a finger's only while its track's actions show (by the
  hover `hitView` is given: a tap on the label reveals them, the next tap runs one); none under
  `header.actions.show: never`. Why: a press that came before the hover's frame (no move first, or the slots shown by
  the cursor or an open menu) hit the label and did nothing, though the "⋯" was drawn there. A state `header-state`
  (`count` its count), elsewhere on a track's line `header-label` (no `state`), on a section's line `section-header`;
  `state` the entry's name (`HeaderMenuName` the "⋯"), `layer` the track's address (a section's for its line), `section`
  its section. Each hit is laid out with its part (`hit`, a line's `HeaderLine.hit`): a hover makes no object.

### Track groups

`groups.ts`, `groups-draw.ts`: a section's groups of tracks in the tracks layout, folded once a layout (a fold changes
the bands, never a warm frame's work).

- **Lazy** (`groups-hooks.ts`): both load the first time a spec holds a section with a group, the model waiting for them
  as for the categorical axes (`withViewKind`, registered by `tracks.ts`), so a section with groups is never drawn
  without them. Why: groups are rare; a view without one pays for no folding, summary or header code.

- **Folded or open**: the viewport's `groups` (the viewer's session set, by group id), else the export's `groups`
  (`renderSvg`'s option, by section), else each group's `collapsed`. Part of the section's key (`sameWindow`, by
  identity).
- **Open**: a header line `header.groupPx` (20) above the group's first track, in the label column (its label and a
  chevron ▾; nothing across the data); its tracks' labels indented `header.groupIndentPx` (12); `trackGap` (4) within it
  and `groupGap` (8) before and after it. The room before a band, over blocks too, is the layout's `leads`
  (`PlaceContext.leads`, px past `trackGap`), so the header line and the gaps never grow a track's well. An open group's
  authored summary track is left out (EC-103).
- **Kept across layouts**: a section's folding (by its resolved section, its folds and its shown tracks) and its headers
  (by the folding, the wells' places, the scroll) are kept, so a pan allocates nothing for them; held by
  `_test/groups.quick.ts` (a warm frame and hover 0 B, a pan bounded).
- **The chevron is chrome**: an export (a figure) draws none. It stands **right after the name**, the UI's icon
  (Lucide's), here and in a section's line: as `@molstar/ui`'s concise headers; the column's end is the slots'.
- **Folded**: one row whose label column is the header (label, chevron ▸, a quiet count "3 tracks", dropped where the
  whole label does not fit beside it: a header says its name first); its bands: the authored `summary` track (drawn as
  any track), or with `none` the header line alone (`<group>#header`), or with `auto` the summary: one lane
  (`<group>#summary`, `lanesHeight(1)`, there when a member draws in one, or empty when nothing else would be drawn;
  strips alone stand with no lane, the row padded at its top to `header.groupPx`) holding every member layer whose form
  is `lane`, then a strip a `strip` member (`<group>#strip<k>`, `group.summary.stripPx` high, 1 px apart, at most
  `group.summary.maxStrips`, the rest counted: "+2 not shown"). A summary layer is its member's keyed `<layer>#summary`,
  its params with `lanes: 'one'` in the lane form and its `label` the member track's; it prepares as its member (the
  prep is shared, a toggle prepares nothing again), and a folded member's open form is never laid (a fold makes a frame
  cheaper).
- **Summary forms** (`LayerType.collapse`, `lane` | `strip` | `row`; absent, the built-ins': `ranges`, `secondary`,
  `variants`, `pairs` a lane, `values` a strip, `rows` a row; the rest left out). The `row` form (a rows track's
  consensus row) is not drawn yet: a rows member is left out of the summary. The lane form is the ranges layer's
  `lanes: one` (its items in one lane, no labels): the member's prep in one lane (`RangesPrep.one`), its data shared.
  `secondary` and `variants` lay their own lanes as they do open (their one-lane form is the package's TODO).
- **Hit**: a header's box (an open group's line, a folded row's label column) is `group-header`, its group's address in
  `layer` (made once a layout: a hover allocates nothing), over the folded row's own label (its slots and states stay
  the row's); a folded row has one header line, its first band's, whose address is the group's (`HeaderLine.group`, its
  facts' `group`): its slots, states and menu act on the group (Decision 4), never on a band the spec lacks; a summary
  mark hits as its member layer's item. In a scrolled section a header is drawn and hit only wholly in the scrolled area
  (or in the fixed head), as a track's header line.
- **Elsewhere**: `text` and `rings` draw every group open with no header line and leave the authored summary tracks out
  (`seq.render.groups.layout`, info, once a section when some are folded; the folds kept, not applied); `grid` overlays
  its tracks: groups are ignored there. The label column's measure counts a group's header and its tracks' indent.

#### A folded section

`section-line.ts`, in the groups chunk (it loads for a spec holding a section with `folded: true` as for one with a
group; the viewer's `setSectionFolded` loads it, a host drawing frames itself first loads it, `loadGroups`;
`groupsLoaded` says whether it is). Why: a short band shows each section as one line and opens the one being worked in,
the section keeping its scroll and history (a host swapping specs loses both).

- **Folded or open**: the viewport's `folded` (the viewer's session state), else the section's `folded` (the opening
  state). Part of the section's key (`sameWindow`).
- **F1, its line**: one band `section.line` (24) px high, laid out as `tracks` (a `text` section too: its whole axis),
  no section header line, no rail, no track label or direction mark. Its band (`<section>#line`) is the track its
  `summary` names (Language, Groups of tracks: a section's `summary`), else its first shown track with a summary form,
  its `lane` and `strip` layers in those forms (a folded group's summary layers: a ranges layer in `lanes: one`, its
  prep shared; a values layer as a strip `group.summary.stripPx` high), centred in the line by its padding; with none,
  an empty row. Over the row's start, in the labels pass on a backdrop of `msui-bg`, its header inline (not in the label
  column, a line has no rows to label): the section's name (its system's), the chevron ▸ (chrome: a figure draws none),
  then muted the positions in view (`baseSpanText`) and its lit item, `·` between. The lit item is the host's words
  (`FrameInput.lit`, by section address: its selection's or hover's first item), part of the section's key. Why the
  first track with a form and not the first: a section's first track is often its letters or ruler, which have none; why
  a name: a section whose first track with a form is not the one to keep (a band of looks over residues before their
  confidence) says which. A named track hidden or with no summary form leaves an empty row, never another track: the
  line says what the section named.
- **F2, its height fixed** while folded: the line whatever its `height` or its tracks; two folded sections one after the
  other stack with no `sectionGap` (two lines `2 × 24` px); next to an open section the gap stands.
- **Hit**: the chevron `section-fold` (its section's address in `layer`), the rest of the header `section-header` (its
  menu, the header cursor's keys), past it the band's items as a folded group's summary marks; made once a layout.
- **The open header line**: a tracks or text section a reader can fold (the view holds a section folded to its line, or
  its own `folded` is set, `false` too) draws its section header line whatever `section.header` says (`none` still
  wins): at its start the section's name and the chevron ▾ (chrome: a figure draws none, its hit none), the states
  beside it leaving both whole, its states and slots as any section's (`SectionHeaderLine.fold`). The chevron hits as
  `section-fold`, the rest of the line `section-header`. Part of the section's key (`SectionCache.foldable`): a fold
  elsewhere draws or drops it. Why: two open sections among folded lines read alike ("Domains", "Domains") with no name
  and nothing that folds them back but the menu. Not in the groups chunk: `folded: false` alone draws it. Its chevron
  and name are laid out as the folded line's (`FoldName`, drawn by one function): a warm frame, a hover on it and its
  draw allocate nothing (`_test/groups.quick.ts`).
- **One name** (`sectionName`): the system's name, else the section's id; the folded line, the open header line and
  every word about the section (the viewer's header facts, the fold's message) say it.
- **Elsewhere**: a `rings` or `grid` section, or one of blocks, has no line form: drawn open, said once
  (`seq.render.section.fold`, info). Kept across layouts as a group's folding (by the resolved section): a warm frame
  and a hover redraw allocate nothing (`_test/groups.quick.ts`).

### Track heights

- **A track with no `height` fits its content, in steps** (`render/sizing.ts`): a layer type's `content(prep, ctx)` says
  what its items need over the whole data, never the view (ranges: the lanes first-fit by start packs, and whether a
  label fits none of its marks at the fit: the section's own whole extent, its pieces once, across the data box, never
  the frame's axis, which a pan over a cyclic origin or a follower's range changes; a zoom only widens marks), so a pan
  never resizes a track. A track's content is one lane block for all its layers: the most lanes any of them needs and
  one label lane when any of them labels beside; its height is those lanes, each `laneHeight`, plus `lanePadding` above
  and below (22, 36, 50, 64, 78, 92 ...), at least its other shown layers' fixed heights (a hidden layer adds none, nor
  names its kind), **up to `track.maxPx`** (240: a px number, never a share of the view: a page sized by its content has
  no view height, a resize must not resize a track, an export has no view; a ring's cap is `rings.trackMaxPx`, 48).
  Values, letters, rulers, pairs and rows keep their fixed heights (no lanes); a rows band with no `height` is as tall
  as its rows up to `rows.maxPx` (480). **`height: content`** on a track (a px number or `content`; `tracks-heights.ts`,
  `tracks.ts`) lifts both caps: its lanes (a rows band's rows) all shown, no scroll inside it; a ring's track keeps
  `rings.trackMaxPx`. Why: the caps protect a reader's page from a section's data (the host's default); an author who
  wants every lane (an export-like page, a story twin) says so in the spec. **A source's items** (a file, a tiled
  genome) are not known whole: the content is the lanes its layer has packed over the data read (`Known` in
  `ranges-content.ts`, `LayerContent.partial`), one lane (the loading lane) while pending, grown once the view settles
  (`noteLanes`; the layout runs again in the frame that grew it, once, `knownLanesVersion` in the section's stamp and
  the sizing's key) and never shrunk by a pan or a zoom; another prep (another file, another region) starts again. Over
  blocks (an assembly's sequences) each block's layer is its own prep: they note under one key, by the model and the
  layer's address (`RangesPrep.known`), since the track's sizing reads one of them; one empty block empties no track
  that another has lanes for. Why: a default fills its space, never a blank band, and heights decided by the data read
  stay put as the view moves.
- **Empty tracks** (the tracks layout): a track whose layers' content is known whole and holds no item, with no layer of
  a fixed height beside, is never a blank well: it is one line of `track.emptyPx` (18) naming it, with a quiet "no
  items" in its data box (`track.empty: note`, the default), the row alone (`collapse`), or its well as any track's
  (`keep`). The host's config alone: no spec param (the language changes in its own lane). Known whole: inline data, or
  a source settled over its reachable region with no item (`noteEmpty` in `known.ts`, by `ranges-reach.ts`); a source
  not yet settled is pending and keeps its loading lane, never empty. A track's own `height` does not keep it (the note
  row, unless `keep`). Why: a full-height blank band reads as a failure to draw, while a host's "none found" stays
  visible in one line. A stacked block's tracks with no items for that block are left out of that block
  (`blocks.emptyTracks`, below). **A section placed nowhere that says why** (its `of` names no system, its complex gone:
  an issue at its address, not a section waiting for its source) is the same rule at its size: one row of
  `track.emptyPx` naming the issue (`SectionLayout.note`, quiet, in its first track's row), its other tracks not drawn,
  never a blank well per track; the canvas and the SVG draw the same list. Why: the issue was only in the messages, and
  the section drew its tracks as blank bands.
- **Past the cap, a track's lanes scroll inside it** (`track.overflow: scroll`, the default): the lanes keep their
  sticky lane, the band's top lane is its `bandTop` in lanes (the section's band viewport, as a rows band's, clamped to
  the lanes: `RangesLay.top`, `scrollMax`; `laneY` is shifted by it), the lanes out of the band are no marks (draw
  lists, hit index and labels hold the lanes in view), a thin rail at the band's right edge shows the window while the
  lanes overflow (`drawRail`), a 1 px edge in the line ink (`msui-line`) where lanes are cut, above the first lane in
  view and below the last (`drawScroll`), the header, the label and the tracks around stay in place. Why the edge: the
  rail is drawn only while the lanes overflow and is easily missed at rest; a cut edge says "more here" where the cut
  is, quieter than the rail. **A source's reachable region** (the section's own extent, its tiles at the level that fits
  it) is read as a margin want of its own under the layer's bounds (`ranges-reach.ts`) and its items packed once all are
  read and the view has settled; past the bounds nothing is read and its track is as tall as the lanes in view, said
  once (`seq.render.reach`, info); where the fit level is coarser than items (a density, whose lanes nobody knows)
  nothing is read and nothing is said. Why: a source's track sized by the view's items alone grows and shrinks as it
  pans, while the reachable region is what a pan can reach, bounded as the view's own reads are. A track's own `height`
  is its cap and its height: lanes past it scroll; a band under one lane draws one lane centred (EC-249). Rings and text
  never scroll: past the ring's width the lanes compact, then the density row. `track.overflow: compact` squeezes the
  lanes into the band, `density` puts what does not fit in a density row at its bottom (`ranges.overflow` then says
  whether the rest or the whole layer). The most lanes a layer packs is `ranges.maxLanes` (1,000). **An export** draws
  every lane up to `export.maxTrackPx` (4,000) (`export.lanes: all`; `view` draws the band as on screen), the live
  scroll untouched. **A gene model's label with no room before its model floats at the data's left edge** over its
  hairline, on a backdrop, never dropped while its lane is shown.
- **The section's `heights` names the sizing**: `content` (the default: tracks of one kind, their shown layers' types in
  order, share the tallest lanes **when close** (their lanes, content less the label lane, within 2 lanes or 2x of the
  cluster's smallest: clusters by sorted lanes, so the tracks' order never matters, 1, 3 and 5 lanes are {1, 3} and {5};
  a far track fits its own), each with its own label lane, `SizedTrack.label`: a Reverse strand whose labels all fit
  inside reserves no empty lane beside a Forward one's), `uniform` (every content-sized track the section's tallest),
  `fixed` (each its types' fixed height, `heights` above), or an extension's `<id>:<name>` sizing (`TrackSizing`, a
  `track-sizing` registry entry; one not registered is `seq.render.heights` and the tracks fit their content;
  `ContentSizing` is public for one to wrap). A track's `height` overrides any. **The host's `trackSizing` port**
  (`TrackSizingHook`: the section, its `SizedTrack`s with their content heights, the named answer) has the last word; an
  answer of another length is ignored. Text keeps its own thin bands. A navigator's picture sizes its tracks with the
  view's sizings and port, and has no label lane.
- **Kept while their key is**: a section's heights and its tracks' contents are kept in the layout state by the section
  (its shown tracks, the px a position of its extent, the config, the layout, the metrics' version, the registry, the
  port), so a pan runs neither the sizing nor the port; a layer's content is kept by its prep (its label check by the
  fit, the font and the metrics' version).
- **Marks centred, never below the band**: the band's lanes below its padding, the label lane above them, the block
  centred in the band by the whole data's lanes (`RangesLay.laneY`, `labelY`; a band with more than two lanes to spare
  starts them at its top by the padding, evenly: the author, 2026-11-21, "the spacing around the transcripts is weird"),
  the marks in those lanes only (a band taller than its content, by `uniform`, kind or its own height, draws none below
  them). A sticky lane that would leave an item out of lanes enough for the whole data is packed fresh before any item
  goes to the density row. A band too short for its lanes (a text line's underline, a navigator's miniature, a ring's
  width) drops the label lane, then compacts its lanes over the whole band.

### Labels inside if they fit, else beside

- One rule in both layouts (rings: the sink, Rings layout). On a linear track an item's label is drawn inside the first
  of its marks it fits whole in (the mark's part in the box, less its arrowheads and a 3 px inset each side: a mark cut
  at the section's edge keeps its label within the box, never clipped mid-glyph); else in the track's label lane at its
  leftmost mark's x, moved right clear of a label placed before it with a short leader from its own mark (at most its
  own width, or 24 px; an item in a lower lane whose start is under a mark above rises from the first x of it with no
  mark above, `LabelLane.clearX`, else is not moved there); **a leader never crosses another label or a mark above its
  item** (the label lane's labels, the marks of this and the earlier layers: `LabelLane.crosses`), so a label that would
  need one goes on, as does one the lane cannot hold, or one on a track with no label lane: **inside cut** with an
  ellipsis in the first of its marks that holds at least `labels.minChars` letters (4) and the ellipsis, the most
  letters that fit (a label of `minChars` letters or fewer only whole), else dropped (the hover card names it, whole;
  the address too). The canvas and the SVG cut alike (one layout, the text-metrics port); a cut is made once
  (`range-labels.ts`). Why: a label vanishing whole from a box a step of zoom narrower reads as lost data (the author).
  **A run is labeled once**: items of one layer with the same label, each less than the label's width from the one
  before it in x, get one label at the run's start and none of their own (`firstOfRuns`; the label's hit is the run's
  first item; the hover card names each). **One label lane a track**: its layers' labels beside share it, placed by one
  priority, the layer's order, then the longer item. An item is labeled once. The same font and size inside and beside;
  the ink is the contrast rule's inside a mark, the text color beside it (decided). A placed label's hit is its item's.
- **Placed per layout** (the layers', in their order, allocation-free once warm): a pan in the same level lays the
  layers out again and places their labels again in view, as their marks are; never on a hover.

### The grid layout

`layout/grid.ts` (`GridLayout`, `GridNav`, `GridPlacement`): a section of two axes (`layout: grid`).

- **One strip, the plot**, whose transform is x and which carries a second, `strip.y` (`Strips.ys`, an `AxisTransform`
  down the strip's frame, absent in every other layout), read by a layer as `ctx.axisY`; a layout with `axesY` lays its
  `section` layers per strip (they read `ctx.axisY`). Why a strip property: the layer stays a straight-axis layer; only
  the grid has two axes.
- **Every band covers the plot**: the tracks overlay, later over earlier (`fillBands`; `at` gives the last band holding
  the point, the topmost: the placement's `overlay`). A missing value is transparent, so two grids on one pair of
  systems merge later over earlier (EC-59).
- **y** (`ResolvedSection.y`): following x on the same system takes x's pieces, window and direction; following a
  section through a path maps that section's window (as `follow`); else the viewport's own `y` (`{ start, end }`), read
  by `GridNav` (`pan`'s dy, `zoom` and `fit` on both axes) and by `sameKey`. With `follow_y: x` the field is absent.
- **Size** (EC-109): x is the data box (the view's x, aligned with the sections it shares x with); the height is the
  data box's width over `aspect` (1), capped by the room, the larger of `heights.grid` (a floor, decided) and nine
  tenths of the view's height below the section's top. At least 40 px. `aspect: 'none'` takes the tallest track's
  height. **A plot's box is fixed** (decided): no zoom or pan of x or y changes it, so cells are rectangles when x and y
  show different spans. Why: a box that followed y's window resized the plot under the pointer, moved the page and the
  tracks below it, and let the wheel fall through to the page. Why the floor: a view sized to its content would
  otherwise feed its height back into the room and shrink.
- **Chrome**: the label column (the first track's label) and y's first and last positions at the plot's top and bottom,
  their strings made at place (a draw allocates nothing).
- **Categorical chrome** (EC-35; `layout/grid-members.ts`): no first and last positions; the members' labels, a label
  every `ceil(rows.labelMinPx / px a member)` members, y's at the label column's right edge, x's as placed letters at
  45° up from the plot's top (their advances measured at place, kept by font and text), the run capped at `labelWidth`;
  the box grows by the x labels' room above the plot, fixed (never moved by a zoom); the track's label above the plot
  when that room holds it. `hitChrome`: a y label, or a point on an x label's run, is its member (`target: 'row'`, the
  rows system and the member): a click selects it (built). Why 45°: upright labels overlap at a member a few px wide,
  vertical ones read sideways.
- **A grid over blocks** (its section's blocks a leader's, "Resolved view"): a strip a pair of blocks in view, x's block
  across (`strips.block`) and y's down (`strips.yBlock`, its first unit `strips.yFirst`, in the lays' key), each block
  laid as a row of blocks is (`BlockRow`, gaps between them), y over x's window and the plot's height (over two sections
  of blocks, `gridYBlocks`: y the second section's blocks over its own window, each axis its own gaps and runs, a
  reversed y block flipping its side, EC-145; `Hit.yBlock` indexes them); the strip's bands that pair's cell; `at` finds
  the strip by x and y. Its follow is the identity on the leader's units (the tracks layout's "several systems cannot
  follow" does not apply; a follower that is no grid still is refused). The y blocks' transforms are made once a place
  and shared by the x blocks' strips. A hit on it carries its x block (`Hit.block`) and its y block (`Hit.yBlock`). Each
  block's edges are on the device grid (`BlockRow.snap`: its strip's x and width, its y block's top and height), as the
  tracks section's row above is, so the columns above and the plot's align and the cells' clip and the tiles' edges meet
  exactly: no cell past its block's edge, no gap's ink inside it; a cell's rect is cut at its axes' edges. A chain
  boundary is the blocks' gap with no line in it (decided: the gap and an off-centre hairline together read wrong); a
  grid over two sections of blocks (`follow_y`) tints its gaps, x and y, with `msui-line` (a step off the cells' ground,
  in both themes) in the background pass over the wells, under the data, so a block-pair cell reads as a cell (the
  single-section grid, the PAE plot, has none); a `seq-break` hairline a device pixel wide only where two blocks in view
  touch with less than a device pixel between them (down the plot at an x boundary, across it at a y one). Chrome: the
  first track's label at the plot's top, each y block's label at the label column's right edge at its top (below the
  track's label when it starts there).
