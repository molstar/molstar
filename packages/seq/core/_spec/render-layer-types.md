# @molstar/seq-core: render: layer types

Part of the specification indexed in [README.md](README.md).

This file continues "Render", which begins in [render.md](render.md).

### Layer types

`LayerType<Prep, Lay>`: `name`, `fallback?`, `shape?` (the shape it reads: required of a type past the built-ins, an
extension's, which the resolved view places by; one without it is unknown there and drawn as its fallback),
`prepare(layer, model)` (tier 1, cached per resolved layer), `layout(prep, ctx, data, overlay, prev?)` (per viewport;
`prev` is its last layout, to reuse buffers and keep lanes), `draw(lay, pass, out, emphasis?)`, `hit(lay, at)` (the
point in `at[0]`, `at[1]`: an array, so a hit boxes no number), `legend?(lay, { title })` (its channels' legends),
`domain?(lay)` (the y domain it drew). `LayoutContext`: the band's box and the strip's transform (in the strip's frame),
the section, the layer's key, the device pixel ratio, the config, the tokens, the text port, whether the view settled,
`want`, `report` and `theme` (the schemes, the measures, the scales and their held domains, the reader's substitution),
and per strip `strip`, `span` (the union of the strip's bands: what a frame with `across` outlines), `place` (the
section's placement, for a `section` layer), `labels` (`inside`, or a sink a layout collects labels into: rings),
`bandTop` and `rowScale` (a band that scrolls its own rows). Generic additions, no layout named: `used?(lay)` (the
height it used on the strip, 0 for nothing; the band's height when absent: text collapses a band no layer used, and only
the layer knows its lanes), `scope` (`strip`, the default, laid out a strip at a time; `section`, once a section, drawn
in page coordinates: what crosses strips; `bridge`, internal, once a bridge with its `BridgeLayoutContext`: Bridges),
`axes` (2: a second axis of its own, the y path in Emphasis).

- **Words** (optional, built-ins need none): `describe?(hit, lay)` (the hover card's lines for a hit of its layer: the
  first its title, the rest its rows, `label: value`), `summary?(lay)` (its layer's ARIA description, set when the frame
  settles) and `announce?(lay, system, position)` (what the keyboard cursor adds at a position). The viewer calls them,
  its own text after (viewer "Hover card", `seq:layer`). Why hooks, not exports: the card, ARIA and the cursor stay the
  viewer's; a layer (an extension's ribbons) supplies only its words.
- **The item at a position** (`itemAt?(lay, position)`, on the data's system): the first item over it, with the extent
  `items` says and the value it is drawn by. Why beside `items`: a reader of one place (a lens, at each move) names no
  other item; a type without it is read by `items`.

- **The ranges layer's modules**: `render/ranges.ts` (the layer type: its prepared form, lanes and marks, hit, legend)
  and beside it, a concern each, `ranges-lay.ts` (what it keeps), `ranges-content.ts` (its content: Track heights),
  `ranges-beside.ts` (labels beside), `ranges-draw.ts`, `ranges-density.ts` (the heat strip) and `ranges-theme.ts` (its
  channels).

- **Channels a type reads** ("Themes"): `letters` `color` (the alphabet's scheme by default) and `ink`; `ranges`
  `color`, `size` (a share of the lane, the mark shrunk about its middle, its lane and hit box kept: EC-137) and
  `opacity`, a dictionary-coded field colored once a code; `values` `color` (uniform, or a bar by its value; a line's
  color follows) and a `scale`; `secondary` `color` (its classes in the `seq-ss-*` tokens, keyed by the `secondary`
  scheme; a form reads `kind` as the class word); `variants` `color` (`seq-variant`) and `size` (the head's radius, on
  `sqrt` unless the form says; its hit box kept); `ruler` none (`seq-ruler`). A channel's issues are said in every
  layout that reads it. A layer draws the first type of its fallback chain the target has; none is
  `seq.render.layer.type`.

- `letters`: a section's own letters, or another system's through a path that pairs positions one to one (identity,
  offset, segments, pairwise, an alignment row: a letter its image's cell; a section position no letter lands on, a gap
  mark; a letter with no position, a caret at its boundary, `projectBoundary`, EC-29) or a residue to a codon (its fine
  places carried as runs, each run a part: a codon split by an intron is two parts, the letter drawn in each part with
  room, EC-117; `code`: `auto` three-letter codes where the narrowest part in view has room, `one`, `three`); any other
  path is `seq.render.layer.letters` with its reason (a nucleotide on a protein's axis is a third of a residue and an
  intron or UTR nucleotide has no place there; a many-to-one path gives a cell several letters). The density step
  follows the layer's own cell (a residue three positions wide). A residue its codon does not translate to is marked by
  a bar along the bottom of its cell in the conflict ink (its cell keeps the residue's fill: a lone conflict reads as a
  mark, never a bar of conflict at the fit view) once the section's letters are held (`codonPairs` with the map's
  genetic code, EC-16); nothing is said before. **Complement** (`complement`): `auto` draws a nucleotide as its
  complement where it is read against its strand on screen (the axis's direction times its run's is −1: a reversed DNA
  axis shows the other strand read 5′ to 3′), `always`, `never` (EC-233's rule, changed); a protein never; letters shown
  never change data (model, status and search read the stored ones; colors by letter read the shown one). A cell a
  position (a part) colored by class, letters on them, a tick a position at `dots`, one bar a piece in view at `bars`
  and `density` (presence needs no data). A hit through a path carries the data's element as `extent` (the residue on
  its protein) and its parts on the section's system as `hull` (its codon); its hover outlines each part. **Molecules**
  (`render/letters-molecule.ts`, `MoleculeLettersType`: the letters wrapped, registered under `letters` in the core
  letters' place by the default compositions, `BuiltInRenderRegistry`; `renderSvg` loads it as a chunk of its own only
  for a spec with molecules, complexes or modified residues; `BuiltInLayerTypes` and a minimal composition keep the core
  letters, so a view of plain letters never reads it): on a molecule's residues (or a unit of one) a cell a residue
  labeled by its component code, on an atoms system a cell an atom labeled by its element symbol, where the label fits
  at the letter sizes (no letters are read: the labels are the model's); the cells' fill `seq-sequence` or a uniform
  `color`. **Modified positions** (`modified`, on the section's own letters or through a one-to-one path; the data
  system's modified index, alternatives one mark): `mark` (the default) a dot at the cell's top right in its letter's
  ink (`letters.modifiedMark`), a bar over a component of several positions (CRO), a tick at the strip's top below the
  cells; `code` the component's code in place of the letter where the cell has room for three letters (the mark
  elsewhere, EC-117); `tint` the cell outlined in `seq-modified`; `none`. No value changes a cell's width; every
  modified position in view has its mark at every step. A modification's color is never the residue scheme's.
- `ranges` **over links** (a complex's or a molecule's `pairs` child, `data` naming it): each end on the layer's system
  (a block's unit) a mark at its site, its label the other end (`→ Glycan 1`), its category the link's kind: the entry's
  `ends` (`LinkEnds`), an inline ranges plan a system (`<links>#<system>`), built when the view's `layerOf` places such
  a layer on that system and not before (the store and the export open the plans built). Why lazy: most links are only
  arcs, and a plan encodes a table. Placed on each section or block with an end (`seq.view.layer.unplaced` where none).
  A data `pairs` node has no ends plan: its ranges reader is not built.
- `ranges`: items in sticky lanes, carried onto the section along the layer's path (a domain on its gene: a piece an
  exon); labels inside marks 24 px or wider (faded past the mark), or inside a narrower one when they fit whole with 3
  px a side (a modified residue's code over its one position; none below 8 px), drawn in the `labels` pass. At `bars` a
  lane's marks touching within a device pixel merge into a run, drawn in the fill of its items' majority color group by
  width (each mark weighs its width, so a long deletion merged with the SNVs at its ends keeps its colour; a palette's
  value, in the legend's order on a tie; never the neutral colour), and a hover over a run of several categories lists
  them (`Hit.categories`, the card's "Categories"); at `density`, or a density table, one heat strip, a device column a
  pixel, except a list of few rows (at most one a CSS pixel of the band): those stay items, each its own mark, so a
  chromosome's bands at its fit keep their labels, hits and arrows. **A dense layer keeps its colours** (`themedStrip`,
  `ranges.density: 'theme'`, the default): more items than the band's pixels at `density`, coloured by their data (a
  colour that is no constant) and read as items alone (no source's density bins, which hold no colour), is one strip in
  the theme's colours, a device column a colour: a `continuous` palette's colour of the mean value of the column's items
  (`RangesLay.values`; an item counts once a column it covers, a missing value in no column), any other the colour most
  of the column's items take (their colour groups, as a run's majority, a tie to the earlier group; past 64 groups the
  count strip); a column no item covers clear. Its legend is the colour's, the values of the items in view
  (`RangesLay.themed`); its counts stay the strip's, so what it used is read as the count strip's. A layer of one
  colour, a source's bins, the row past the lanes and `ranges.density: 'count'` draw the count strip (no legend). Why: a
  readout a gene a row over a whole genome's ring is denser than its pixels, and the count said nothing of the data its
  colour carries; a mean and a majority say what the data says at the column. Items past the lanes collapse into a
  density row in the last lane, the rest drawn as items (`ranges.overflow: 'extra-lanes'`), or the whole layer becomes
  the strip (`'layer'`). In a band under a lane's height (a text line's underline) the strip uses only the light
  `ThinStripShare` (0.3) of the density ramp, so it reads as a band, not as a dark rule. **The connector** (`connector`,
  `line` when absent, or `none`): an item the path splits into pieces with shown positions between them that it does not
  reach (a domain over a gene whose intron is shown) is joined by a hairline at its lane's mid-height from one piece's
  end to the next's start, in the item's colour at `ranges.connector.alpha` (0.6), `ranges.connector.width` thick (1 CSS
  px; `ink: 'muted'` the muted ink instead), in the data pass, so the canvas and the SVG draw it alike; the pieces' ends
  there stay square. Across a collapsed break (zero units wide) nothing is drawn; with `pad`, a gap with shown positions
  on both sides of a break is one, the line through it (the break's hairline over it); only at `items` (not `bars`,
  `density`). A hit on it is the item's; the hover draws it in the hover ink as thick as the outline, a selected item's
  in the accent. Why: a gene model's convention, the pieces read as one item. A **span row** (`start = end` with an item
  extent wider than it: the item, no piece in its tile) is no mark; its item is drawn by its other rows.

  **The gene line** (`line: 'gene'`, `render/ranges-gene.ts`): rows sharing a key are one item's pieces (a transcript's
  exons, a BED12's blocks) **in one lane**, the lanes packed an item at a time by its whole extent (`itemStart`,
  `itemEnd` on its rows, else the hull of its rows in view; inline data's content counts an item a lane by its hull).
  Each piece a square box, full height between the item's `thick_start` and `thick_end` (a numeric field: the CDS) and
  `ThinShare` (0.5) of it outside (the UTRs), about the lane's middle; all full when the item has no thick part (NaN, a
  non-coding GFF transcript), all thin when it is empty (`thick_start = thick_end`, UCSC's non-coding BED12). A hairline
  across the item's extent (the connector's arrays, width, ink and alpha: drawn under the boxes, hit as the item,
  hovered and selected with it; `connector: none` draws none) with **chevrons** every 12 CSS px pointing along the
  item's `strand` field on the screen (a reversed axis turns them), anchored to the hairline's unclipped start so a pan
  moves them with the data, `min(3, laneHeight / 4)` px tall and none in a lane under 6 px. No arrowheads (the chevrons
  say the strand). **Its label** (the item's `label`) is plain text in the text ink, in its lane, ending `LabelGap` (4
  CSS px) before the model's start on the screen: the lanes are packed with that room before each item (its width and
  the gap, in positions at the view's scale), so each model whose room lies inside the band has its label whole; one
  whose room runs past the band's left edge has none. Never a box, never over the pieces; a hit on it is the item's; no
  label lane (a lane under 10 px draws none). **A canonical item** (a `canonical` field with a value, the GFF3 and GTF
  readers': `Canonical`, `MANE Select`) is packed before the others (`GeneScratch.marked`, the sort's first key, then
  the start), so it takes the first lane its extent leaves free, its gene's stack first, and its label is bold (the item
  font in bold, `boldOf`, measured so: its room is its bold width); no item marked, the order and the labels are the
  unmarked ones. Why: the data says which transcript is the one to read; the viewer never picks. The boxes are never
  merged into runs (`bars` keeps them; `density` is the strip). Why: igv's and UCSC's gene model; a GFF's transcripts
  are items with pieces, and a line style is how they are joined. A warm draw and hover allocate nothing (the gene
  models scenario). A source's lanes (its whole data's not known) are centred by the most the layer has shown, every
  lane when the last is the density row, so no lane runs past the band.

- `values`: bars, or a profile where a position is under 4 CSS px. From 4 px a bar a position: a 1 px gap, rounded tops
  (2 px), at 60% of the series color. Below, one stepped profile over the device columns' extent
  (`values.aggregate: 'minmax'`, so negative extremes show; `'max'` the maximum alone), from positions or bins: the area
  under it at 35%, a 0.75 px top line in the full color. The top 10% of the well is headroom (a value at the domain's
  top never touches it), a hairline marks the baseline (zero, else the domain's low), and a missing value (NaN) is a
  gap, never a stub or a zero. A bar is round at its free end (a negative one below the baseline) and takes no gap where
  a cut at the window's edge leaves it narrower than the gap and a device pixel; an alpha multiplies the series color's
  own; a per-value color starts a new profile run where it moves by a step (the top line stays one line). The `line` and
  `area` encodings share the headroom, the baseline and the gap, so a line and bars on one `scale` align. The hover
  outlines the value's own extent, from the baseline to its end. The fill is clipped to the well's squircle. Why: at a
  pixel or two a value, full-ink columns read as a jagged block, not a profile; a gap says "no data" where a stub says
  "low". The domain is the layer's `domain` param where given, else open: computed from the values in view when the view
  settles, held while it does not. On a log scale (the `scale` node's `type: 'log'`) heights go by the values' log10,
  each decade an equal step, a value at or below 0 under the domain (no bar), and an open low end is the smallest
  positive value in view (EC-215; why: a linear height over a 1 to 10^4 domain puts every value under 10^3 flat). **A
  color from the value** (`color` by `value`: a scheme, a ramp, pLDDT's bands) is the data, and a tint would no longer
  match its legend: it is drawn at full strength (a bar, a line, a dot), the profile's and the area's fill at 90%; a
  uniform series keeps the tints above. Why: at 60% pLDDT's "very high" and "confident" blur. **Dots**
  (`values-marks.ts`): a line and an area draw a dot a value from 6 CSS px a value (a polygon of 16 corners, 3 px
  across, the value's color or the series', in a ring of the well's ground 1 px wide, over the line; a missing value has
  none), and `points` draws only dots, at every value of a per-position step; below a pixel a value (the device-column
  steps) a thin vertical mark of the column's extent, min to max, at least a device pixel tall, in the value's color.
  `points` has the headroom, the baseline hairline and the clip of the others; its hit is the position under the pointer
  (the line's), its hover a ring on the hovered dot (outside it by the hover offset; at the column steps the extent's
  outline). Why a polygon: the draw lists have no circle, and the squircle's corner is not one. A warm frame, draw and
  hover of each encoding allocate nothing. **Reference lines** (`reference`, `values-reference.ts`; EC-217; the language
  `0.11.0`): up to four hairlines across the well, each at a value of the layer's y, `{ at, label?, color?, style? }`
  (`color` a color, a token or `light-dark(a, b)`, never a theme form; absent: `msui-text`; `style` `solid`, `dashed`
  (absent) or `dotted`). A line is where a value there is (`ys` and the headroom, so a dot at the threshold and its line
  coincide; on a log scale `at <= 0` is not on it: no line). It is 1 CSS px (`values.reference.widthPx`, never thinner
  than a device pixel) over the bars, the profile and the dots and under the hover, a solid one a rect and a dashed or
  dotted one a path with a dash (`dashPx` 4, `dotPx` 1.5: on, then as long off: the draw lists' dash), so the SVG export
  draws what the canvas does; it is never hit and never hovered (its value is in the label and the accessible text), and
  the baseline hairline stays (a line at its value draws over it). A line outside a **closed** domain (the layer's
  `domain`, or the scale node's both ends) is not drawn and said once a layer (`seq.render.reference.outside`: its index
  and value); an **open** end includes the lines (the union of EC-56 gains them), so a Manhattan track whose tallest SNP
  is 6.1 still shows its 7.3 line and a plot with no significant SNP is seen to have none (Provisional). The **label**
  draws at the well's right end with the data pass (before the hover and the cursor), above the line, `labelPx` (10) in
  `msui-text-muted` over a patch of the well's ground, only from `labelMinWellPx` (40) of well, below the line where it
  is within a label height of the well's top, cut with an ellipsis to the well's right third, the later of two
  overlapping labels dropped (its line stays) (Provisional); the text is "label · value" ("genome-wide · 7.3", the value
  as the legends write one), a line without a label draws the value alone (the reader reads a line's height without an
  axis). The layer's ARIA description (`summary`) says "reference line at 7.3 (genome-wide)" a drawn line. With no
  `reference` nothing is drawn and nothing of this is loaded: the lines' code (`values-reference.ts`) is a lazy chunk,
  loaded when a spec holds a values layer with `reference`, a model waiting for it as for the bridge chunk
  (`values-reference-hooks.ts`). A warm frame of each encoding with two lines allocates nothing. Why: a threshold is the
  genome-wide association plot's finding, and a line from the layer's own scale stays right at every zoom, linear or
  log.

- `frame` (EC-100): an annotation's regions outlined across tracks of its section (`across`: the first and the last
  track's ids, the bands between them too; its own band when absent: `ctx.span`). A strip layer: on each strip a
  region's outline covers the span over the region's x, an end the strip cuts (a line break, the view's edge, a piece's)
  left open, its title (the item's label) in its own band where the region really starts; its outline and title hit as
  the region's item, over the bands they cover (the hit tries a layer with `across` before the band's own). A strip
  without its regions leaves its band unused (text collapses it). No fallback: an outline drawn as bars would read as
  data.
- `ruler`: the section's axis labelled by a numbering (`numbering`: a built-in or one the system declares; unknown is
  `seq.render.numbering` and `ordinal` is used; a source's draws no tick until its labels are in, Numberings from a
  source). A tick at each label that is a multiple of a step of 1, 2 or 5 × 10ⁿ, the least whose ticks are
  `ruler.labelGap` px apart, at least 1 (positions are whole: a 5-residue chain wide on screen read 1.2, 1.79999…); a
  label that does not fit (between the data box's edges and the labels already drawn, 6 px apart at least, majors first)
  is skipped, never shrunk. Majors are the step's round values only: the step never counts an insertion, so it holds
  across them, and a round value the numbering lacks (an IMGT gap) has no tick or label, no insertion standing in for
  it. A label with an insertion code (`100A`, `111.1`) is a minor tick from 4 px a position (`MinorScale`), labeled
  where it clears the labels drawn and the data box (one rule for the ruler: the order decides who wins), majors first,
  then the minors nearest a drawn major first, then the shorter, then by position: a number between every pair of majors
  where one fits, the insertion beside a round value (IMGT's 112.1 beside 112) before its neighbour, a label wider than
  its own position too; decided at layout, never on a hover, so no jitter, and the hit card names the rest (the author,
  2026-11-20, replacing "within its own position's width", which left the comb of ticks unnumbered at a mid zoom). A
  part of one position on a row of blocks (a ligand's chip, an ion) has no tick and no number: a `1` there counts
  nothing. A ruler track is unlabelled unless its spec names it; with more than one ruler over a view (two chains'
  numberings, an against view) the spec names each (its chain, its scheme) and the name stays drawn: it is the only sign
  whose numbers are which (intended, never a label the viewer adds). It labels the positions where they are: a reversed
  axis counts down, a collapsed one labels its pieces. Where a text section prints a group's end number (`group_labels`
  not `none`) the ruler draws the tick without its label: a position carries one label, the group's (only where the
  ruler's numbering is the one the group labels print). A numbering of runs (`segments`: `Numbering.runs`) is ticked a
  run at a time, of any length: each run's own multiples of the step, so a gap or a jump is never counted across and
  100,000 positions cost their ticks. Another, over a piece of more than 4,096 positions, or a built-in one, has its
  labels looked up by number (a tick a step), not a position at a time. **The host's numbering**
  (`FrameInput.rulerNumbering`, the viewer's `setRulerNumbering`, `renderSvg`'s `rulerNumbering`): the id of a numbering
  that a ruler with no `numbering` of its own counts by, and a text's numbers where no layer of it names one (each
  block's its own system's). A system that has none of that id keeps its ordinals, with no issue: the host asks once for
  every sequence it shows. Its insertion codes have no tick at any zoom (the residue's words say them). Why the host's
  and not the spec's: which of two numbers a person reads is their choice of the moment, never an edit of the document;
  part of the frame's key. **Units** (`units`): `none` labels the number as its numbering does; `bases` labels an
  `ordinal` ruler in bp, kb or Mb chosen by the step (`@molstar/core/util/genomic`'s `formatGenomic`: 7,668,402 at a
  base step, 7,668 kb at a kilobase one, 7.67 Mb from 10 kb), one unit and one count of decimals a step; another
  numbering keeps its own labels. Why: the writer of a chromosome view says so, never inferred from the alphabet.
  **Where the numbering does not reach** (`unnumbered`; decided, the author, 2026-11-19, the Antibody's light chain:
  Kabat and IMGT number only the variable domain): a position past the numbering's labelled extent (before its first
  label or after its last, found once a numbering, of any length of piece) is in an unnumbered run; a position with no
  label between two labelled ones stays blank. `mark` (the default): the ruler's line over the run is muted and dashed,
  one muted note at its start (`not numbered`, ` by <numbering>` added where the ruler's track label does not name the
  numbering) where it fits clear of the labels, no ticks. `fallback`: the run is labelled by `fallbackNumbering`
  (`ordinal` when absent; a numbering the system declares, built in or inline) in the muted style (ticks and labels at a
  lower opacity), no line and no note. Under `fallback`, a `fallbackNumbering` the system lacks is
  `seq.render.numbering.fallback` and `mark` is used. Why: a blank reads as a bug, and a fallback numbering is the
  writer's choice, never a silent default (its numbers are not the scheme's). Canvas and SVG alike (one draw list). A
  hit is the position under the pointer; the hover card and the live region say its position and `not numbered by <id>`
  there. **On a ring** the step is taken at the ruler's own radius (`labelGap` px there), and a label, upright, stands
  out from its tick's end along its angle by its own box (`placeOnRing`: half its height at the top, half its width at
  the side), so it covers no tick; one that would leave the ruler's ring is skipped as any that does not fit, and its
  room along the ring is its box's extent there. In bases the ring is sized for the digits its ticks read at the largest
  ring (`117.65 Mb` over a range far along a chromosome, not `118 Mb`), one height at every size. Why: laid on one
  baseline and bent, an upright label ran back over the ticks everywhere but at the top. Fallback: none (omitted).
- `secondary`: the items of a `ranges` layer (the class from the `kind` field, else `category`; an inline table cannot
  name a column `kind`, the builder's key for a node's kind and reserved by the S-expression codec, so it writes
  `category`, while a source table's `kind` column reads: DSSP codes or words: helix, strand, UniProt's `Helix`,
  `Beta strand` and `Turn`, anything else a turn), in one band: a helix a block, a strand a block with an arrowhead on
  its C-terminal end, a turn a thin bar. **The arrowhead** is on the piece holding the C-terminal end of the item, found
  among all its rows (an inline annotation's; a tiled source's rows may lie outside what was read, so its items have no
  head: a head on the wrong piece is worse than none) (the end of its last row in reading order: across the origin of a
  cyclic system, the row that starts at it), at the screen side the residues run to (the axis's direction against the
  layer's path's), and not where the view clips that end (EC-130: reversed, across the origin, through a minus-strand
  codon map). An end cut by the view, a piece of the axis or of the item's image is square. The class is the whole code
  or word (DSSP `H G I`, `E B`, `T S`; mmCIF `HELX_*`, `STRN`, `TURN_*`; helix, strand, turn). **Items in a hidden
  stretch** are the break's tick, as `ranges`'. **Copies** (rows of one extent and class) are drawn once, the first hit
  (EC-67). From the coarse level the source's density bins are one strip. Fallback: `ranges`.
- `variants`: the items of a `ranges` layer as sites: a stem from the track's floor and a round head (radius 4 px); the
  heads of one site stand on one stem, spaced 9 px or squeezed to fit; a head and its stem are hit as the item. At the
  `bars` and `density` steps and from density bins a strip counts the variants a device column in the density tokens.
  Fallback: `ranges`.
- `values` with `encoding` `line` or `area` (EC-57): the bars' marks as a path through the cells' centers, held flat
  over the half cell at its ends and at a gap (a hole in the data, a break of the axis), broken by a missing value
  (which keeps its mark at the baseline); a color that changes does so halfway between two positions, the line going on
  to the boundary. `area` fills under each run at 0.35 opacity (0.9 for a color from the value), and both show a dot a
  value from 6 px a value. At the bars and density steps the line follows each column's maximum and the column's extent
  is drawn under it.
- `ranges` with `line`: each item a line in its lane's middle instead of a block (a box and a highlight are blocks), the
  dash and the wave run from the content's start (the item's first position's edge, on its right on a reversed axis, in
  each piece), so a pan moves them with the data; below a position a pixel a run is a plain line. A value that is none
  of the styles is drawn solid and said once a layout (`seq.render.line-style`). With `arrow`, a block is an arrow, a
  line gets a triangle, at the end (the start) of the item on the piece that holds it, by the rule of the strand's
  arrowhead, never on a cut end (nor where the item's rows are not all known: a source's rows give their item's extent
  by `itemStart`, `itemEnd`, and the row ending at the item's end holds its end); a line's label has the page's color
  under it, so the line stops at it; the hit boxes are the marks' lanes all the same. Whether an item has its arrowhead
  is its own mark's width, at the items and the bars steps alike: 4 px or wider, fixed (narrower, the head would be all
  of the mark); an arrow is never merged into a run of bars, and the density step has none.

- **`bands`** (`render/bands.ts`, fallback `ranges`): a chromosome's stained bands in one band, an ideogram: each item a
  block colored by its `stain` through the `giemsa` scheme (grays from the text ink; `acen` in `seq-centromere`), the
  centromere's two `acen` bands as triangles meeting at it (the p arm's tip at its end, the q arm's at its start, turned
  on a reversed axis), a hairline where no band is; its hit names the band (`state`: its label); its items are the bands
  (`items`) and its `describe` the band's name and stain, so a hover card names the band on tracks and rings.

### Data

- A layer's data is its node's access plan (an inline node's own address as the store's source, else its source node),
  the region in view carried back along the layer's path, at the level that fits a device pixel's positions there
  (`fitLevel`; a values layer's, `values.coarser` pixels'); the view at `view` priority and a margin each side at
  `margin`.
- A tile not asked for, pending or evicted draws as a pending placeholder (EC-169), a failed one as a conflict tint; an
  unknown source (not attached) is pending. A band wholly waiting, with room for a word, says "Loading" (`LoadingText`):
  a plain bar reads as "no data". The viewer says it only of a wait past `LoadingMs` (250 ms,
  `FrameInput.quietLoading`): a word there and gone flickers; an export says it at once. Two regions sharing a tile (a
  cyclic view wrapping a short system) read its entry once. The regions a layer reads (the view's, or their image
  through its path) are merged across gaps of up to 16 positions (`mergeNear`): one read over a run of short pieces, not
  one a piece.
- **The level rules by shape** (`layer-data.ts`, each bounded by `maxTilesPerWant`): values, ranges, letters, cells the
  coarsest level no wider than `k` device pixels' positions (`layerLevel`); a grid the **finest** level whose bin is at
  least `grid.binPx` device pixels on both axes, coarser while x tiles × y tiles pass the bound (`gridLevel`); pairs two
  reads (`pairsLevels`): bins at the coarsest level no wider than `pairs.binPx` device pixels' positions, items as items
  tiles at the finest level whose tiles over the view fit the bound; the items gate (`itemsGate`): asked once the bin
  pairs with an end in view sum to at most `pairs.maxArcs`, kept while the items in view stay at most
  `pairs.itemsHysteresis` × it (EC-171: no "load anyway"). A 2D read (`readGridTiles`) wants the view and a ring of
  `grid.marginTiles` tiles at `margin`, each tile a pending or failed rect until loaded, a symmetric grid's mirror tiles
  read transposed.
- **Zoom in** (a layer's wants carry its key, `Want.layer`): a layer whose wants together the store refused (past
  `maxTilesPerLayer` tiles or `maxBytesPerLayer` of read cost, `layerRefused`), or one of whose wants is past its own
  bound at the coarsest level there is (`maxTilesPerWant`: a VCF's one level over 83 Mb, a matrix of items only; the
  section's reads note it, `wantRefused`), draws its band hatched with "Zoom in to read: ⌘/Ctrl+scroll, or +"
  (`ZoomInText`) and says `seq.render.zoom_in` (info); distinct from pending, which settles by itself. **Only where data
  exists**: a want past `maxTilesPerWant` whose source's index says nothing is stored over its whole span (`readCost`
  exactly 0, `knownEmpty`) is no refusal: it is read as nothing there, and the track says "no items" in its quiet row.
  Why: the hatch says "there is data this level cannot draw"; over a region with none it would say the wrong thing (a
  tabix VCF's empty chromosome at 83 Mb). A change of refusal lays the view out again (the renderer's and a section's
  reads keep it). Canvas and SVG draw the same list.
- **An item's key** is its `id`, else its `row` (a null `id` falls back to `row`), else its tile and index; never its
  extent. A key seen in an earlier tile is that range again and is not drawn twice; within one tile a repeated key is
  another piece of one item (a wrapped row).

### Layer colors

`render/layer-color.ts`: a layer's color channel as its track compiles it, one path for the layer types and any other
reader (the structure translation's `colorRuns`). The letters, values and ranges types' defaults (the alphabet's scheme,
`token:value`, a colourless ranges layer's categorical place by its key's first appearance in the view, else
`token:range`) and the view's theme context (`viewTheme`: its scales, the held domains, the registry's schemes and
measures, the reader's substitution) are defined there and read by `layoutView` and the types.
`layerColors(view, theme)` compiles a layer's channel through its kept channels with any tokens;
`Renderer.layerColors()` is it with the renderer's theme, held domains (another renderer's when it reads those) and its
last frame's substitution. Why one path: a structure colored by a track agrees with the track, an open scale's domain
the one the view holds, not the data's extent.

- **Built-in fields** (EC-218): every mark drawn on a block's strip has the fields `block` (its block's label) and
  `system` (its system's name; a datum's own field of the name wins), read through the theme environment
  (`ThemeEnv.builtIn`) the layer's channels compile in on that strip (`ChannelContext`'s section, strip and placement; a
  kept channel is compiled again for another block). A categorical palette that lists no values over them takes the
  section's domain (`ThemeEnv.categories`, `ResolvedSection.domains`): the blocks in order, an assembly's names in its
  order before any `include`, so a sequence has one hue on every section of its assembly, never by first occurrence by
  region (EC-191). Compiles over one domain (by identity) and one palette spec share one color function and memo (the
  domain neither copied nor deduped again): a channel is compiled per block's strip, and per compile it was O(n²) at
  3,000 contigs. A pair's field between two places (its `a` end's) is LX's and RN's. Why `builtIn` and `categories` are
  public on `ThemeEnv` (and `categories` on `PaletteOptions`): LX's ribbons and RN's chords color by `block` and
  `system` through the same compile, from their own layers.

### Numberings from a source

`render/numberings.ts`: a declared numbering whose labels are a source's rows (Language, Numberings).

- **Read whole**: the sequence's every position at level 1 (`readSourceNumbering`, internal), a row a position (its
  `start`: a `position` row is `[p, p + 1)`), the label its `field` (a category's text, a number's spelling; `id` the
  row's id; a row with no label is a position with none); the first row of a position keeps it. Held once every tile is
  in, never in part. Why whole: labels need no order, so a part would snap and print other positions than the whole
  does.
- **Bounded**: a sequence longer than `maxNumberingPositions` (2^18) is `seq.render.numbering.limit`, and its tiles are
  never asked for nor its labels held. Why: the labels are held whole, a string a position.
- **Kept**: held labels stay while the source's coverage is the same, whatever becomes of their tiles: an evicted tile
  is never asked for again for them, so a ruler does not ask for every tile each frame. Before they are held, a read is
  kept while its tiles are the same entries.
- **Blank, said**: a tile that failed, or a source whose coverage has no system of the sequence's name (or no length for
  it), is `seq.render.numbering.source`; held labels with rows past the sequence's end (left out) or rows for another
  count of positions than the sequence has are `seq.render.numbering.rows`, each once a read (the ruler reports them at
  layout). A blank ruler labels by `ordinal`, as for an unknown numbering.
- **Pending is waiting**: the query model (`withSourceNumberings(base, model, store, { maxPositions, want })`) answers a
  held numbering, says one not in yet is pending (`QuerySystem.numberingPending`: a form naming it gives nothing, the
  whole system pending, `seq.query.numbering.pending`, so the address is `waiting`, never unknown), and leaves a blank
  one out of the ids an unknown numbering lists. `want` asks for the tiles of what a form named: whoever resolves asks
  (the viewer's addresses), so a link in a numbering no ruler shows resolves. A unit's molecule is wrapped too, so a
  molecule's source numbering numbers its units. The static model alone says a source's numbering is pending: nothing
  there brings it.
- **Who asks**: the ruler at layout (no ticks while they come, never ordinals in their place) and the viewer's
  addresses; a text's numbers read inline numberings only (a section layout reads no store).
