# @molstar/seq-core: data sources

Part of the specification indexed in [README.md](README.md).

## Data

`src/data/` (`@molstar/seq-core/data`): the source protocol, the `seq` format and its runtime, the data store.

### Protocol

- A **format runtime** (`FormatRuntime`: `name`, `formats`, `open(source, { assets, signal, limits })`) opens a
  `SourceEntry` (`address`, `format`, `uri` or inline `value`, an `index` for a format read with one, and the source's
  other params, its transform among them) to an `OpenedSource`: its `coverage`, `read(request, signal)` and the `issues`
  its opening said without refusing it (a file's rows left out), which whoever opens it reports at the source's address
  (the viewer's store model, `attachSources`). `assets` is a narrow port (`readText(uri, signal)`,
  `readBytes(uri, signal)`; both required: every adapter is the package's own, and a runtime does not test for a
  method). Why: a runtime is tested with a fake, never the network. A file that cannot be read is a `SourceOpenError`
  with `seq.source.unreadable`.
- **`limits`** (`maxRows`, `maxBytes`): a parse's bounds, checked before it allocates; whoever opens a source passes the
  store's settings (`maxRows`, 1,000,000; `maxBytes`, 64 MB: the viewer's source sync, the overlay's sources,
  `attachSources`), `DefaultOpenLimits` the defaults. Why: `JSON.parse` makes several times a file's bytes, and the
  assets policy's 256 MB is a download's bound, not a parse's.
- **Coverage**: systems (unique names, lengths ≥ 0, alphabet, cyclic, aliases), shapes per listed system (with a ranges
  table's fields), integer levels ≥ 1 as bin widths, ascending, at least one (`[1]` without levels), nodes known up
  front (`checkCoverage`).
- **Positions stay int32** (the tables' columns): a sequence a file declares longer than 2^31 − 1 (an axolotl or
  lungfish chromosome) is refused at open by its runtime, said by name (`seq.source.too_large`: VCF's `##contig`,
  chrom.sizes), the others read (a `seq` file's system past it is malformed); a position past it in a line is that
  line's issue, never wrapped. Why: widening every position column for a handful of genomes is the protocol's change,
  not a format's.
- **An answer** is tables by shape and the dynamic nodes the region brings (`{ key, node }`, a spec node of its kind),
  or a failure: `failed` (retried with backoff), `malformed` (fails at once, with a cooldown), `not-served` and
  `too-large` (never retried; too large asks a coarser level). Cancellation rejects with an `AbortError`, never an error
  state; an `AbortError` the store did not ask for is the source's failure.
- **A data adapter is a format runtime**: the core's runtimes are the default adapters of a family, "seq data ports"; a
  host's adapter (a structure viewer serving what it holds in memory) is another runtime for the same formats, put in
  place of the default by `withAdapter` (Context, Registry entries). Why: reading by region, waiting, issues and node
  identity are already the protocol's; a second mechanism would duplicate each. A host's adapter for a source it does
  not hold hands it to the default (its fallback); a source's `ref` (a host's name for data with no file) rides on the
  entry for it, never read by a default adapter (EC-185).
- **Two optional members, every runtime unchanged**: `RegionRequest.field`, the values channel asked (a `values` node's
  `field`: `plddt`, `b_factor`; absent, the source's default value; a source serving one value ignores it), and
  `OpenedSource.changes(fn) → unsubscribe`, the adapter telling that its data changed (a host's edit; whoever attached
  it reopens it in place: Store, Reattach); a change since the source was opened and before the subscription is told
  too, so an edit while it is being opened or attached is never lost. A source read once (a file) has no `changes`. Why:
  one source, one open and one parse serve every channel; a host's edit is a new reading of the same source, not a new
  source.
- **In memory** (`RegionRead.now(request)`, optional, on the `read` function itself): the source holds its data, and
  this is `read`'s answer without a wait; undefined: this one is read (a pyramid's level, made in slices). On the
  function, so a wrapper that gives its own `read` is never passed by; one that passes it on says so
  (`readWithNow(source, now)`, the source and not its `read`, whose `this` it keeps). `inMemory(answer)` makes both from
  one answer; an inline node, a file read whole and a channel or summary over one have it, a source read by region and
  `delayedSource` do not. Why: a promise alone puts what is at hand a frame late, and nobody can tell it from a remote
  read.
- **Conformance**: every adapter passes one suite (`data/_test/conformance.ts`): a well-formed coverage whose nodes the
  language takes; each listed shape read whole at level 1 an answer in the protocol's shape (a region shape served,
  never failed: a grid read by both axes, a sided system on its side), with a channel asked or not; an aborted read an
  `AbortError`; `changes` stopping once unsubscribed; and (`checkRegionReads`) each listed shape read by region equal to
  the whole read clipped (`sliceTable`) at every level it lists, a grid by both axes, a sided system on its side, and a
  pair found from either end. Why: a host is code Seq\* does not own.
- **The region shapes** (`pairs`, `grid`, `matrix`, `rows`; `Shapes`): `pairs` on 1D tiles by either end (a tile holds
  every pair with an end in it, the other end anywhere: EC-62, EC-208), its finest level a `list`, coarser levels `bins`
  (the pairs level); `grid` on 2D tiles (`RegionRequest.y`: the second axis at the same level, square levels), `dense`
  or `sparse` with its `fill`; `matrix` positions tiled and states whole (`items`, a column an item at its own extent,
  `value` or `codes`; coarser `summary`); `rows` keyed records on a records system (`keyed`). Why: each read is bounded
  by the screen, never by the data.
- **Items tiles** (`RegionRequest.items`, `ItemShapes`: `ranges`, `pairs`, `matrix`): a list form at any listed level,
  the level only the tile's width, every item with an end in it, uncut; a source with one level serves it as a level-1
  read of the tile (the summaries map it). Why: a wide view reads items in few large tiles, never past
  `maxTilesPerWant`.
- **Sided pairs** (`SystemInfo.side`, `RegionRequest.side`): a pairs source between two genomes lists a name once a
  side; a request reads its side's end alone. Side `a` is the `from` side of the map the pairs serve.
- **Coverage of a shape** (`ShapeInfo`, all optional): `y` (a grid's second systems, or `'*'`), `symmetric` (served
  once, at or above the diagonal by `(system order, tile)`), `aggregate` (`sum`, `mean`), `binBy` (`type`: a category
  the pairs bins keep), `states` (a matrix's), `whole` (a whole-assembly system: listed sequences end to end, listed as
  a system itself, served at coarse levels).
- **`OpenedSource.readCost?(request)`**: a tile's read cost known before reading it (compressed bytes, tabix's
  `regionBytes`), summed over a layer's tiles by the store (`maxBytesPerLayer`).

### Names

- **A capability, not a shape** (EC-228): `OpenedSource.findNames?(text, { max, prefix }, signal)` gives `NameHit`s
  (`system`, `start`, `end`: the item's whole extent; `id` when it has one; `label`; the `field` matched), the exact
  ones first, then by prefix when asked, case-insensitive, at most `max` (20). `Coverage.names` lists the fields
  searched (strings, checked with the coverage). Why optional: a source that holds no names (a tabix source, a BED)
  serves none, and no store or language change follows.
- **Who calls it**: `findNames(sources, text, options, signal)` (`data/names.ts`), over the opened sources a viewer's
  source sync holds (`{ address, source }`), asks those that serve it in parallel and merges their hits in source order,
  each with its source's address, at most `max` together. A source that fails is left out, never failing the find; an
  abort rejects with an `AbortError`; blank text finds nothing. Why not in the store: no tile, key or cache is involved,
  and the store's lane stays untouched.

### Tables

- Typed columns, each table with a `form`: `letters` (`start`, a string or uint8 codes with an alphabet); `ranges` as a
  `list` (`start`, `end` int32, `strand` int8, `id` category, `row` int32, `fields` as `{ name, column }`) or `density`
  (`bin` int32, `count` float32, `category`); `values` as `positions` at level 1 (`value` float32 from `start`) or
  `bins` above it (`min`, `max`, `mean`, `count` float32 from `start`, aligned to the level). Why a `form`: one shape
  has two encodings by level. Why fields as a list: any name, `kind` and `$x` too, in memory and in a file.
- **An item's extent on its pieces** (`RangesList.itemStart`, `itemEnd`, int32, optional): each row carries its item's
  whole extent (BED12's blocks, a BED line's own), so a reader of region data knows an item's ends from any tile: the
  ranges layer marks an item's arrowheads by it. `sliceTable` and `joinTables` carry them, and a cut emits a **span
  row** (`start = end` at the item's first position in the region, its first piece's columns) for an item meeting the
  region by its extent with no piece in it, so a region read and the whole read clipped agree (EC-229).
- **The region shapes' forms** (`tables-region.ts`): `pairs` `list` (`aStart`, `aEnd`, `bStart`, `bEnd` int32;
  `aSystem`, `bSystem` categories, both or neither; strands int8; `type`, `id` categories; `row`; `fields`) and `bins`
  (`aBin`, `bBin` int32, `count` float32; systems, `strand` int8 relative, `category`, `sum`); `grid` `dense` (`x`, `y`,
  `nx`, `ny`, `value` float32 x-major, NaN missing) and `sparse` (`xBin`, `yBin`, `value`, `fill`); `matrix` `items`
  (`start`, `end`, `states`, `value` or `codes` item-major, `id`, `label` and `category` (its source's name and its
  kind, a VCF's record `ID` and allele category), `row`) and `summary` (`start`, `states`, `mean`, `min`, `max`,
  `count`, `classes` and `shares`: its own name, not `bins`); `rows` `keyed` (`start`, `key`, `fields`). Pairs share the
  1D forms' names (`list`, `bins`), so a table's shape is told by its columns (`regionShapeOf`) and a table under
  another shape's key is refused.
- **The row forms are one schema** (`tables-forms.ts`, `RowForm`): a form whose rows are columns of one length (a ranges
  `list` and `density`, pairs `list` and `bins`, a matrix's `items`, a grid's `sparse` cells, `keyed` rows) is declared
  once, its columns' names and types, those that come in twos, its fields and its cells; its rows, bytes, checks,
  gathers (a cut) and joins are read from it by one routine each, and the extents by offset or by range share their
  checks (`offsetOutside`, `rangesOutside`). Forms by offset (letters, values, cells, a dense grid, a matrix's
  `summary`) stay written out. Why: a form written out in each routine was the size of both files twice over (about 5 kB
  in a bundle), and a column added to one routine and not another a silent bug. **A pair's identity** is its `row`, else
  its `id` (never `.` or empty), with both ends' systems and starts.
- **A row's identity** is its `id`, else its `row`: a range over a tile's edge is in each tile it touches, with its own
  start, and readers dedupe by identity and start; rows of one id with other starts are pieces of one item (the exons of
  a transcript, read in different tiles).
- `checkTables` checks forms, column types and equal lengths. `checkAnswer(answer, request)` checks an answer against
  its request: a record, a known failure with an issue, nodes with string keys, only the shapes asked, each table within
  the region, ranges with `start ≤ end` and strands −1, 0, 1, codes within their alphabet, at most `maxRows` rows.
- **An answer's bounds**: `checkAnswer` refuses a table whose column is longer than `maxColumnLength` (2^31 − 1) or
  whose values (rows times columns) pass `maxBlockValues` (2^24, a grid or matrix block's bound), before it walks the
  extent, and the store settings carry both; a file's `seq` reader refuses the same (`checkTableBounds`) and a system
  declared longer than a column can be. The dynamic nodes of an answer are at most `maxNodes` (10,000) and weigh at most
  `maxNodeBytes` (16 MB) together by the spec's size estimate, each within the spec's depth and shape (`measureNode`);
  `answerBytes` charges them by that estimate, a flat floor under it. Why: an answer's size is a claim of its source,
  refused before it is cut, joined or kept.
- Cutting (`sliceTable`) keeps letters, positions and bins by offset, and a range or a density bin by its anchor (its
  first position in the region) within the part cut; `joinTables` joins consecutive parts, so each row is held once. A
  pair or bin pair is kept by its ends meeting the region on its system (`Cut.system`; a sided cut its side's end), its
  anchor the earlier end's first position in the region; a grid along x by its bins' anchors and within `Cut.y` on y
  (grid parts join along x only); a matrix's items as ranges, its bins by offset.
- **Bytes** (`answerBytes`): a dense grid tile `nx × ny × 4`, a sparse one 12 a cell, pairs and matrices their columns;
  checked against the store's `maxTileBytes` before an answer is kept.

### The seq format

- The protocol written down: a coverage and `{ request, answer }` pairs as a tree value. A file is a `seq` node through
  the JSON codec (typed columns tagged, atoms lossless); inline, the same record. A failure's `kind` is written
  `failure` (a record with `kind` reads as a node). Reading reports the first misfit (`seq.source.malformed`, at its
  path) and never throws. Why a tree value: one lossless encoding, the codec's. **A file is JSON or MessagePack**, told
  by its first byte: a MessagePack map's marker (`0x80`–`0x8f`, `0xde`, `0xdf`) is MessagePack, anything else JSON (so
  an HTML page or truncated JSON says JSON's error), read through the tree's codec of that encoding; the runtime reads
  bytes (`readBytes`), refuses a file over `limits.maxBytes` before parsing it (`seq.source.too_large`), and loads the
  MessagePack codec only when a file needs it (a dynamic import: a reader of inline specs does not pay for it).
- **Nodes of the molecule kinds** (a molecule, a `compounds` container, a complex with its units and links) are carried
  as any dynamic node, their tables typed through both encodings; the overlay validates each under `data` and runs the
  language's rules on it. Why: the fixtures' form is the protocol's, one reading for a file and a host.
- **Its runtime** joins the pairs of the request's system (by name or alias) and level that overlap the region, in
  position order, each cut to its part; a gap no pair holds is `not-served`, naming its positions (the format is
  explicit: an empty region is a pair with empty tables). A failure among the pairs is the answer; an unlisted system or
  level is not served. A list without ids gets `row` from its place in the file. Inline data (`inlineSeq`) is one pair
  over the whole system at level 1, its length in the coverage; a ranges list alone over a system longer than a tile is
  served too at the least power of 16 whose one tile covers the system, the same rows with an explicit `row` each (one
  identity at both levels). Why: a layer zoomed out on a long system reads that one tile, never the system a tile at
  level 1 (81,307 at 83 Mb), and a small inline payload needs no level between. Ranges lists only: inline values get
  their coarse levels from the store's summaries, letters are read where they fit, and other shapes stay at level 1.
- **Its nodes found by key**: when the coverage lists `key` in `names` (`SeqNodeKeyField`, the protocol's), `findNames`
  finds the dynamic nodes its answers bring by key (the index a lazy chunk, `seq-node-keys.ts`, built on the first
  find): the exact key first, then the keys equal to it case-insensitively (two keys that differ by case are two nodes),
  then by prefix when asked. A hit is the first region whose answer brings it at the finest level that does, never the
  span between far regions (reading one region brings the node: bounded work); its `id` and `label` the key. A key no
  answer brings finds nothing, the source's word that it has none. Why: a ref to a node not held (evicted, or never
  read) asks where to read it, through the protocol's one find. Open: a hit carries no level, so a node brought only at
  a coarser level than the finest is asked at the finest and does not arrive (a `NameHit.level` is a protocol change,
  not made).

### Long integers

- **An id is a name**: an integer past 2^53 − 1 (a bigint, however it came: text, an address, JSON, a list, a `uint64`
  column) is held by a field as its digits, as text (`heldAtom`, `theme/ids.ts`); up to there it is a number. A
  **measured value** (a number role, a matrix cell, a domain's end, a bound of `lt`, `le`, `gt`, `ge`, a stop) is its
  nearest number (`measured`). Why: a field's readers (rules, filters, tooltips, legends) know numbers and text, and
  digits as text keep two neighbouring ids apart.
- **An integer operand meets a text field by its digits**, short or long, in every place an operand meets a field: a
  theme's `eq`, `ne` and `one-of`, a filter, `(item …)` by a field, a template's filter (`operandFits`, `theme/ids.ts`,
  the one rule) and a word property; the checks say no mismatch there. So `5` and `"5"` both find the 5 of a field that
  is text for one long id in it. Text against a number field, a fraction against text, and another spelling (`05`) do
  not match; a number past 2^53 − 1 with an exponent is no integer (it may be an id rounded); an integer property
  refuses a long one. Labels and messages show the digits. Why: whether a column is text depends on its other rows,
  which an operand's author does not see.
- **An element's key (`:id`) is met as a field is** (`operandFits`): a source's id is text, a row without one is keyed
  by its number, and an integer meets both, `(item :id 7)` the id `"7"` and the row 7; text meets text only. No list is
  looked at, so an answer never depends on another row. Its cost: where a source wrote both 7 and `"7"`, or a row 7
  without an id stands beside an id 7, `(item :id 7)` finds both, and that row alone has no address (`addressFor` prints
  none that finds more). Why: an id asked for and not found gives no message.
- **Ordered exactly** (`orderValue`, compared with `<`): values that read as numbers order by value, long ids among them
  as bigints; a row column that holds one shows text, never a number.
- **A column holding one is text**, its short ids too (`isLongId`), so no reader takes it for numbers to color by value,
  sum or size by: an undeclared field of records or a pairs column with a long integer in any row (the first row alone
  does not decide), and every `uint64` column, whatever its values (to a theme's check, the pairs' extra columns, inline
  ranges and records). Seq data (a file or a runtime's table) refuses a `uint64` field by name: it gives ids as text, so
  a cell read from the store is a number, a string or null (`FieldColumn`), never a bigint.
- **Records in JSON** are read by `parseJsonExact` ([codecs.md](../../../core/src/repr/_spec/codecs.md) "Codecs", Long
  integers in JSON).

### Asynchronous sources

- **A region's answer holds the items overlapping it**, not only those starting in it: the store reads whole tiles, and
  a view wholly past a tile's edge reads that tile alone, so an item from the tile before would have no mark. An item in
  two tiles is in both answers, one range (`id` or `row`); the layout keeps it once (key and start). `sliceTable` and
  the test sources follow it; a tiled reader answers a tile with the rows overlapping it.

- `delayedSource(inner, { clock, delayMs })` answers as `inner` does, each answer after a delay (a number, or by the
  request) on a `StoreClock`; an abort rejects at once and clears the timer; 0 is no timer. `asyncSeqSource(data)` is
  the synthetic by-region source (`seq` data answered so); `delayedRuntime(runtime, { formats })` gives it a format of
  its own (`seq-async`). A find (`findNames`) is passed through after the delay when it is a number, at once when it is
  by request. Why: the store's states (pending, cancelled, evicted, failed) are driven by a fake clock in tests and seen
  in a story with the real one, through one source.

### Summaries

- A source that lists level 1 alone and serves values on a system of known length gets coarse levels when attached
  (`withSummaries`, the store's `summaries` setting; `false`: none): `[1, f, f², …]` (`factor` 16) up to its longest
  values system. A system up to `summaries.maxLength` (2^24) gets a pyramid: read whole once at level 1 (checked by
  `checkAnswer` with the store's `maxRows`), every level built from the one below (`binValues`, `coarsenBins`: min, max,
  count-weighted mean, NaN not counted), then the level-1 values let go; its bytes (`summaryBytes`) count against
  `maxBytes` and go with the source. A longer system's coarse tile is binned on the fly from a level-1 read of that tile
  alone, refused (malformed) past `maxRows` positions. A caller's abort is noticed at once, even while the shared read
  goes on. Other shapes at a coarse level are read at level 1 over the same region. Why: a values layer zoomed out reads
  a coarse level within the tile bound, a level costs one pass over the one below, and memory stays within the bound.
- **Levels by shape**: values' and pairs' `[f, f², …]`, grids' `[2, 4, …]` (square levels, factor 2 a side); the
  coverage lists their union, and a shape asked at another's level is cut from its own finer level dividing it and
  coarsened. An items tile at any level is a level-1 read of the tile.
- **The pairs level** (`summaries-pairs.ts`): `binPairs(list, level, { category, field })` makes bin-pair counts by
  relative strand (EC-206), by `type` when the coverage's `binBy` says so, a numeric field summed; an end's bin is its
  first position's. `coarsenPairBins` (`coarsenBins` on pairs bins) sums bins into bins `factor` times wider, exact
  (levels nested). A one-level source's pairs are read whole once (each system's, merged once a pair: kept from its `a`
  end's read), within `summaries.maxBytes` (16 MB, about 600,000 pairs at 26 bytes), merged and binned in slices of
  `summaries.sliceMs` (4 ms; a system's read checked and each level its own task), the shape's first numeric field
  summed (Decided 2), each further level coarsened from the one below; **only the levels that halve the rows below are
  kept**: a dropped level leaves the coverage once the pyramid is built (unless values or a grid list it), a read of it
  meanwhile answered as items. Past `maxBytes`, a coarse tile is its own items read only when the source's `readCost`
  says they fit `maxBytes`, else refused before reading (`seq.store.pairs.levels`: the layer reads coarser, then says
  zoom in). Why: counts are exact at every level and sum across levels.
- **Grid levels** (`summaries-grid.ts`): a one-level grid's listed system pairs (a symmetric one's at or above the
  diagonal) read whole within `summaries.maxBytes` together, each level halved from the one below by the coverage's
  `aggregate` (`sum`, `mean`; NaN not counted); a tile cut from its level. A `whole` system's plane at a level is made
  from the blocks' planes, a symmetric pair's other triangle mirrored. Past `maxBytes`, coarse tiles are `too-large`
  (`seq.store.grid.levels`).

### FASTA

- `FastaRuntime` (`fasta`): the file read whole through the assets port (range reads wait for bigWig); with an `index`
  (`.fai`: name, length, offset, bases and bytes a line) the records are found by it once it is checked against the file
  (five integer fields, unique names, each record after its header line, full lines of the stated size, ending within
  the file), else refused (`seq.source.malformed`); without one, the index is built from the file (`faidx`, samtools'
  layout). A file that is not ASCII is refused: offsets count bytes. Coverage: a system a record, letters, level 1.

### Cells

- **`cells`** (an alignment's rows on 1D tiles of its rows system, columns whole): at level 1 `codes` (`start` the first
  row, `columns`, a byte a cell row-major: the letter's ASCII, gaps `-` and `.`) with the rows table (`label` a
  category, a row's key; `first`, its first residue's number, EC-39; `fields`, the rows' own fields, a column each:
  Stockholm's `#=GS` tags, an inline table's columns past `label`, `letters` and `first`, numbers when every value is
  one; a column not one value a row left out and said, `seq.source.rows.field`, the alignment kept); above it `majority`
  (a row bin per column: its majority letter byte, 255 none, and that letter's share, 0–255), aligned to the level. Why
  columns whole: an alignment is hundreds to a few thousand columns wide, so a tile of 1,024 rows stays within
  `maxBlockValues` up to 16,384 columns (wider is `too-large`), and the store's keys and tiles stay one-dimensional. Cut
  and joined by rows (`sliceTable`, `joinTables`); not written in the `seq` format yet (no reader needs it).
- **An alignment source** (`openAlignment`, `cellsSource`): two systems, `rows` (a position a row, data order) and
  `columns`; `cells` served on `rows` at level 1, a tile a view of the bytes made once. Inline rows read through the
  `alignment` runtime (`AlignmentRuntime`, which resolve binds to an inline `alignment` node); files through
  `AlignmentFileRuntime` (`aligned-fasta`, `stockholm`; the readers' entry). `cellsSource(rows, columns, rowsOf)` makes
  a tile's rows on demand (a generated alignment: no row held before it is asked for, EC-41).

### Alignment readers

`data/alignment-readers.ts`, an entry of its own (`@molstar/seq-core/data/alignment-readers`: a reader of a spec never
pays for them). Each reads text into plain data and reports what it cannot read, by line, never throwing (EC-40); held
by fuzz tests (mutated text read without a throw).

- **Aligned FASTA** (`readAlignedFasta`) and **Stockholm** (`readStockholm`: a row's letters joined across blocks,
  `#=GS <name> <tag> <value>` a row's fields by tag (`OS`, `DE`, `AC`; a tag given twice joined by a space, a line
  without a value said; lines naming a sequence with no row said once with the names, `seq.source.rows.annotation`,
  info, by the runtime), `#=GF`, `#=GR` read past, the first alignment of a file): rows of the first row's width,
  another width or a character that is no letter or gap said and left out; gaps `-`, `.` (`~` read as `-`). A row's
  first residue number from its label (`NAME/27-137`, EC-39), else 1. **Insert columns** (EC-38): `#=GC RF`'s `.` and
  `-`, else a column whose letters are all lowercase (A3M's lowercase is on no column). **Pairs**: `#=GC SS_cons` as
  column pairs, each bracket kind (`<>`, `()`, `[]`, `{}`) a nesting of its own and a pseudoknot an uppercase letter
  with its lowercase.
- **Newick** (`readNewick`): nodes in pre-order (parent, branch length, label, children), leaves in tree order; labels
  bare or quoted (`''` a quote), `[comments]` read past, underscores kept (a label is matched against row names);
  iterative (a deep tree costs no stack), at most `MaxTreeNodes` (1,000,000) nodes; what does not parse leaves the tree
  empty with its issue, and the alignment is kept (EC-43).
- **Leaves to rows** (`matchLeaves`): a leaf names its row by label, else by the label before its last `/`; a row is the
  first leaf's that names it; -1 for none.

### Records

`data/records.ts`, an entry of its own (`@molstar/seq-core/data/records`: a reader of a spec never pays for it):
`RecordsRuntime` (formats `tsv`, `csv`, `json`, `msgpack`, `gff3`), registered by the viewer's default spec;
`readRecords` the reading without the runtime (tests, a preset).

- **Read whole at open**, converted once into `seq` data (a pair a system over the whole system at level 1: its letters'
  length when the source holds them, else every position a column can, the target's own length standing; ranges alone
  past one level-1 tile also at the level whose one tile holds the longest system: twelve genes over a genome were
  refused as too many tiles) and answered by region by the `seq` runtime's join (`openSeq`). Why: these files are small,
  formats are converted at the edge, and one answering path is tested already. Files read by region (tabix, BGZF) wait
  for the Genomes milestone.
- **The syntax**: TSV and CSV are RFC 4180 over the UTF-8 text (`@molstar/core/data/text/delimited`: a BOM skipped, LF,
  CRLF and CR, quoted cells, empty lines skipped; TSV quoted as CSV is); the first row the header, a name twice
  malformed; a row with another count of cells read with the missing ones empty and the extra dropped
  (`seq.source.records.cells`). Cells are text, never trimmed (EC-92 changed: the RFC's rule); a number or position
  parses past the spaces around it. JSON is `parseJsonExact` over the text (`JSON.parse`, long integers exact), a plain
  value (never the tree's codec: a member `kind` would read as a node); MessagePack is `@molstar/core/data/msgpack`'s
  decoder with the tree codec's column extensions (`msgPackColumnDecoder`) and nothing else of it. Members are read own
  only (`__proto__`, `constructor` ordinary names, EC-50; a transform's maps are read own only too). A document that
  does not parse, or a MessagePack one deeper than the stack (its decoder recurses, as JSON's does over a long integer),
  is malformed, never a crash (EC-76). Text holding U+FFFD is said once (`seq.source.records.encoding`, info): UTF-8
  only.
- **GFF3**, a preset of the same reader (the format fixes its columns, base 1 and inclusive ends: a transform's `base`
  and `ends` are not read): nine tab-separated columns (`seqid` the `target`, `source`, `type`, `start`, `end`, `score`,
  `strand`, `phase`, `attributes`), headerless; blank lines, `#` lines and `##` directives are read past and everything
  after `##FASTA` is ignored; `.` is missing (a `null` cell); `key=value;…` attributes become fields by their key, their
  values percent-decoded (a malformed escape left as written), a multi-valued one as its text, `ID` the `id`; `Parent`
  stays a field, no hierarchy is assembled (rows sharing an `ID` are pieces of one item). A key written twice in a row
  keeps the last, and an attribute named as a column (`type`) leaves the column its own: each said once, `.cell` (info).
  A row with another count of cells than nine is read with the missing ones empty (`.cells`). `fields` maps as for any
  source (`{ category: 'type', label: 'Name' }`); `seqid` and `ID` are the roles, not fields under their names. Why a
  preset: NCBI serves an INSDC record's features as GFF3, read as published.
- **A row past the system's end is the row reader's** (`collectItems`, `wrap`; render, items): a source's row ending
  past its target's length becomes two rows of one item (`[s, L)` and `[0, e − L)`, one key, one occurrence each) on a
  cyclic system; a row longer than one lap is one lap (counted); a start at or past the end moves back by laps
  (`[s − L, e − L)`); on a linear system a row is clipped, and one starting at or past the end left out, both counted
  (`seq.render.item.range`, warning, once a layout). Why there, not in the runtime: without letters the runtime knows
  neither the length nor that the system is cyclic; a source that holds its own letters is clipped by the runtime
  (EC-51, `.range`) before the reader sees a row. A layer of a cyclic system whose source is not inline also wants the
  system's last position (`LayerSource.wraps`, `cyclic`): any row that runs past the end overlaps it, so its tile brings
  the origin's piece though the view is elsewhere. Cost: one more tile a layer read, whose rows enter the layer's rows
  as any tile's do; it is not gated (a coverage does not say whether a source has rows past the length), and a row
  starting past the end is in no tile (a want is clipped to the length), so that rule is for a source that serves one.
  Inline rows were wrapped by the model (EC-9).
- **A matrix** (`shape: matrix` on the source, `readMatrix`, `RecordsSource.matrix(expected?)`): an array of arrays
  (JSON, MessagePack, an inline value) found by `records`, served as a grid's values, row-major as `Float32Array`
  (`null` and any cell that is no number NaN, said once); the source serves no region (an empty coverage). Its size is
  checked against the axes' total the grid passes (`expected`, `rows × cols`): a mismatch, or rows of unequal lengths,
  is `seq.source.records.size` (error, the matrix not served; the issue names both sizes). A typed flat array (a
  MessagePack `Float32Array`, an inline one) is kept as it is when it is a `Float32Array`, its dimensions the expected
  size's (a square when none is given: a flat array that is not one is `.size`); any other flat array is copied. A flat
  array is a typed array or one of numbers and nulls. The document is parsed once at open and the source keeps the array
  the path reaches, not the text or bytes; the size is checked on each call, and every issue carries the source's
  address. More than `DefaultMaxBlockValues` (2^24) values is refused (`seq.source.too_large`). A table format is no
  matrix (`seq.source.no_data`). Why a param and not the format: a document is a document; whether it is records or a
  matrix is the spec's to say, and the grid reading it in the fourth slice's complex PAE is the one reader.
- **Records and columns**: `records` is a dotted path from the root (a member, or an index when all digits; at most 32
  segments); what it reaches is an array of records (AoS: each an object) or an object of columns (SoA: each member a
  list or a typed column, all of one length, checked before any is read); a table file is AoS. Read the same.
- **Fields**: without `fields`, each role from the member or column of its name, and every other member whose values are
  scalars a field under its name (objects and lists are not fields unless a path names one of their scalars). With
  `fields`, a role or a field from its column or path; a column a mapping reads is not a field again. The roles are the
  protocol's: `target` (the row's system, empty: the source's own, named `system` or the node's id; the own system is
  listed only when a row names no target, the source holds letters, or no row names any), `start`, `end`, `position` (a
  row `[p, p + 1)`), `strand` (`+`, `-`, `.`, `?`, `1`, `-1`, `0`; anything else 0, said once), `id` (a category),
  `value` (float32). Another field's type is `types`', else its typed column's, else a text cell's or a boolean's
  `category`, a JSON number's `float64`, one with a long integer `category` (`string` held as a category). A path that
  reaches an object or a list is `null` in that row, said once (`.cell`).
- **Positions**: `base: 1` subtracts one, an `inclusive` end adds one (the file defaults, as people, UniProt, GFF3 and
  VCF count; EC-195); an inline `value` defaults to `0` and `exclusive`, as `ranges.rows`, but an inline string `value`
  is a file's text and takes the file defaults. Converted once, at the edge; an end past int32 leaves the row out
  (`.value`). Rows sorted by start once (stable), each keeping its place in the file as `row`. **Values**: with
  `position` sparse (NaN between, from the first position named; one named twice keeps the last, said once, `.cell`),
  without one a value a row from the first position, each at its row's own index (a row left out is NaN there, never a
  shift); more positions than `maxRows` refused. With `start` and `end`, `value` is a field of the ranges only, no
  values table. **Keyed records**: an `id` with no `start`, `position`, `value` or `letters`, on an alignment's rows
  system (every record's `target`, else the source's own system, ends `/(rows)`), is a record at its place in the file
  (`[k, k + 1)`, its system as long as its records): a rows system's fields, joined by the row's key (Render, The rows
  layer, Row columns); on any other system such a file is refused as before (`.field`). Why: a table of row annotations
  names its rows, never a position, and a sequence's records without a position are a mistake to say.
- **Typed columns kept without a copy**: a column already the protocol's type for its role (`Int32Array` a start or an
  end, `Float32Array` a value, a category column an id or a category field, any typed field of its declared type), with
  `base: 0`, `ends: exclusive`, one system, every row kept and already in order, and no end clipped; otherwise one copy.
  MessagePack's decoder gives a view where the payload is aligned, else its own copy; a kept view pins its file's whole
  buffer for as long as the source is attached.
- **Issues** (`RecordsIssues`, `seq.source.records.*`; one a cause with its count and its first ten places, a line or a
  record, EC-86): what cannot be read as its format is `.malformed` (no header, a document that does not parse, a
  `records` path to neither form, SoA columns of unequal lengths, a header naming a column twice, too deep) and a matrix
  of another size than its axes' total or of unequal rows `.size`, and a field found in no record `.field` (naming the
  field and listing the columns there are, EC-6): the source unavailable, its `SourceOpenError`'s first issue. One
  severity a code (EC-87): a cell its field cannot hold, read as missing (an object or a list, a number that is none, a
  strand read as 0), and a position named twice are `.cell` (info, the row kept). A row-level misfit leaves the row out:
  a position or value not a number or an end past int32 (`.value`), a position missing (`.missing`, UniProt's
  `UNKNOWN`), an end before its start (`.order`), a row starting before the first position or past the letters' end
  (`.range`; one running past the end is clipped and counted in the same issue, EC-51), hinting the other `base` when a
  first position 0 meets `base: 1` or every row past the end would fit one lower. The opened source carries them
  (`OpenedSource.issues`), and the viewer's store model and `attachSources` report them at the source's address. Why
  left out, not refused: one bad row in ten thousand should not blank a track.
- **Bounds**, the context's `limits`: a file over `maxBytes` is refused before it is parsed, rows over `maxRows` before
  any column is built (`seq.source.too_large`, hinting a format read by region).
- **Configuration**: the runtime is a registry entry (the default viewer spec registers it; a host leaves it out); the
  transform is the spec's (Language); quoting, line ends and encoding are fixed (RFC 4180, LF/CRLF/CR, UTF-8); a path's
  32 segments, ten places an issue and `limits` (the store's settings) bound the work.
- **Performance**: 100,000 TSV rows read under 300 ms (`records-time.test.ts`, heavy lane, best of three); 10,000 in the
  quick lane.

### bigWig

`runtimes/bigwig.ts` (`@molstar/seq-core/runtimes/bigwig`, opt in: `BigWigRuntime`, `openBigWig`): a format runtime
(`bigwig`) of `values` by region and zoom level, read by range through the assets port.

- **Reading**: opening reads the header (little- or big-endian, by its magic), the zoom headers and the chromosome B+
  tree; a region reads its level's R-tree (the full data at level 1, a zoom level's records at its reduction), the
  blocks it points to in one call, inflated (`DecompressionStream`, bounded by the header's `uncompressBufSize`) and
  decoded. Why one call: core's range reader batches the pages of all the blocks, adjacent ones in one request.
- **Coverage**: a system a chromosome (its name and size), `values` on each, levels `1` and the zoom levels' reductions
  as they are (protocol, Levels). A level the file does not have, another shape, an unknown chromosome: `not-served`.
- **Answers**: level 1 per position (NaN where the file has no data); a zoom level per bin of its width from a multiple
  of it, `count` the bases with data, `mean` the sum over them by the count, as `binValues` summarizes. A record that
  does not start on the level's multiples (UCSC's start where the data starts) is shared by its overlap with each bin. A
  region past the chromosome's end is empty, not failed.
- **Assets**: `AssetReader.openRange(uri, signal)` when the host has it (`policyAssets`: core's `openRanges` under the
  policy), else the file whole through `readBytes`, bounded by `limits.maxBytes`. A range read that fails (core's
  `AssetRangeError`: a changed file, a mangled `Content-Range`) fails the region (`failed`), never wrong values.
- **Bounds** (a file is untrusted input): blocks of one region over `limits.maxBytes`, bins over `limits.maxRows` and
  blocks inflating past `maxInflatedBytes` together are `too-large`; a tree node listing more than `maxNodeItems`, a
  tree level wider than `maxLevelNodes` (its offsets de-duplicated), more than `maxIndexBytes` of nodes for one open or
  region, a tree deeper than 16 and a node past its size are `malformed`. Blocks are inflated one after another into
  what they hold, never a buffer of the header's `uncompressBufSize` each. Decoded blocks: the last 16 kept for a pan
  back; pages are core's.
- **Configuration**: `bigWigRuntime(over)` (`BigWigRuntime` is `bigWigRuntime()`), `BigWigLimits`,
  `DefaultBigWigLimits`:

  | Item               | Default | Why the default; the alternatives                                                  |
  | ------------------ | ------- | ---------------------------------------------------------------------------------- |
  | `maxNodeItems`     | 4,096   | UCSC writes 256 items a node; 4,096 × 32 bytes is a node of 128 kB at most         |
  | `maxLevelNodes`    | 1,024   | a region of one tile touches a few nodes a level; a crafted level is refused       |
  | `maxIndexBytes`    | 8 MiB   | the nodes one open or region reads: a real file's region reads kilobytes           |
  | `maxInflatedBytes` | 64 MiB  | a region's blocks inflated together: the store's byte bound, so one answer fits it |

- **Tests**: the shared source suite (`data/_test/source-suite.ts`) through core's manager by range and through whole
  bytes; files from a test-only writer on core's `PCG` (`runtimes/_test/bigwig-writer.ts`: every section type, both zoom
  levels, edges, a gap, a chromosome without data, big-endian, uncompressed); its synthetic twin is
  `delayedRuntime(BigWigRuntime)` on a fake clock.
- **Performance**: a region at the zoom level that fits, from a local file, decoded under 50 ms (heavy, `itWithin`).
  Size: its own row, under 30 kB, in no bundle that does not list it.

### Intervals

`data/intervals.ts` (internal: not in the `data` entry): intervals found by a region, shared by the GFF and VCF runtimes
and the tooltips' tables. `intervalIndex`: the short intervals by start with the longest of them, the long ones (past 64
times the median, at least 4,096) apart, so one chromosome-long feature never makes every read scan from the sequence's
start; `eachMeeting` calls back on each interval meeting a region; `meetingInto` writes the first of them into a buffer
and returns how many meet (no closure, no allocation: a hover's lookup, O(log n + k)), its search through a directory of
every 64th start first (`blocks`: a small array a search keeps in cache, then one block of starts). A zero-length
interval meets the position it is at. Bound (heavy): a hover's path of lookups grows as the log of the table: each
tenfold step of 10⁴ to 10⁷ ranges within 2×, the whole within 3.5× (measured 1.15-1.41× a step, 2.0-2.2× across, under
load; a linear lookup is 10× a step); random lookups over the large table read more, the memory's, not the search's.

### Genome runtimes' internals

`runtimes/internal/` (not published: `"./runtimes/internal/*": null`): what the BED, GFF and VCF runtimes share, over
`@molstar/io`'s BGZF and tabix (io's `_spec/bgzf.md`; the allowlist names `common/bgzf` and `common/tabix` for these
runtimes only).

- **Bytes to text** (`text.ts`, `textBytes`): plain, gzip or BGZF told by the magic, never the extension (io's BGZF
  reader loaded only on a gzip file's magic, so a plain file's read never loads it); bounded by `maxBytes` before and
  after inflating (BGZF's ISIZEs summed, gzip's declared size, both before the buffer is allocated). Gzip is one member
  through the platform's decoder (a damaged file `malformed`, not logged), core's `ungzip` where it has none; several
  plain members are `malformed` (bgzip the file). `decodeText`: UTF-8, and whether U+FFFD is in it (said once a file). A
  result, never a throw for a file's content.
- **Lines read whole** (`lines.ts`, `wholeLines`): lines as byte spans (`\n`, a `\r` before it dropped, blank lines left
  out) with 1-based numbers; the header lines at the top (`meta`, the first `skip`) apart. Counted before the spans are
  allocated: a line over `maxLineBytes` is `malformed`, more than `maxLines` (`limits.maxRows`) `too-large`.
- **Lines by region** (`openIndexedLines(uri, indexUri, ctx)`): the file by range (`openRange`; a host without it reads
  it whole within `limits.maxBytes`), the index through `readBytes`, the EOF block checked once (`eof`: false, the
  runtime says the file may be cut short and reads it). `region(name, start, end)` gives io's lines with their extents,
  or a failure kind: io's `malformed` and `too-large`, a range read's `failed`; an abort rejects with an `AbortError`.
  `cost` is io's `regionBytes` (a tile's read cost, nothing read). Opening fails with `SourceOpenError`:
  `seq.source.unreadable` (a file or index not read), `seq.source.malformed` (an index that is not one),
  `seq.source.too_large` (past a bound). Why one line source: a format has one line parser for both reads, so "a region
  read equals the whole read clipped" is a property of the lines.
- **Lines read whole** live in `whole-lines.ts` (re-exported by `lines.ts`), so a runtime reading files whole loads none
  of io's region readers; `MaxLineBytes` is io's `DefaultTabixLimits.maxLineBytes` (16 MiB) written again for that.
- **The first data line** (`IndexedLines.head`): from the least chunk start the index lists, block by block (a block's
  end by its `BSIZE`) to its newline, within `maxLineBytes`; what a format whose columns are told by its first line
  (BED's `N`) reads at open.
- **Shared codes** (`issues.ts`): `seq.source.bgzf.eof` (warning: a BGZF file without its EOF block, read as it is).
- **Levels** (`levels.ts`; `indexedLevels` in `lines.ts`): a source by region lists level 1 and each of `16, 256, 4096`
  up to the runtime's `maxLevel` whose **every tile** (`level × tileBins` positions from 0) on every indexed sequence
  costs at most `maxRegionBytes` by the index (`regionBytes`, nothing read); a sequence to its length when the file says
  one, else to the end of its last 4 Mb tile with a cost. Levels are checked finest first, each tile by tile (the first
  tile past the bound ends it), and the first level that does not fit ends the list: its coarser ones are not checked (a
  GTF of thousands of scaffolds pays for one failing level). io's cost is conservative (64 KiB for a chunk's last
  block), so a finer tile can cost more than a coarser one holding it: a coarser level that would fit after a failing
  one is not listed. Above level 1 a ranges request is a `density` (`densityOf`): each item (by `id`, else `row`; pieces
  by their item's extent, else their hull) counted once in every bin its extent touches inside the tile, from the tile's
  own records; a request with `items` is the tile's list. A tile's `readCost` is its `regionBytes`. Why from bytes, per
  source: one runtime reads sparse and dense files, and a tile's bytes are known exactly before a read, its rows are not
  (EC-171: counts exact or absent, never estimated).
- **Shared helpers**: `causes.ts` (`Causes`: one issue a cause with its count and first ten places, EC-86; each format's
  `BedCauses`, `GffCauses`, `VcfCauses` over its own codes), `answers.ts` (`failure` by kind, `refuse` at open,
  `wholeSource` over what a whole read holds), the data folder's intervals (Intervals, below), `items.ts` (items of
  pieces held by sequence: `systemItems`, `rowsIn` with span rows, `rangesOf`, `fieldInfos`; the GFF and GenBank
  runtimes'). Why shared: one rule for issues and answers across the formats.
- **The first data line** reads past `track` and `browser` lines too, not only the index's meta lines: a file whose
  index's first chunk starts on one is told its columns by its first data line.
- **Tests**: on files from the shared test-only writer (`@molstar/test-harness/genome/bgzf-writer`: BGZF blocks, TBI and
  CSI as htslib builds them, BED and VCF generated from a seed), the one io's tests use.
