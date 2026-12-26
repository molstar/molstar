# @molstar/seq-core: the store, seq io, structures

Part of the specification indexed in [README.md](README.md).

This file continues "Data", which begins in [data.md](data.md).

### Store

- **Keys**: `<source>|<system>|<level>|<tile>` and `<source>#<key>`; a part holding `|`, `#` or `\` escapes it (a system
  part `:` too), so no two keys of other parts are equal. A 2D tile adds `|<y system>|<y tile>`; a sided system part is
  `a:chr1`; an items tile's level part `i<level>`.
- **2D wants** (`Want.y`): x tiles × y tiles of `gridTileBins` (256) a side, each clipped to its system; a symmetric
  grid's tile below the diagonal folded to the served one (`foldTile`; `tilesOf` says which are mirrors);
  `maxTilesPerWant` bounds the product. A 1D tile asks no grid, an items tile only `ItemShapes`.
- **A layer's wants together** (`Want.layer`): their tiles at most `maxTilesPerLayer` (1,024) and their read cost
  (`readCost`) at most `maxBytesPerLayer` (16 MiB), its view's wants alone counted (a margin ring is asked with them,
  never counted: the view decides); past either none is asked (`seq.store.too_many_tiles`), and `layerLoad(wants)` tells
  a layer before it wants: a region layer (pairs' bins, a grid, a matrix) reads the first coarser listed level that fits
  (`fittedLevel`, asked again only when its view's tiles change), and past the coarsest its band says "zoom in" (Decided
  16).
- **An answer's bytes**: past `maxTileBytes` (16 MB, a quarter of the cache) a `too-large` failure, never kept. A tile
  is `tileBins` bins (1,024) at the level's width; a want is clipped to the system's length when known and snaps to
  whole tiles; an unlisted level falls back to the coarsest listed no wider (EC-170). A want over `maxTilesPerWant`
  tiles is `seq.store.too_many_tiles` and not asked, and `keysOf` lists none of its tiles (a reader reads it as pending,
  never as empty; its list is the store's own, read-only): work is bounded before it starts, a key a tile included. A
  tile is asked for every shape its system serves: the key has no shapes.
- **Sources** are checked on `attach`: a malformed coverage is an issue and the source unavailable. `detach` cancels its
  requests, drops its entries, releases its holds and clears its reports. `named()` lists the attached sources by
  address, as attached: what `findNames` asks (a locus box's fallback to a name).
- **Entries** are `pending`, `loaded`, `empty` (no rows, no nodes), `failed` (kind and issue) or `evicted` (wanted,
  dropped for the bound), values of a `KeyedState`, so only what reads an entry is told. Each change has a new version
  from one counter; the store's `version` moves with any; an unchanged entry keeps its object. Pending is never empty
  (EC-169).
- **Want sets**: each consumer has one (`wanter()`: `want`, `whenSettled`, `dispose`; the live view's is `want`), the
  whole set it needs now. They merge by best priority, so an export requests and waits without touching the view's wants
  (EC-125). Tiles are deduped, ordered by best priority (view, margin, prefetch) then first want (EC-172), at most
  `maxInFlight` (6) in flight.
- **In memory**: a tile whose source answers at once (`read.now`) is in when `want` returns, never pending; `answersNow`
  moves with each, so who asked for what it lays out lays it out again in the same frame. A turn takes `nowMs` (8 ms) of
  them, by rank, at least one, however often it asks (a frame asks for each layout it makes, its navigators and lenses
  too); the rest follow in turns of as much each, `maxBytes` kept throughout. They take no slot of `maxInFlight` and
  wait for none. Why: the tiles are computed here, and a wide view's would hold the page. `isAtHand(want)`: its source
  is in memory or its tiles are here, so nothing need wait to ask for it. `bring(wants)` takes in what is in memory with
  nobody holding it, at once, before what waits for a turn (true only when some was kept): a card's letter in a view too
  far out to draw one.
- **Leaving the set**: a request in flight is cancelled after `graceMs` (a jitter back keeps it), or at once, oldest
  stale first, when view work waits for a slot (EC-173); a tile not yet asked for or evicted is dropped; an answered one
  stays in the cache; one in backoff or cooldown keeps its timer and its attempts, so going away and back neither resets
  them nor asks a failing source at once.
- **Failures** (EC-174): `failed` is retried `attempts` times with backoff, the entry as it was, then `failed` with a
  cooldown; `malformed` (also a result that is no promise, or an answer that throws when read) goes to the cooldown at
  once; after it a wanted tile is asked again, the entry failed meanwhile (no flicker). `not-served` and `too-large` are
  never retried. Nothing stays in flight after an answer of any kind.
- **Reports**: each cause once per source, at most `maxIssues`, then `seq.store.limit_exceeded`.
- **Arrivals never touch the spec** (EC-175): what the store loads, evicts or holds changes entries and versions, never
  the spec, its revision or the history; data enters the spec only by a patch written on purpose (an inline copy, a
  ref). Why: undo, saving and sharing are the spec's alone, and a document must read the same whatever was streamed.
- **Eviction**: the loaded bytes are bounded (`maxBytes`, 64 MB); least recently used first among what is not wanted;
  still over, the wanted prefetch then margin tiles become `evicted` and are not asked again until they leave the set
  and come back, so a planner that wants again on every change does not loop. Never the view, never a request on its
  way. Still over: `overBudget`, reported once each time (`seq.store.over_budget`); a coarser level is the planner's.
- **Settle**: no wanted entry pending (a failed one waiting to be asked again is settled) and no source's summaries
  building (`summariesBuilding`: a pyramid's build goes on after the read that started it is let go), kept on every
  transition and again when a build ends; `whenSettled(timeout?)` resolves `false` on a timeout. Why: what a build makes
  is drawn after, and an export must not stop before it (EC-125).
- **A set's own `settled`** (`Wanter.settled`, a state): none of its tiles pending, no source it wants of building. Made
  when first read. Why: a second view over one store (a lens) must not wait for what another asked for.
- **Ambient sets** (`wanter({ ambient: true })`): what only they want is left out of the store's `settled`; a tile
  another set wants too counts as ever. Why: a lens follows a pointer, and its reads would hold the view it stands over,
  its legends and its rest unsettled at every move.
- **Nodes** are held, not cached: by each data entry that carried them, by their source's coverage while attached, and
  by `hold`; with no holder they go quietly. A re-answer takes in its nodes before releasing the old ones. The same key
  with other content keeps the held node (`seq.store.node_conflict`). `nodes` lists the entries held now and
  `nodeVersion` moves only when one comes or goes: the overlay's version.
- **Shared per holder**: what consumers share on one store (a source, a nested source, a node, an overlay source) is
  held per holder and goes only when the last lets go; each is tested with two consumers interleaved, one ending while
  the other reads. Why: the viewer and an export share a store, and one consumer's end must not take what the other
  still shows.
- **Reattach** (`reattach(address, opened)`: a new reading of an attached source, a host's edit): nodes of a key it
  still brings keep their identity (`<source>#<key>`, so their addresses and systems) and take its content, a new
  version; a key it no longer brings goes at once, whoever holds it (the reading says it is gone: as when a patch
  removes a node; its holders' releases then count down to nothing); every tile of it and of its channels is dropped and
  the wanted ones asked again; its reports cleared; the old reading disposed. A key the old reading's tiles brought
  keeps its identity while held: served again by a tile it takes the new content (no conflict), and it goes when the
  tile that brought it is read again without it (`store-sources.ts`). A malformed coverage is an issue and the old
  reading stays. Why: EC-176's "a conflict keeps the held node" is right for two answers of one reading, wrong for a new
  reading.
- **A failed opening** (`markUnopened(address)`, `unopened(address)`; `StoreReader.unopened`): the opener (the viewer's
  store model, an export's opening) says a source's opening failed, its issue its own; until a source attaches under the
  address (or it is let go) its tiles read as failed, not pending (`readTiles`), and a layout records it with its
  coverage (`coverageRead`), so a section is laid out again when the source opens or fails. Why: a source never opened
  has no coverage, and without the store's word a reader cannot tell it from one still opening: its hatch would wait
  forever.
- **Channels** (`channels.ts`, internal to the package: not in the `data` entry, read by the resolver and the context
  through `data/channels`): a values node's `field` is read under its own address, `channelAddress(source, field)` (the
  source's and the field's joined by a control character no address holds), made when a tile of it is first read, from
  the source as attached (`fieldChannel`: each read asks the field, no nodes, its own summaries), and gone with its
  source; reading its coverage or its keys makes nothing (the source's own); its failures are reported at the source's
  address. Why its own address: tiles, summaries and entries are the field's, and every reader of a layer's source
  (render, describe, the query model) reads it unchanged.
- Time is a `StoreClock` (real timers by default): tests drive a fake one and never wait.

## Seq io

`src/io/` (`@molstar/seq-core/io/structure`, `@molstar/core` only): a structure's host-neutral description and the one
converter from it to the nodes molecules are read as (Language, Molecules and complexes), shared by every adapter of a
structure (a file's runtime, a host holding its model). Neither imports `@molstar/model` or `@molstar/io`. Its public
names: `StructureDescription` and its table types, `structureNodes` (with `StructureNodes`, its options and
`StructureLimits`, `DefaultStructureLimits`) and `StructureIssues`.

- **`StructureDescription`**: tables of columns named in mmCIF's words, rows referencing other tables' rows by index:
  `entities` (`id`, `type`, the polymer's type, `name`, canonical letters), `components` (a row a position of an entity,
  several at one its alternatives, the first giving the letter), `identifiers`, `chains` (the units: `label_asym_id`,
  `auth_asym_id`, entity, `operator`), `residues` (a chain's positions with `auth_seq_id`, `ins_code`, `observed`),
  `links`, `entityLinks` (a molecule's own: a glycan's bonds), `compounds` (`parents`), a molecule's heavy `atoms`,
  named per-residue `values`. Why columns and indices: a host fills them from its own model without a CIF frame, and a
  description is format-neutral.
- **`structureNodes(description, { source, water?, complex?, limits? })`**: a sequence per polymer entity (letters
  given, else each position's first component's standard letter, else its one parent's, else `X` or `N`, said once:
  `seq.io.structure.letters`; `modified` the positions whose component is not their letter's standard one and every row
  of a position with alternatives), a molecule per other entity (`class` `branched`, `water`, else `ion` when its one
  component is one atom by its compound's `formula` (without one, one atom described), else `ligand`), the `compounds`,
  and a complex of units (`of` the entity's node, `chain`, `auth_chain`, `operator`, `observed` runs when a position was
  not, an `auth` numbering from `auth_seq_id` and `ins_code`) with a `links` child; a molecule's `entityLinks` its own
  `links` child (a polymer's left out: a sequence takes none); water only when asked. It also gives the units' systems
  (their ids and lengths) and `values(field)`, a named value over each kept unit's positions from that unit's own
  residue rows: what a source serves for a `values` node's `field`. Why on the result: the values follow the units the
  reading kept, by the same keys.
- **Checked and bounded** (`structure-read.ts`; a host is code Seq\* does not own): every table and every cell is read
  as its type before anything is sized by it; what does not read is said at the source's address and left out, never
  thrown. A table missing, of another type or with a column of another length is left out (`seq.io.structure.columns`);
  a row with a cell of another type, naming no row of another table, a position past its unit, or a position listed
  twice in a unit (no row wins by order) is left out (`seq.io.structure.rows`); rows, an entity's positions and units
  past their limits are left out (`seq.io.structure.bounds`); hydrogens are left out (`seq.io.structure.hydrogen`,
  EC-64). A seeded fuzz holds it.
- **Keys from identifiers, never indices or row order**: an entity by its `id`, the compounds `compounds`, the complex
  `complex` (`options.complex`); a unit's id its chain and its operator joined by `-` (`A-1_555`; the chain alone
  without one). A chain holding `-` or a character no id takes, an operator holding one, or a key given twice (an
  entity, a unit, a compound) is refused, every row of it (`seq.io.structure.id`): never made into another id, never the
  first row kept, so no two descriptions' rows can meet under one key. Entities, compounds and units are in their ids'
  natural order, links by their ends, identifiers by namespace and value, atoms by residue and name; only a position's
  alternatives keep their rows' order (it is data). Why: every adapter of one structure gives equal nodes, so a
  selection, a bookmark or a ref made with the file holds with the host; and a removed chain, or rows in another order,
  change nothing else (a seeded property over every table).

| Item               | Default    | Why the default; the alternatives                                                   |
| ------------------ | ---------- | ----------------------------------------------------------------------------------- |
| `limits.maxLength` | 1,000,000  | positions of one entity: titin's 35,000 with room; a description is untrusted input |
| `limits.maxUnits`  | 10,000     | units of the complex: a large assembly's chains under its operators                 |
| `limits.maxRows`   | 10,000,000 | rows of one table: a ribosome's residues under its operators with room              |
| `water`            | `false`    | waters say nothing on an axis; `true`                                               |
| `complex`          | `complex`  | the complex's id and key; any id                                                    |

## Structures

`src/structure/` (`@molstar/seq-core/structure`): the translation between Seq\*'s Locations and a structure's units, for
a host wiring a structure viewer beside a sequence view. A library, not a port: nothing registers, nothing is composed,
no structure viewer's types (the vocabulary is the host's adapter's, which alone knows both sides). Plain data in and
out; pure over a model (`StructureModel`: the static model, or it with the overlay a source's complexes are in; a path
between two of the model's systems is the model's, so an overlay that holds no node reads as the model alone);
Node-tested. Its public names: `structureFacts`, `toUnits`, `fromUnits`, `unitRows`, `colorRuns`, `DefaultSyncLimits`
and `StructureSyncIssues`, with their types. Why a library: the viewer's events are the surface every host already uses;
a port would duplicate them for one consumer, and a headless host (a server coloring a structure) needs the translation
alone.

- **A target** (`StructureTarget`) is a Location whose parts are on units, or on a molecule unit's atoms: structured
  clone carries it across `postMessage`. A binding (`StructureBinding`: `{ complex, via? }`) names a complex and the
  maps its paths take; absent, every complex with no `via`.
- **Facts** (`structureFacts(model, complex)`): per unit its address, id, `chain`, `auth_chain`, `operator`, label, its
  molecule and start on it, length, class and kind (`polymer`, `branched`, `other`), observed runs (sorted, within it;
  every position when it names none), copy group (EC-65), its `auth` numbering both ways (`label(position)`,
  `position(label)`: the unit's own, else its molecule's shifted onto it, EC-8), and its residue rows (`authSeqId`,
  `insCode` split from the label, `labeled`, `observed`, a row a position). Why: an adapter joins them against its own
  residue list once and per message looks up, never walks the model. A description read by `structureNodes` gives back
  its chains' ids and residues as described (tested on the zinc finger and every mmCIF fixture).
- **Pending** (EC-169): a described map it could take (a map onto a unit a source describes, Overlay, Described ends: an
  end among the Location's systems, or its unit inside a bound complex) that waits for its description is said in
  `UnitsResult.pending` and `FromUnitsResult.pending` (their addresses): the target is what is held so far, never the
  whole, and a consumer holds it until it resolves. Why: an empty target while the description travels is not "nothing
  there".
- **To units** (`toUnits(model, loc, complexes?, options?)`): each part (a rect's sides as parts; an atoms part
  collapsed onto its residues) carried onto each bound unit along the model's paths with the binding's `via`; a
  molecule's part reaches every unit of it (EC-48). Through the molecule: a part is carried onto a unit's molecule once
  and steps down to each unit (its start subtracted, clipped to it), so an assembly of `maxUnits` copies searches once a
  part, not once a copy (a search from a sequence reads every unit's step); linear in the parts and the units reached,
  each part read once and a unit no part reaches making nothing. The copy rule as the search keeps it (EC-25): a part on
  a unit of the molecule, or a path climbing out of one onto it, never steps down to another; a unit with maps of its
  own (a step that is no unit step, the spec's or the overlay's: `Overlay.edgesFrom`) is searched on its own (its map
  may be the shorter path). A path ambiguous or past its bound is said once (`seq.resolve.path.*`); one that is none is
  not (most systems reach no structure). Then: unobserved positions cut (`cut` says them; nothing to light, EC-118); a
  molecule unit whole (`ligand: whole`, the default) or, with `ligand: atoms`, its atoms (an atoms part its own atoms, a
  residue its atoms); the size gate.
- **The size gate** (EC-167): past `maxRuns` runs or `maxLength` positions after the cut, whole units (`over: units`:
  each unit lit, an observed position or atom reached, its observed runs: a unit reached only where nothing was modeled
  is never sent) or nothing (`skip`); counting stops once over, said as `seq.structure.gated` and in `gated`. Monotone:
  a bound raised never gates what a lower one passed, and a gated target holds the exact one. `limits: null` gates
  nothing (rows and colors are written once). Why here: a 4,000-unit assembly's selection must not become 4,000 × n runs
  a frame, whatever the host.
- **From units** (`fromUnits(model, target, complexes?, { atoms? })`): a part on a bound unit kept (clipped to it); on a
  unit's atoms collapsed onto its residues unless `atoms` (a section shows the atoms form); on a molecule spread over
  every bound unit of it; the rest counted (`unplaced`, `seq.structure.unplaced` once). Round trips (property tests):
  `fromUnits(toUnits(loc))` is the Location's observed part on the units, as the model's own projection gives it; and
  `toUnits(fromUnits(t))` is `t`'s observed part.
- **Rows** (`unitRows(model, store, annotation, complexes?, { want?, ligand? })`): a ranges or pairs annotation's items
  (a range's rows, a pair's two ends) as targets on units with their fields, items reaching no unit left out. Inline
  rows at once; a source's from the tiles the store holds at its finest level over the whole system, read as the layers
  read them (`readTiles`, Render, Data): a tile not held, failed or past the store's bound on a want's tiles `pending`
  (`tooMany` says the bound), never read as empty (EC-169); `want` asks for them (the library holds no consumer).
  Another kind is `seq.structure.rows`.
- **Colors** (`colorRuns(model, store, layer, complexes, { colors, tokens?, want?, ligand? })`): a letters, values or
  ranges layer's color channel as its track compiles it (`colors`: `Renderer.layerColors()`, Render, Layer colors: the
  renderer's schemes, measures, scales, held domains and the reader's substitution, the type's default and a colourless
  layer's categorical place), with the light and the dark tokens (the built-in ones unless given; `color`, `dark`: a
  scheme's dark variant); evaluated per position (letters, values) or per item (ranges), grouped by color, carried onto
  units ungated, runs in the order of each color's first position. Unobserved positions cut, uncolored ones (a missing
  value, a letter not held) in no run, data not held `pending` as rows' are. Another layer is `seq.structure.layer`. A
  snapshot: a host rebuilds on the layer's changes for live colors. Why the view's compile: a structure colored by a
  track agrees with the track.
- **Performance**: a 2OCJ hover onto its four units is a few µs once the paths are kept, and a selection on 32,768
  copies tens of milliseconds (quick, bounded in the heavy lane); a hover on a `maxUnits` assembly is one search a part
  and molecule and a unit step each (heavy). A unit's observed runs are made once a unit; its other facts when asked.
  Allocation (the opt-in tier, `units.quick.ts`): the target is a new Location a hover (a host keeps it), so not zero; a
  lit unit inside its observed runs is placed without a cut (no intersect or subtract made), a path's image read into a
  scratch, the default bindings kept a reads: about 9 kB a 2OCJ hover on four units, 1.7 kB a lit unit, bounded.

| Item               | Default                                 | Why the default; the alternatives                                         |
| ------------------ | --------------------------------------- | ------------------------------------------------------------------------- |
| `complexes`        | every complex, no `via`                 | the spec names no host's binding; `{ complex, via? }[]`                   |
| `limits` (hover)   | 2,000 runs, 20,000 positions, `units`   | the precedent's bounds, a frame's worth; any; `skip`                      |
| `limits`           | 20,000 runs, 200,000 positions, `units` | a selection, sent once (`DefaultSyncLimits.select`); `null` gates nothing |
| `ligand`           | `whole`                                 | a ligand's position is its residue; `atoms`                               |
| a map's `priority` | 0 (Maps)                                | equal maps of one pair stay ambiguous until ranked; any integer           |
| a binding's `via`  | none                                    | a per-use choice, read as a section's (Paths, Via); a map or a list       |
| unobserved         | never sent (fixed)                      | nothing to light                                                          |
| the vocabulary     | Locations on units (fixed)              | a structure viewer's types are the host's adapter's                       |

### Issues

`seq.structure.*` (`StructureSyncIssues`): `complex` (a binding naming no complex), `gated`, `unplaced`, `rows`,
`layer`.
