# @molstar/seq-core: resolve, overlay, the resolved view

Part of the specification indexed in [README.md](README.md).

## Resolve

`src/resolve/` (`@molstar/seq-core/resolve`): the static model, tier 1: pure, over a checked spec, nothing from the
store (one exception: a source's opened complexes, read by the opened model, Overlay).
`resolveSpec(spec, { runtimes, config })`, or `createResolver` to keep entries and paths between specs. `model.ts`
builds and holds the model; `model-entries.ts` makes each node's entry (a source's binding, a sequence's and an
alignment's systems, a held pairs or grid node, an annotation), importing the model's types alone.

### Configuration

`ResolveConfig`, each choice with its recommended default (`DefaultResolveConfig`):

| Item                | Default     | Why the default; the alternatives                                                                                                                                     |
| ------------------- | ----------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `maxPathSteps`      | 4           | counted steps a path may take (EC-22): bounded search                                                                                                                 |
| `maxPathCandidates` | 16          | candidate paths kept (EC-22): bounded search                                                                                                                          |
| `encoding`          | `cheapest`  | each map in its cheapest form; `runs` or `expanded` hold every bounded map so, for tests and comparisons                                                              |
| `openQueryLength`   | int32's max | what the query forms read on a system of unknown length, so labels resolve before its source opens; layout never reads it (an axis of unknown length is pending)      |
| `maxNestedDepth`    | 4           | the levels of nested sources the overlay requests (EC-179): a spec's sources are untrusted                                                                            |
| `maxUnits`          | 65,536      | the units a complex holds (a large capsid's assembly); a complex past it is refused whole (`seq.resolve.complex.units`), a source's or a spec's; larger at its memory |
| `maxAssemblyBlocks` | 4,096       | the blocks a section of assemblies derives after `include` (GRCh38 with its alternates and decoys); past it `seq.view.section.blocks`; complexes keep `maxUnits`      |

### Systems, sources, annotations

- **Systems**: each `sequence`, with its alphabet, cyclic flag, its numberings' ids (the built-ins `index`, `ordinal`,
  then its declared ones), its `name` (the record its source knows it by: the param, else its id), and its length when
  its letters are inline; else the length is unknown, pending until the source is opened, never a guess. Why: nothing in
  tier 1 waits, and nothing lays out on a made-up length. A molecule's residues and atoms and a complex's units are
  systems too (Molecules and units); a data reference to a system (`target`, `a`, `b`, `x`, `y`, a map's `from` and
  `to`) takes any of a sequence, a molecule and a unit; `pairs.a`/`b`, `ranges.target` and `map.to` an alignment's
  columns too (its address). An alignment's systems are made before the maps, pairs and ranges, which read them. An
  alignment's columns system is named by its alignment, `<id>/columns` (a ranges source on an alignment reads its
  records on that name). `columns` is their alias, kept for old sources: an alignment's own file and a records source
  written before this name say `columns`, and every place a source is matched to a system serves the alias last
  (`sourceNameOf`, `coverageSystemOf`, `data/system-names.ts`: the store, the `seq` reader, summaries, numberings,
  values; `SystemEntry.aliases`, `isSystemInfo` for the lengths). Why: a source's records shared by several alignments
  (one Stockholm file of many families) say whose columns they are.
- **Numberings**: each `numbering` child of a sequence or a unit (`numberings`, by its address;
  `numberingOf(system, id)`): inline labels, an `offset` (`sequentialNumbering`, so labels snap with no scan) and
  `segments` (`maps-numbering.ts`, arithmetic a run, scanned by the forms) a numbering at once (over the open length
  while the system's is unknown, the length in the entry's key), which the system's query form answers (`numbering(id)`,
  `numberingIds`); a source's holds its source, its field and an access plan on the sequence's name, its labels tier 2's
  (Render, Numberings from a source). Why not in tier 1: nothing there waits for a source.
- **A length from coverage**: once a source is open, the length its coverage gives a system (by name or alias, an
  alignment's columns and rows too) is passed to the next resolve (`sourceLengths(model, coverage)`,
  `ResolveOptions.lengths`, `Resolver.resolve(spec, lengths)`), and the system resolves as one with inline letters of
  that length: its rows wrap the origin, its codon maps and grids are read, its sections and blocks get their pieces.
  `Lengths` is opaque: each length is kept by its system and its source node's hash, so a model whose source changed (an
  edited `uri`) never reads the old file's length; the system is pending until the new source opens. The lengths are
  part of the model's hash and of every entry's key over the system. Why again through resolve: what reads a length is
  the model's, so a cyclic `seq` file works as inline letters do. A sequence whose opened source names systems but none
  after it (its `name`, else its id, nor an alias) is kept by `sourceLengths` as unnamed, and the next resolve says
  `seq.resolve.system.unnamed` at it (an error, its path the `name` param, else `source`): its length stays unknown and
  nothing over it lays out. Why its own code: a spec fault with its own fix (name the sequence), never a wait, where
  `length.unknown` is transient while a source opens.
- **Opening a model** (`openModel(spec, store, options)`, `render/export.ts`): the one implementation of the two phases.
  It resolves (or takes the caller's first resolve), opens the sources that hold systems (`scope: 'view'`: the view's
  only), resolves again with their lengths, then opens the rest, and gives the settled model, its view and every issue
  (the model's, the view's, the openings'). `renderSvg` and the tests use it; the viewer composes the same pieces
  reactively (its store opens on each model change, `sourceLengths` on each store change). Why one helper: four
  hand-written copies had drifted (a source opened twice, a late model swapped in mid-render).
- **Sources**: each `source` node bound to a `SourceEntry` made from its params (`SourceParams`, the description's: one
  definition) and to the first runtime of the caller's registry whose `formats` holds its `format`. No format is
  `seq.resolve.source.format`, no runtime `seq.resolve.source.runtime`; either way the source is unavailable.
- **Access plans**: inline letters, rows and values are a `seq` source of one tile over the whole system (the `seq`
  runtime, whatever the registry), named by the system's address; a node with a `source` reads it by region, its system
  by the system's `name`.
- **Pairs and grids** are held whole (`resolve/held.ts`): a `pairs` node's ends and a `grid` node's values read once
  into typed arrays on the entry (`pairs`, `grid`), on two systems (`target` and `ySystem`), with no access plan: they
  are inline, read whole, and their reductions are their layers'. A grid whose values are not `|x| × |y|`, or more than
  `DefaultMaxBlockValues` (the bound the store checks a block), is dropped with `seq.resolve.grid.size` saying the count
  it expected. **By source** (`model-region.ts`): a `pairs` or `grid` node with a `source` is read by region through the
  store on its first system (`pairs.a`, `grid.x`), by that system's name (`AccessPlan` of shape `pairs` or `grid`), its
  second system the entry's `ySystem`, its `field` a channel of the source (`pairs.field` a summed column, `grid.field`
  a normalization). **Matrices** (`matrix`): on their `target`, their states a system of their own (`statesSystemOf`:
  `<matrix>/(states)`, a position a state, as an alignment's rows), its length the inline `states`' count, else, once
  its source is open, the count its coverage lists for the target (`ShapeInfo.states`, through `sourceLengths` as a
  length); inline cells are an items table of one item a position. **Links** (a `pairs` child, Language, Molecules and
  complexes) are held so too: a molecule's on its residues (`target` and `ySystem` the molecule); a complex's with each
  end on its row's unit (`PairsData.aUnit`, `bUnit`: indices into the entry's `units`, the complex's units in order; a
  row naming no unit of it is left out), so a query reads each end on its own unit and an end on one copy never lights
  another.
- **Wrapped rows**: a row that wraps a cyclic origin is two rows of one item, in the items and the table (EC-9). On a
  sequence of unknown length it is left out with `seq.resolve.length.unknown` until the length is known.
- **The query forms' model**: `system`, `annotation` (ranges; inline items at once, a source's pending over what is
  asked); the molecule forms' reads (`components`, `compoundClass`, `annotationsOn`, `units`, `molecule`, `atoms`:
  `resolve/molecule-query.ts`, one implementation for the model and the overlay); `node` answers none (no overlay in
  tier 1), and the form reports `seq.query.node.missing`.
- **Caching**: an entry is keyed by its address and the hashes of the nodes it reads (a map: itself and its two
  sequences); an equal spec gives the same model, its paths and resolved views with it.

### Molecules and units

`resolve/molecules.ts` (the entries), `StaticModel.molecular` (`molecules`, `complexes`, `units`, `atoms`, `modified`).
Seq\* holds pointers and labels: codes and identifiers are strings.

- **A molecule** is two systems: `<molecule>` (its residues, a code each; `kind: 'molecule'`, no alphabet) and, with
  atoms, `<molecule>/(atoms)` (`atomsSystemOf`; `kind: 'atoms'`). Its class is `ligand` when it names none.
- **A unit** is a system (`kind: 'unit'`) on its molecule's positions over its range, counted from 0: its position i is
  the molecule's `start + i` (`SystemEntry.parent`), its length its range's (its molecule's when it names none, unknown
  while that is), its letters its sequence's over the range: inline, sliced; a source's, read on the sequence's
  positions through the unit's step (the layer's data system is then the sequence), pending while unread (EC-169), and a
  component form reading standard components waits for them. A unit of a molecule with atoms has its own
  `<unit>/(atoms)`: the molecule's atoms of its residues. Why from 0: every system counts from 0, and the step up adds
  the start (decided by the author).
- **Steps**: a unit's `up` to its molecule and `down` from it (`unitEdges`), free in the search and under the copy rule
  (Paths); a carried search is checked against the units it read as against the maps.
- **Copies are derived** (EC-65): units of one complex with equal `of` and range share a copy group
  (`ComplexEntry.copies`, by key, each group's units in the complex's order), never declared; the same groups for any
  order of the units.
- **The atoms group map** (`AtomsEntry.offsets`: residue `r` owns atoms `[offsets[r], offsets[r + 1])`): many-to-one, so
  never a path step (a path is one linear map at one scale). It applies at a path's ends only: a part on atoms is
  collapsed onto the residues it touches before projection (`collapseAtoms`, as nucleotides onto residues), and an image
  on a molecule's residues is expanded onto their atoms after it when the target is an atoms system (`expandAtoms`).
  Focus projects through it (one jump); a follow does not (no path enters an atoms system: a follow needs a fixed scale,
  EC-113).
- **The modified index** (`modified(system)`): a sequence's `modified` rows, sorted (position, component, length);
  `modifiedAt` gives the components covering a position (alternatives in the source's order), `componentsAt` those or
  the letter's standard component (`@molstar/core`'s `standardComponent`). A unit's is its sequence's shifted by the
  start and clipped to the range.
- **Bounded**: a complex past `maxUnits` units is refused whole with `seq.resolve.complex.units` (its hint: read a
  subset of the assembly).
- **Compounds** (`compounds`): the `compound` nodes by code (name, class, parents), what `component-class` reads;
  `compound(code)` falls back to the host's names (`ResolveOptions.componentNames`, the `componentNames` entry's
  lookup). A host's identifier resolver is `ResolveOptions.equivalents` (the `identifierResolver` entry): the
  identifiers it holds the same compound as one, which `(molecule :identifier …)` adds; none by default.

### Assemblies

- **Loaded when used** (the author, 2026-11-21): assembly resolve, the names rule, derived sequences and the map between
  assemblies are one chunk (`resolve/genome-chunk.ts`: `assemblies.ts`, `assembly-names.ts`, `genome-model.ts`),
  imported by `loadGenome` (`resolve/genome.ts`, the door) the first time a spec holds an `assembly`, the genome query
  forms with it. Until it lands each assembly is pending (`pendingAssembly`: its sources named so they open meanwhile,
  nothing derived, no issue) and `StaticModel.loading` is the promise; the model's hash says so, so a resolve after it
  lands builds again. `openModel`, the viewer's spec model and `settle` resolve again when it settles. Why: a reader
  that never opens a genome pays nothing for it (the size script checks that no entry loads these modules first; an
  import-graph test, that no static import of the eager entries reaches them).
- **Derived sequences** (`AssemblyEntry`, `StaticModel.assemblies`): from `sequences`, then the source's coverage joined
  through the names rule (a sequence the coverage names under another name or alias takes its source name), each a
  system addressed by the form, `/data/hg38/(sequence :name chr17)` (never an id step: one address a system), its `name`
  the one its source lists it by and its printed name an alias, so coverage matches either way. In `order`, after
  `include`; `AssemblyEntry.sequences` and `order` keep every one (the `system` theme's domain, before any `include`). A
  sequence with no length makes the assembly unavailable (`seq.resolve.assembly.lengths`, error, naming the first
  three): never drawn with a guessed length. An assembly with a source is pending until it opens (EC-112).
- **The coverage enters resolve with the lengths**: `sourceLengths` keeps an assembly's source's (and alias source's)
  systems in the `Lengths` it returns (opaque: they ride along), its key's value the coverage's content hash, computed
  once when the source opens; so the model's hash changes when the file does, never per resolve.
- **The names rule** (`assembly-names.ts`, one `Map` an assembly, built once a coverage): a name exactly, then the alias
  table's aliases, then each sequence's, then with `match: chr` a leading `chr` added or dropped (`1` is `chr1`, `M` is
  `chrM`, `MT` never `M`). An exact name always wins; an alias naming two sequences, or another sequence's name with a
  different length (hg19's `chrM`, GRCh37's `MT`), is dropped and said (`seq.resolve.assembly.alias`). `natural` ranks
  the name less a leading `chr`: whole numbers, X, Y, W, Z, M, MT, then the rest as listed. `include` patterns are a
  safe subset (`lang/include-pattern.ts`: `^`, characters, `.`, `[…]`, `\d`, `\w`, each with `?`, `*` or `+`, an
  optional `$`; no groups, alternation, backreferences or counted repeats; at most 256 characters), matched by a table
  over the name and the atoms, never a backtracking search: a spec is untrusted and a pattern runs over 100,000 names.
  One outside it is `seq.lang.include.pattern` (error) and reads as a name.
- **Data over an assembly** (`resolve/genome-data.ts`, the genome chunk): a `ranges`, `values`, `pairs`, `grid` or
  `matrix` node whose `target` (`a`, `x`) names an assembly is read by sequence: its entry's `target` (and `ySystem`) is
  the assembly, and `bySystem` holds a plan for each derived sequence, on its own system. Inline ranges are split by
  their `target` field through the names rule into one inline `seq` source over every sequence named (its systems named
  by their addresses, every one served at every level listed, a row's key its row in the node's table); inline pairs,
  grids and matrices by their name columns (`genome-inline.ts`: a side on a sequence its own system, the systems in the
  assemblies' order, each assembly's whole before the next). Pairs are held as a complex's links are (`readPairs`): each
  end on its sequence's unit (`PairsData.aUnit`, `bUnit` over the entry's `units`), every column kept (`id`, `label`,
  `type`, strands, ride-alongs a theme reads), the layer placed on each unit's block; binned by the pairs level in the
  held reader (Render, The pairs layer). A sequence pair's values are one grid, served only for the pairs with values
  (the coverage lists each x's y systems), one past `DefaultMaxBlockValues` refused before anything is allocated and one
  of the wrong count left out (`seq.resolve.grid.size`); a sequence's items are a matrix's positions in order (its
  states the inline `states`), one inline `seq` source over every system named, its grid pyramid the summaries' of a
  one-level source; a sequence's values (by their `name`) are its positions in order from its start, a `positions` table
  a system in one inline `seq` source, their coarse levels the store's summaries (as any inline values). Nothing is
  dropped silently: names the assembly lacks (never while it is pending), rows naming none (a null, a short column, no
  string: `seq.resolve.assembly.name`) and rows or items past their sequence's length (`seq.resolve.assembly.bounds`,
  warning: never drawn past the block) are counted and said once a node. A source is read by region on each sequence
  under the name it lists the sequence by: its coverage's names (and aliases) mapped through the names rule (`17` is
  `chr17`), carried to the next resolve inside the lengths as an assembly's own source's coverage is (`listedSystems`);
  before it opens, the sequence's printed name. A sequence `include` leaves out has no plan and reads nothing. Said: a
  source naming another assembly (`seq.resolve.assembly.mismatch`), inline rows whose `target` (or name columns) names
  no sequence and the names a source lists that no sequence is (over two assemblies, that neither's is), each counted
  once with the first (`seq.resolve.assembly.name`). A matrix's states are as many as its source lists for any sequence.
  Pairs over two assemblies plan both's sequences (inline ones too, each side by its own assembly's names rule). Why a
  plan a sequence: each block is a system the store reads by region, and a layer on a block reads its own plan; nothing
  new in the store or the protocol. Pairs, grids and maps read from a source, and inline grids and matrices over an
  assembly, are not held.
- **A target on one derived sequence**: a `ranges` or `values` node's `target` may name one derived sequence of an
  assembly, by its form (`/data/g/(sequence :name chr17)`, the name through the names rule: `17` is `chr17`) or by the
  assembly's `sequence` override (`/data/g/chr17`: its `name`, else its id); the node is on that system as on any
  sequence (`derivedTarget`, `model-assemblies.ts`, eager: a form is a pattern step, never an exact address, so the
  data's own nodes never hold it). While the assembly is pending (its source not open, the genome chunk not landed) the
  node waits, saying nothing; a name the assembly lacks, or a sequence its `include` leaves out, is
  `seq.resolve.ref.missing`. Why: a derived sequence is a system like any other once derived, and a host writing one
  chromosome's signal names that chromosome, never the whole assembly.
- **A map between assemblies** is one map over every sequence pair: its inline runs grouped by `from_name` and `to_name`
  into one entry a pair, each keyed apart and stepping as the map (`Edge.map` its address), so a path between two
  sequences is one step of it and the ambiguity rules read one map (EC-207); a run naming no sequence is left out
  (`seq.resolve.assembly.name`). A liftover is projection through it (EC-212).
- **Linear**: each sequence once; a section's copy groups by a `Map` (Resolved view, Blocks). A quick representative of
  100,000 sequences resolved with `include` to 25 is held under 50 ms.

### Lazy kinds

- **A part loaded for a view's kind** (`resolve/lazy-kinds.ts`): `withViewKind(kind, load, when?)` registers what a node
  of `kind` under a view needs, the nodes `when` holds of when given (render's bridge chunk and the view's bridge pass
  for `bridge`; render's categorical axes for a `section` naming a rows system; the walk over a spec's views is set by
  the first registration, `ViewKinds`, so a reader that registers none walks nothing); a model whose spec holds one
  waits for it (`StaticModel.loading`, with the genome chunk's) and is resolved again once it lands; the promise never
  rejects (a failed load is tried again by the next model). Why: a reader that never draws a bridge pays nothing for
  one.

### Tooltip tables

- **As data** (`resolve/tooltip-tables.ts`): a by-range tooltip's `ranges` table (the `schema` absent or `ranges`),
  inline `rows` or a `source`'s, is an annotation at the tooltip's address (`/views/<id>`, `/views/<view>/<id>`), made
  as a `ranges` node's is: inline rows an inline plan (its text columns its fields), a source's by region, over an
  assembly a plan a sequence by its names. Why: every table goes through the store as every data does, inline too, and
  its index belongs to the store entry. An `address` table and MVS's schemas are read whole by the reader that shows
  them (Render, Tooltips): no store entry; to `SpecBounds.tooltipRows` (past it `seq.resolve.tooltip.rows`, the rest
  unread). One from a `source` is not read yet: `seq.resolve.tooltip.source`, never silent (TODO).
- **Loaded when used** (`resolve/tooltip-door.ts`): a tooltip's resolve past its declaration (these tables, their
  issues, a catalog of their own `TooltipIssues`) and the parts the other layers register with `withTooltips` (the
  view's pass, render's lookup, wants and titles, the viewer's provider body) load the first time a spec holds a
  `tooltip`, a model waiting for them as for the genome chunk (`StaticModel.loading`), so its first hover finds them.
  Why: only some specs carry tooltips; the check and the declaration stay (reading a spec says what is wrong at once).
  The runtime functions are imported from their modules (`render/tooltips`), never the barrels.

### Unread params

- **Said, never dropped in silence** (`resolve/unread.ts`): a param the language declares and this version reads nowhere
  is `seq.resolve.param.unread` (info), one a node, naming the lane that reads it: `assembly.names` (GF: the printed
  names stay the assembly's). The lane that reads one drops it from `Unread`. Why: a reader shown a spec drawn without
  what it says should be told why.

### Maps

- **One interface** (`Linear`): the image of `[start, end)` forward and back as runs (`from`, `to`, `length`, `dir`:
  `from + i ↦ to + dir·i`), the target ranges into a caller's buffer (`targets`, no allocation beyond its growth), the
  whole map as canonical runs when bounded, the inverse. At most one image per source position; backward may be
  one-to-many (a fusion) and is not ambiguous.
- **Every position has a direction**, a lone one too: canonical runs join only where a run continues the last in the
  same direction, and the expanded encoding keeps a direction per position. Why: a boundary lands after or before a
  position by its direction, so with directions kept every encoding answers alike, and `linearsEqual` (directions
  included) agrees with the boundaries.
- **Encodings**: `implicit` (`k ↦ d + dir·k` on `[lo, hi)`, modulo a cyclic target's length), `runs`, `expanded` (a
  position each, for a region asked). Every encoding of a map gives the same answers; `runs()` is computed once.
  Composition composes encodings: implicit with implicit is implicit, else runs; nothing is expanded.
- **Offset**: implicit; positions whose image falls off a non-cyclic target map nowhere (EC-21); onto a cyclic target
  the image wraps, split at the origin (EC-11).
- **Codon**: the coding sequence's runs, fine place `c` (residue `c / 3`) to a nucleotide; plus strand in genomic order,
  minus strand from the highest exon's end downward (EC-15); one piece is implicit. On a cyclic gene the last exon may
  cross the origin and is split there (EC-11); on one of unknown length it is left out with
  `seq.resolve.length.unknown`. A coding length that is not whole codons, or not 3 per residue with or without a stop,
  is `seq.resolve.map.codon_length` (EC-17), judged only when no piece is left out.
- **Genetic codes**: a codon map's `table` (NCBI id, 1 when absent); built: every table NCBI lists (`GeneticCodes`: 1–6,
  9–16, 21–33, their amino acids and starts as NCBI's `gc.prt` writes them); an id NCBI never assigned is
  `seq.resolve.map.table` and the map has no code. Why every table: a genome's record names its own (`/transl_table=4`:
  UGA tryptophan), and a table is 128 bytes. `codonStatus` reads letters through the code: T and U alike, an IUPAC
  letter stands for its set of bases and the codon pairs with every amino acid of the codons it stands for, an unknown
  residue (X) pairs with any codon, a first codon pairs with M where the code starts there, TGA pairs with U and TAG
  with O, other stops pair with nothing; a minus-strand codon is read on the complement (EC-16).
- **Segments** (`maps-segments.ts`): the runs as written, clipped to `from` and to a non-cyclic `to` (EC-21), split at a
  cyclic `to`'s origin (EC-11); one run within its target is implicit, else runs.
- **Structure**: a segments map plus `MapEntry.structure` (each run's provenance on `from`, the `conflict` and
  `unobserved` residues on `to`); `structureStatus(map, k, observed?)` is a residue's: `unobserved` by the unit's
  `observed` when given (the unit wins), else the map's; then `conflict`; then `paired` where a run holds it, else
  `unpaired`; `structureProvenance(data, k)` a position's run's word. A structure map onto a unit whose `unobserved`
  rows are not the unit's (on the residues it pairs) is `seq.resolve.map.observed`, once. Why the unit wins: observed is
  the structure's own fact. Status changes no path: a projection through a run pairs its unobserved and conflicting
  residues as any other (a hover on the sequence lights an unobserved residue in Seq\*); cutting what has no atoms is
  the structure translation's (`toUnits`: unobserved positions never sent). Why: one path for every use, and a residue
  missing from the model is still the sequence's.
- **Priority**: `MapEntry.priority` (0 when absent), on each of its edges.
- A map that pairs nothing is `seq.resolve.map.empty`; a partial one is no issue.
- **Maps read by region** (`map.source`, `model-region.ts`): a `segments` map naming a pairs source is never held (no
  entry in `maps`, no step of a path): its runs are the source's rows of equal-length ends, read by region as a `pairs`
  node's (`a` its `from`, `b` its `to`: `regionMapPairs`), so over two assemblies its annotation carries each sequence's
  plan by side (Assemblies; a sided source's side `a` is the map's `from`), and a bridge's ribbons and a liftover read
  one source (Render, A liftover). Why not a path: the runs arrive by region (EC-211), and a path is composed once per
  model.

### Paths

- **A path** is one `Linear` between two systems and a `step`: `1` (residues to nucleotides), `-1`, or `0`. Across a
  codon step the residue side is in fine places (`3k + j`), every map on it scaled by 3. Why: one linear map answers
  every question of the path; a protein through a chromosome is as sparse as its coding sequence (EC-27).
- **Search** (`findPath`): by counted length from 0, at most `maxPathSteps` counted steps, unit steps free, at most one
  codon step (EC-19), each system once. Candidates that pair nothing are dropped; equal compositions count once; of
  distinct ones the one ranked highest is taken: each candidate's maps' priorities sorted weakest first, compared in
  turn (`pathRank`, `compareRanks`; unit steps none; equal compositions count at their best rank), so a map the
  candidates share ties and the maps that differ decide; a full tie is `seq.resolve.path.ambiguous` (EC-23, EC-24:
  ambiguous unless ranked or named), its hint naming `priority` and `via`. Rank orders candidates of one length only
  (they step through as many maps), so a priority never makes a longer path beat a shorter one (EC-22). Why sorted
  priorities (the author, 2026-11-20): weakest first keeps a path as trustworthy as its least trusted step, and an
  unranked map shared by both (an offset before SIFTS and an alignment) no longer hides the rivals' ranks; why no rule
  ranks kinds or specific over general maps: a wrong map taken quietly is worse than the issue, which teaches. More than
  `maxPathCandidates` is `seq.resolve.path.limit`; none within the bound is `seq.resolve.path.none`. A path issue's
  `address` is the system it starts from and its `places` are both systems. The copy rule is in the search: after
  climbing out of a unit to its molecule a path never steps down to a unit of it, so a longer legal path wins (EC-25); a
  path ending at a ranged unit is clipped by its step (EC-26).
- **Edges**: `edgesFrom(system)` lists the spec's maps from a system, both ways: what a search reads, so the overlay
  searches over them and its own.
- **Via** (`maps-via.ts`): `path(from, to, via?)` with map addresses leaves out their rivals (other maps joining the
  same two systems, either way; `viaRivals`, `withoutRivals`) for that search; paths that reach no such pair are
  unchanged. A path that steps through none of the named maps is chosen as if the via were absent (`viaPath`: leaving
  out a rival elsewhere never settles a tie the via did not name), and `PathResult.unused` lists the named maps the
  chosen path does not step through, a name that is no map too (the author, 2026-11-20: "Warn"). A section reports each
  named map on none of its paths (follow, along, layers, grid y, the links onto it and from it) as
  `seq.resolve.via.unused`, a warning at the section with the map as its place (`viaUnusedIssue`; Resolved view, Via).
  One entry a pair and `via` set (sorted, deduplicated: `viaList`); its carried search's deps are every map of the
  systems it read, rivals too. `project(loc, to, { via })` and the overlay's `path(from, to, via?)` take it, and a
  structure binding's `via` (Structures) is read as a section's: by `toUnits`, `unitRows` and `colorRuns` on that
  binding's paths.
- **Kept**: a search is done once per model (the reverse read as the inverse), and carried to the next resolve with the
  map entries of every system it read; it is kept while those are the same objects (entries are kept by hash, a
  `priority` in it, so a changed priority drops the search), so an edit elsewhere keeps the path object. Why: a map
  added or changed where the search looked can make it shorter or ambiguous; nothing else can.
- **Projection** (`projectRanges(path, ranges, out?)`, `StaticModel.project`): ranges along the path, into the caller's
  buffer when given; from nucleotides to residues, the residues they touch (EC-18). A part with no path is left out with
  its issue; rects are not projected yet. `project` applies the atoms group map at the ends (Molecules and units).
- **A path read the other way** (`inversePath`) reads each step the other way: a unit's `up` is `down`.
- **A point** (`projectPoint`, exported from `resolve`: the viewer's follows read it too): the continuous image of a
  fractional position, place by place: across a codon step residue `x` is fine place `3x`, so each nucleotide of a codon
  is an edge of its own and a codon split by an intron follows its nucleotides, never the intron; where place `floor(x)`
  starts on the target plus the fraction in its run's direction. A fine place within 1e-9 of a whole one is that one (a
  third is not exact in floating point). `projectEnd` is a window end's image: at a whole position the far edge of the
  place before it.
- **A direction** (`pathDirection`, `pathDir`): the direction of the runs covering most of the path's length, `mixed`
  when it has runs both ways (an inversion). Why the majority: a direction that changed while panning would turn an axis
  over under the hand.
- **Coding ranges** (`codingRanges`): the nucleotide side of a path with a codon step, sorted and merged, either way
  along it: what a section's `pieces: coding` shows.
- **Boundaries** (`projectBoundary`, EC-28, EC-29): the boundary before element `k` lands before its first image, else
  after element `k − 1`'s, else nowhere; onto residues, one inside a codon lands after its residue.
- **Status** (`pathStatus`): paired when the element's whole image exists (a residue's three nucleotides), else
  unpaired; `conflict` comes from letters (`codonStatus`).
- **Closure** (`close`, EC-30): one step through each codon map among the systems named, along the map itself (not a
  shortest path, which two isoforms of one gene make ambiguous): nucleotides gain their residues and lift to their whole
  codons.

### Issues

`seq.resolve.*` (`ResolveIssues`): `ref.missing` and `source.format` (a spec not checked), `source.runtime`,
`map.empty`, `map.observed`, `via.unused`, `map.codon_length`, `map.table`, `length.unknown`, `system.unnamed`,
`path.none`, `path.ambiguous`, `path.limit`, `complex.units`, `ref.system` (a reference to a sequence, molecule or unit
that made no system: a unit of a refused complex or of nothing held; what reads it is left out), `assembly.lengths`,
`assembly.duplicate` (a name twice: the later dropped), `genome.load`, `assembly.alias`, `assembly.mismatch`,
`assembly.name`, `assembly.override` (a `sequence` override naming no sequence: dropped), `assembly.bounds` (inline
rows, items or values past their sequence's length: left out) (Assemblies), `param.unread` (Unread params), and the
overlay's `node.invalid`, `node.ref`, `node.depth`. A test checks the catalog against the sources.

## Overlay

`resolve/overlay.ts` (`@molstar/seq-core/resolve`): tier 2, the store's dynamic nodes over the static model, never part
of it (`buildOverlay(model, reader)`; `OverlayBuilder` keeps one a node version and model; `EmptyOverlay`).

- **A node** is `(source, key)`, addressed `<source>/(node :key <key>)` (`nodeAddress`); its depth is 0 under a spec
  source and one more under each source node between (`root`: the spec source). A node whose source is no longer held
  waits.
- **Checked by the description**: each node is validated and normalized as a node of its kind under `data` (cached per
  node object); an invalid one is left out (`seq.resolve.node.invalid`). Refs are absolute addresses (the description's
  `ref` spelling): a `target` names a spec system or an item system the overlay holds, a `source` a spec source or a
  held source node; anything else leaves the node out (`seq.resolve.node.ref`). Each issue once per overlay. An issue on
  a node has the node's form as its `address` and, where it has a `path`, the place inside the node (`['params', …]`),
  never a spec path: the node is no part of the spec.
- **Annotations** resolve as the spec's (`resolveAnnotationNode`): inline rows are a `seq` source named by the node's
  address; a `source` reads by region on the target's name.
- **Item systems** (EC-177): an item of a ranges node with `map: 'codon'` (its rows by `id`, else by row; genomic order,
  the first row's strand) gets `<node>/(item :id <id>)` (`itemAddress`): protein, `floor(coding / 3)` residues (a stop
  counts as one), named by its id, with a codon map onto the target (`resolveMapNode`, so its issues are the static
  ones). Made when something names it or a path is first asked for, never before. Its `name` is for lookup (what a
  nested source's coverage calls it); a person reads `itemWords` (`overlay-names.ts`), nowhere an address: the id, with
  its source's name where another held item or a spec's sequence has the same one (`T1 (genes)`; of one source, its
  place), and with no id its row's `label`, else what it is and where (`protein (chr17 101–900)`), never its row's
  index. By place and not a count: nodes come and go with the region read, and a count would move with them.
- **Paths**: between spec systems the static model's own; with a dynamic end, a search over `edgesFrom` and the
  overlay's item maps with the same bounds, kept per overlay. Why per overlay: an arrival may add a shorter path; one
  search per version, never on hover. `Overlay.edgesFrom(system)` lists what such a search reads from a system (the
  spec's maps, the overlay's units' steps and item maps): a reader telling a unit with a map of its own (the structure
  translation) reads the overlay's too.
- **Described ends** (`maps-described.ts`): a spec `map` whose `from` or `to` is a node a spec source describes (a unit
  of its complex, `<source>/(node :key <key>)/<unit>`: SIFTS per chain) is no missing ref: the static model keeps it
  aside (`StaticModel.describedMaps`), and the overlay resolves it (`resolveMapNode`, the unit's observed runs read)
  into steps both ways once both ends are held, its issues the overlay's. Until then it is pending
  (`pendingMaps(maps, held)`, EC-169), never a map that pairs nothing. A dynamic address under no spec source stays
  `seq.resolve.ref.missing`. Why: the design's route for a host's per-chain maps, and the pending state the data already
  has.
- **Nested sources** (EC-179): `nested(needs)` lists the source nodes at a depth some template on their root needs,
  bound to the first runtime that reads their format (`OverlayOptions.runtimes`; none: `seq.resolve.source.runtime`);
  one deeper than `maxNestedDepth` is `seq.resolve.node.depth` and not listed. Why on need: a nested source is a
  request, and a view that shows no domains asks for none.
- **Named systems**: `systemNamed(name, near)` is the system a nested source's coverage names: an item system of a node
  its parent source (`near`) brought, else a spec system of the name.
- **Holds**: `holds(addresses)` is the nodes of the given addresses (a node; an item system, a unit or an atoms system:
  its node) and, transitively, the nodes their `target` and `source` name and a complex's units' `of`: what is shown
  holds what it is drawn through.
- **Molecules and complexes** (`overlay-molecules.ts`, `Overlay.molecular`): a source's `sequence` and `molecule` nodes
  are systems at their node's address (a molecule's atoms at `<node>/(atoms)`), its `compounds` node its compounds, and
  a `complex` node's units systems at `<complex node>/<unit id>` with their steps (Resolve, Molecules and units), their
  inline numberings (`auth`) answering the query forms. Sequences and molecules are taken before complexes, complexes
  before annotations, at each depth. Each unit passes `checkUnit` against its molecule's length and each links node
  `checkLinks` against the complex's units, as a spec's do; one with an error is left out with its issues, and a unit
  whose `of` names nothing held is `seq.resolve.node.ref`. A complex past `maxUnits` units is refused whole. A
  structure's unit names its entity's node by a string key (`(node :key "1")`), as `nodeAddress` prints it: a number
  never names a node.
- **Opened sources** (`opened.ts`, `openedModel(model, overlay)`): the static model with the overlay's molecules,
  complexes, units and their systems read as its own (`systems`, `molecular`; paths with a dynamic end over the
  overlay's steps, its query forms `overlayQueryModel`'s, `opened` the sources holding a node), the model itself while
  the overlay holds none; kept per model and overlay, so one a node version. The one exception to the static model's
  rule: what reads it (a resolved view, a frame) sees a host's complex as a spec's. Why: a section `of` a source's
  complex needs its units as blocks, and the overlay is already one a version (no rebuild a frame or a hover). Why not
  in resolve: the reading path stays the spec's alone (its size bound), and only a view with such a section pays
  (`opensComplexes`). `project` and `close` stay the spec's: a Location crosses sections by the view's links.

## Resolved view

`src/view/` (`@molstar/seq-core/view`): the public, renderer-independent form (`resolveView(model, address)`,
`resolveViews(model)`), built over the static model alone (or the opened model, for a section of a source's complex:
Overlay, Opened sources), kept per model and view. No data, no dynamic node, no pixels, no target.

- **A view**: its address, its `layout`, its sections in order, its links, its issues.
- **Tooltips** (`view/tooltips.ts`, `ResolvedView.tooltips`, absent when none): `views`' tooltips, then the view's own,
  in spec order, each resolved to references and its parsed template, never rows (tier 1): by data (`data`, a data node
  of items, a ranges or pairs node; `layer`, a layer and its data: its marks only), by addresses (`addresses`, an `on`
  naming anything else, each a one-row table), or by a table (`target`, `schema`, `source`); `field`, `label`, `format`;
  `category` when it reads a CIF category (it shows nothing yet). A ref standing for one exact address is followed to
  its node.
- **A section's layout**: its own `layout`, else its view's (`tracks`, `text`, `rings`, `grid`), with its layout's
  params as written (`params`: `group`, `numbers`, `group_labels`, `align`, `max_width`, `height`, `rotation`, `labels`,
  `center`, `arrange`, `copies`, `aspect`); the layout reads them with its defaults. Why on the section: a view mixes
  layouts (a ring and its linear detail; a text figure under a tracks overview). What the figure means (group size,
  numbers) is the spec's; spacing is the render config's.
- **A section**: an axis, its tracks, and its follow; its `blocks` when it has `block` children; a grid section its `y`.
- **Via**: a section's `via` (`ResolvedSection.via`, sorted; absent when none) is what its paths take where two maps
  join one pair of systems (Resolve, Paths): its follow, its `direction: { along }` (where the map does not reach its
  system itself), its layers' data (templates' instances too), its grid's y, its navigators' paths, and the links onto
  it and from it (hover, selection; the viewer's hover fallback and focus hull read it too). A link takes both ends'
  `via` (the author, 2026-11-20), so two sections of one chain, each naming one map, light different residues for one
  hover (a comparison), and a hover on either reaches a section naming none through its map; between two sections naming
  none the pair stays ambiguous and there is no link; two naming rival maps of one pair leave it tied, so the target's
  map carries it and `seq.view.via.conflict` says so at the target (never a link gone silently). Why both: a section's
  via says how its positions meet the others', whichever way the projection runs. A named map on none of those paths is
  `seq.resolve.via.unused` (a warning at the section, the map its place), and those paths were chosen as if the via were
  absent. Why warn: a via that settles nothing is a figure's mistake the reader cannot see.
- **Grids**: a grid section's `y` (`GridAxis`) is its second axis, down the plot: `of_y`'s system whole (`of`'s when
  absent), top down, and what it shows: `follow_y: x` (the default) x's window (`followsX`; through the path from x's
  system when `of_y` is another), a section's region through `follow` (the path from its system), `none` a window of its
  own (`viewport.y`). A y that cannot follow (no path) is `seq.view.follow.unplaced` and keeps its own window. A section
  whose `of` names no system (with blocks: its first block's) is `seq.view.section.system`; its layers are not placed.
- **Categorical axes** (EC-35; `view/members.ts`): a grid's `of` or `of_y` a rows system (`<alignment>/(rows)`,
  `<matrix>/(states)`: `memberSystem`) is categorical, a position a named member: `ResolvedSection.members` (x) and
  `GridAxis.members` (y) name its owner, which system and its order (`member_order`, `member_order_y`: the rows layer's
  values, `data` when absent). A grid node's `x` or `y` may name one (resolved after the matrices, whose states systems
  are made there). A categorical y over another system than x's with no `follow_y` keeps its own window, silently (a
  gene × sample grid); a `follow` or `follow_y` from positions onto members is `seq.view.follow.unplaced` (no path). Why
  rows systems: they are systems already, so a member selected on the grid lights its row in a matrix or rows layer of
  the same system with no map.
- **A grid over blocks** (a grid over a complex): a grid section with no `of` and no blocks of its own that `follow`s a
  section of blocks takes that section's blocks and axis (their display units, on the leader's address), its follow the
  identity on those units, and its y the same blocks (`followsX`). Its tracks' layers are placed per block as a section
  of blocks' are. Why the leader's blocks: the section of blocks already orders the chains and their copies on one axis.
  **Over two sections of blocks** (EC-209): with `follow_y` naming another section of blocks, y is that section's blocks
  (`GridAxis.blocks`, `axis` their display axis, `follow` the identity on their units, `followsX` false): a genome
  against another (a dot plot), one chromosome's section against another's (a contact map). The layers are still placed
  per x block; a strip is a block pair. Refused (`seq.view.section.system`): a grid with blocks of its own, and one
  following blocks (on either axis) in a stack or on a ring (the plot's axes are a row's units). A `follow_y` naming a
  section with no blocks (or no section) is `seq.view.follow.unplaced`, y then x's blocks: never a silent fallback.
- **A section of a complex** (`of` a complex; `view/blocks.ts`): a block a unit, at `<section>/<unit id>`, ordered by
  the section's `classes` (`[polymer, branched, ligand, ion]` when absent: water left out, EC-101), polymers in the
  complex's order, then each class in order; a class not listed is left out. Why left out: hundreds of waters say
  nothing on an axis. **An override**: a `block` child with no `of` whose id is a derived unit's (a merged copies
  block's: its first unit's) sets that block's `form` and `label` only; the rest stay derived, from the complex and
  `classes`, units added later included. When every `block` child is an override the section lists every derived unit;
  otherwise the `block` children win (a writer picks units, forms and order). Why: one form switched (`block.form`) must
  not freeze the list of units (the author's decision, "override one unit").
- **A section of a source's complex** (`of` a complex node a spec source holds, `<source>/(node :key <key>)`;
  `openedComplex`): resolved over the opened model (Overlay, Opened sources), as a spec's complex, once the source holds
  it; pending before (no block, no issue: an axis of no length, as an assembly before its chunk). An update reflows it
  (a new overlay, a new opened model, the view resolved again: one a node version): a unit dropped leaves its place, an
  override of it goes with it (over a source's complex a `block` naming no other system is an override, held or not; its
  `of` as exact or as the source's address of the unit), one gained takes its place. An override naming a unit no opened
  model over the spec has held (`StaticModel.heldUnits`) is `seq.view.block.unit` (a warning at the block: a mistyped
  id); a dropped unit's stays silent. A complex its source no longer holds while it holds other nodes is
  `seq.view.section.complex` (a warning, once, at the section). Why pending, not missing: a source opens later than the
  spec reads, as a genome's chunk lands later. No history entry: data, not an edit of the spec.
- **A block's form** (`form`): as written, else `whole` for a molecule or a unit of one and `residues` for a sequence or
  a unit of one; `atoms` puts its axis on the atoms system (`<unit>/(atoms)`), its `range` the atoms of the residues in
  range, and falls back to the default where there is none (the language says so). **Its label**: as written, else its
  unit's `label`, else (a molecule) its `name`, else its one component's code (`ATP`), else its id.
- **A section of assemblies' blocks** (`assemblyBlocks`): a block a derived sequence, each assembly's in its order and
  after its `include`, then the section's `include`; at most `maxAssemblyBlocks`, the rest said
  (`seq.view.section.blocks`; their closing run is the layout's). A derived block has no id: its address is the keyed
  form under its section, `/views/v/genome/(block :name chrM)`. A block child overrides one by its `of`, or by an id
  that is its name. A section whose assembly is pending has no blocks and no issue (pending, never a missing system).
  Copy groups are found through a `Map` (linear in the blocks). Each assembly is a **group** (`groups`: its address, its
  name, its blocks' run; `ResolvedBlock.group`), so a section of several draws a wider gap and a label between them
  (EC-210); the blocks past `maxAssemblyBlocks` are counted (`more`) for the layout's closing run.
- **A block's direction and scale** (`block.direction`, `block.scale`): its axis's direction is the section's times its
  own (`reversed` turns it against the section: `section.reverse` flips every block, the block order kept); its display
  units are its positions times its `scale` (`ResolvedBlock.scale`, absent: 1; a chip one unit at any scale), so its
  `offset`s and the section's total are in those units. Blocks of one system are one axis only when every one reads the
  section's way at scale 1; else they are blocks on no system. Copies merge on equal direction and scale too. Why per
  block: every strip already has its own transform and direction; an inversion between genomes is a block cut at its
  edges and reversed (EC-206), a direction per piece inside one block stays open.
- **The built-in fields' domains** (`domains`): `block` the blocks' labels in order, `system` their systems' names (a
  section of assemblies: each assembly's names in its `order` before any `include`), the categorical domain a theme over
  them reads (EC-218, EC-191; Render, Layer colors); each block carries its system's `name`.
- **Places** (`places.ts`, exported): `placesOf(section, system, position)` gives every block showing a position and the
  section unit there (overlapping blocks: each, the merged-copies rule; none where no block shows it), by an index by
  system of the blocks sorted by their first position with a running greatest end (a query is a binary search and a walk
  back while that end reaches the position: log n plus the answers), built once per resolved section (what LX's ribbon
  ends, RR's pair ends and RN's chords read per end). `placesInto(section, system, position, blocks, units)` writes the
  answers into the caller's arrays and allocates nothing (`places.quick.ts`: 0 bytes a query); `placesOf` wraps it.
  `blockUnitOf`, `blockPositionAt`, `blockElementAt` map a block's positions and units (its direction and scale);
  `placeOfUnit` a section unit to `{ system, position }` (on a block's edge: the next block's first as a start, the one
  before's last as an end) and `unitOfPlace` back (a position no block shows: the nearest shown edge on its system), so
  a viewport, a history step and a saved view carry positions, never units. `sameBlocks(a, b)`: equal block lists
  (systems, ranges, directions, scales in order), what follows by identity. Why exported from `/view`: LX's ribbon ends,
  RR's pair ends and RN's chords place by `placesInto`/`placesOf` and `blockUnitOf`; GC3's viewer reads
  `blockElementAt`, `blockPositionAt`, `blockSpan` (a double-click fits a block, the rail's hover names
  `{system, position}`) and `placeOfUnit`/`unitOfPlace` (a history step, a saved view); `BlockGroup` is the type of a
  resolved section's `groups`; `sameBlocks` the follow rule a host's linked views check. Nothing else of the genome
  parts is public (no `withGenome`, `genomeBlocks()`, `angleOf`, `blockAtUnit`, `blockScaleOf` or `view/places` subpath:
  the drawing is not split lazy, only the assembly parsing is).
- **Blocks**: each its axis (its system, its `range`, the section's direction times its own), its form, its first
  display unit in the section's (`offset`: 0 in a stack), its label, the blocks it stands for (`members`) and their
  systems (`systems`: a merged copy's unit, what an end on a copy is drawn on), its copy group (`copy`, internal: the
  pairs layer's), and each of the section's tracks' layers resolved onto its system (a path a block: placed on each
  block its data reaches; a layer that reaches no block says why once, by its first block's issue). Copies (the same
  system, or units of one copy group, with the same range and form) are one block labeled `×N` with `copies: 'merge'`
  (the default: a copy group's sequence said once, its cost one block's, EC-65, EC-67), a block each with `each`. The
  section's axis is the blocks' display units in order: on one system in a row (or on a ring), the blocks' pieces end to
  end (their breaks between them, a follow along one axis); else units `[0, total)` on no system (its `system` the
  section's address, `pieces: 'blocks'`), the total the sum in a row and the longest block in a stack. Why: a position
  on them is no block's, so a selection, a focus, a bookmark or a cursor on a system never reads them as its own; a
  block's hits carry its system and its index (`block`), and a consumer maps them through the block's axis and `offset`.
  A block that names no system is `seq.view.section.system` and left out.
- **An axis**: its system, its length unless unknown, cyclic, and the positions shown as `[start, end, …]` pieces in
  display order: the whole system, its `range`, or for a cyclic range that wraps the origin two pieces, from its start
  to the origin then on (`[8, 10, 0, 2]`). Without a known length, showing all of the system or wrapping, `ranges` is
  absent: the layout waits for the length. Why: one shape for a wrapped range everywhere, the order it is drawn in.
- **Its direction** (`dir`): the section's `direction` resolved, never read off its layers (a layer added never turns a
  section over): `genomic` 1, `reversed` −1, `follow` the leader's direction times the follow path's (`pathDirection`,
  the majority of a path both ways, `seq.view.direction.mixed`), `{ along }` the direction of the path from that system
  (a map: its own linear part) to the section's. One that cannot be resolved (`follow` written with no placed leader,
  `along` a system no path reaches) is `seq.view.direction.unresolved` and `genomic`. One direction an axis; a block's
  own direction is its block's (Blocks, above), a direction per piece inside one block stays open.
- **A reversed axis says so**: its ruler counts down, and the section's first label carries the direction mark (an arrow
  and "reversed", or "along" what it reads along) in the labels pass, so an export says it too (`axis.directionMark`,
  `none` for a host whose chrome says it). Why: a picture that runs backwards with nothing said reads as data that runs
  forwards.
- **Its pieces** (`pieces`, the form as written for an export, and `ranges`): `whole`; `coding`, the coding ranges of
  the follow path, else of the path it reads along; a ranges node's inline items on its system, a codon map's coding
  ranges onto it, or their union; widened by `pad` each side (merged), within `range`. Start below end, in display
  order: on a reversed axis the last piece first, a piece `[s, e)` showing `e − 1 − k` at its offset `k` (EC-32). What
  reaches nothing is `seq.view.section.pieces`, and the section shows `whole`.
- **Offsets and positions** (`axis.ts`, exported for the viewer): a fractional offset `u` in a piece `[s, e)` at offset
  `o` is the continuous position `s + (u − o)` forward, `e − (u − o)` reversed (`positionAt`, `offsetOf`); a cell's left
  edge (`cellOffset`) and the element at an offset (`elementAt`). An offset on a break is the next piece's first edge as
  a window's `start` and the previous one's last as its `end`, so a window ending on a break shows nothing hidden.
  Binary searches over the pieces' first offsets, kept per pieces array (no allocation once made).
- **Breaks** (`axisBreaks`: `[offset, hiddenStart, hiddenEnd, …]` in display order): where two pieces leave positions
  hidden between them (genomic order; `start > end` across a cyclic origin); two contiguous pieces, or contiguous across
  a cyclic origin, have none. Zero units wide, so the cells either side touch and a codon follow on a coding axis is
  exact. `breakHolding` finds the break hiding a position.
- **Scroll groups' key** (`axisKey`, `axesEqual`): system, length, pieces and direction.
- **A follow**: the leader's address and axis, the path from the leader's system to the follower's, the scale of a
  position (3 across a codon step from residues, 1/3 back, else 1), its direction (−1 on a minus-strand gene), and
  `point(x)`, the continuous image of a leader position (`projectPoint`), so a follower moves smoothly. No path is
  `seq.view.follow.unplaced` and no follow. `followRange(section, pieces, { arc })` carries a leader's pieces (the
  axis's shape; a piece over a cyclic origin, `start > end`, is split first) to the follower's: the image's hull, or on
  a cyclic follower the shortest arc holding it (EC-12, `arc: 'shortest'`, the default; `'hull'` takes the hull), in the
  axis's shape.
- **Links**: every ordered pair of the view's sections a static path joins, with the path (`fromSystem`, `toSystem`: the
  systems it joins), composed when the view is resolved so hover and selection never compose; the same system is the
  identity. Linear in the blocks: a system no map joins (`edgesFrom` empty) links to itself alone, so two sections of a
  genome's 3,000 contigs are 6,000 identities, never 9 million pairs asked for a path. A section of blocks links through
  each block's system (its own axis is on no system), so what is on a sequence lights the units of a complex's section
  (EC-25) and back.
- **Projection** (`projectOntoView(model, view, loc, { close?, own?, linked? })`, `project.ts`): a Location on the
  view's sections' systems (a section of blocks: its blocks' systems), one Location keyed by system (two sections on one
  system show the same): each part carried along the view's link from its system to each shown system, else, for a
  system no section shows, along the model's static path; rects are not carried. `close` closes it first among the
  view's systems (a hover's: a nucleotide lifts to its codon and gains its residue); `own` keeps the parts already on a
  section's system (a hover's and a highlight's), else only what it adds where it has no part (a selection's);
  `linked: false` keeps the own parts alone; `regions` (a `RegionProjector`, the render's `regionProjector` over a
  store) carries a part that no static link does through a map read by region (a liftover, EC-212), every image of the
  runs held now (EC-20); a part also carried onto its own system through it (an image's item's other images: symmetric,
  Render, A liftover), no further. Why keyed by system, not a function per section: the renderer reads a part per axis
  with an indexed loop, nothing called or made per draw. **Its work is in the parts and their links**: the view's
  systems and links are indexed once a resolved view (kept by the view, which is immutable), so a part on a shown system
  visits the links from its system alone, never every system the view shows (only a model with a map read by region,
  `RegionProjector.reads`, asks each shown system; a part on a system no section shows walks them for its static paths).
  Why: a genome of 3,000 blocks shows 3,000 systems, and a drag across 12 chromosomes projects 12 parts a frame (walked
  over every system and every link, about 300 ms a frame).
- **Bridges** (`bridges.ts`; `ResolvedView.bridges`, `ResolvedBridge`; `ResolvedView.stack`, the view's sections and
  bridges in the order written, `{ kind, index }` each, what the layout stacks): a bridge is its address, its sides `a`
  and `b` (section addresses), `label` (absent: "a to b" by the sides' ids), `height` as written (absent: the render
  config's `bridges.height`), `lock` (`none`, `px`), `hidden`, its layers, `above` (which side is the section above it),
  `placed` and its issues (in the view's too). Placed when its sides are the sections just above and below it in the
  stack, in either order (else `seq.view.bridge.neighbours`, an error: a ribbon to a section past a neighbour crosses
  its tracks; a bridge beside a bridge has none), each a row of tracks (the `tracks` layout, blocks not
  `arrange: stack`; else `seq.view.bridge.layout`, an error: a ring's rim, a text's line or a stack's block faces the
  band on part of its box only). Not placed, it is not drawn and takes no room. Its layers are resolved on their data's
  own system with no path (each end is placed at layout by the systems the sides show: pairs are never projected),
  placed only when they read pairs (a type other than `pairs` is `seq.view.bridge.layer`, a warning: drawn as `pairs`
  where its chain reads pairs, an extension's ribbons so, else not drawn); its data a `pairs` node or a segments `map`
  (`dataOf`, anywhere: `segmentPairs`, a run a pair of equal length, `a` its `from` range, `b` its `to` range,
  `b_strand` its strand, keyed by its row; a map of another method names no pairs, `seq.view.layer.data`). `lock: px`
  between a leader and its follower is `seq.view.bridge.lock` (info: the follow moves both already). Its codes are the
  pass's own catalog (`BridgeIssues`). A view without a bridge has neither list. **The pass is lazy and composed**
  (`view/bridges.ts`, `BridgePass`): set where a composition draws bridges (render's built-ins register it,
  `registerBridges`), loaded when a spec holds a bridge (Resolve, Lazy kinds), a model waiting for it; a view resolved
  without it has no bridges and draws the sides stacked, as a reader without bridges (which says the kind by the
  language's unknown-kind rule): no `seq.view` code of its own. Why: the eager bundles' bounds, the minimal viewer's
  above all (it draws no pairs, so no bridge).
- **A track**: its address, its label (its id when absent), its height, and its `template` when it has `for_each`. A
  hidden track (`hidden: true`) is left out of the view, so its row collapses; the spec keeps it.
- **A layer**: its address (with an id) and index, its type and fallback chain (Layer kinds, below), the `shape` its
  first known type reads, its other params as written (an extension's plain params and namespaced keys included), its
  theme channels as written (`color`, `ink`, `size`, `opacity`, `line`, `arrow`, `shape`), its data and the static path
  from the data's system to the section's (none when the same). Data is the section's letters for a `letters` layer
  without data, an address (`kind: 'address'`), or a query kept as written (`kind: 'query'`) on the system its first
  node is on, with the shape of that node (none for a query on a sequence). A layer none of whose chain this reader
  knows is not placed; data naming nothing is `seq.view.layer.data`; data of a shape the type does not draw is
  `seq.view.layer.shape`; data no static path brings to the section is `seq.view.layer.unplaced`. Each leaves the layer
  not placed.
- **A lifted layer** (`view/lift.ts`, loaded with the genome chunk; a liftover, EC-212): data over one assembly on a
  block of another that a map read by region joins (Resolve, Maps read by region: the data's assembly its `from` and the
  block's its `to`, or the other way) is placed with `data.lift` (the map, the end of its runs on the block's system,
  `b` on its `to`, and the map's plan there) and `data.system` the block's; no static path (the runs arrive by region,
  EC-211).
- **Layer kinds** (`LayerKinds`: the types a reader knows, each its shape and fallback, and its extensions by id with
  their versions; `resolveView(model, address, kinds?)`, kept per kinds, model and view; the built-ins' `LayerTypes`
  when absent; a composition's is `SeqContext.kinds`): a layer's chain is its type, its `fallback` (an extension's type
  without one: none; `none` ends it), then the built-ins' chain from there (`bands` → `ranges`); the first known is what
  it is placed as, its shape checked against its data. A bare type this reader lacks (a newer built-in) is
  `seq.view.layer.type` (warning) at the layer; an extension's types it lacks are `seq.view.layer.extension` (warning)
  once an extension a view ("3 layer(s) need `rondo` 1.2: drawn as `pairs`", or "not drawn"). The spec's `extensions`
  against the reader's: an extension at an older major (0.x: minor) has its types left out of the chain (drawn as their
  fallbacks, said as above); at an older minor of the same major they are drawn and `seq.view.extension.version` (info)
  says so. A section's `params` carry the extensions' namespaced keys; a navigator's `content` this reader lacks is
  `axis`, said (`seq.view.navigator.picture`, warning, at the navigator: a picture is not always an extension's): the
  reader's pictures are `LayerKinds.pictures` (a composition's: its `navigator-picture` entries' names; the built-in
  kinds': the core's three past the axis; none when absent; the axis always drawn). Versions compare by major, a 0.x by
  its minor, ranked below every 1.x (`5` and `0.5` never match). Why in the resolved view: the same for every renderer,
  and the issue names the package a spec needs.
- **Groups** (`groups.ts`): `ResolvedSection.tracks` stays the flat list in spec order, a group's tracks in place, so
  every reader of it works unchanged; a track in a group names it (`ResolvedTrack.group`, its address), a group's
  authored summary track says whose it is (`summaryOf`: drawn only while folded, EC-103). `ResolvedSection.trackGroups`
  (absent when none; not `groups`, the blocks') lists the groups with a track shown, in order:
  `{ address, label, collapsed, summary?, none?, count }` (`count` its tracks shown open, the summary track not
  counted). A hidden group's tracks are left out as a hidden track is, and a group with none shown is not listed (it
  draws nothing). **One walker**: `tracksOf(sectionNode, address)` gives a section's tracks in the spec through its
  groups (hidden ones included, `specTrackShown` says which are drawn); the resolve, the hidden-tracks lists and the
  navigators' pictures read a section's tracks through it. A child of a kind the language lacks (a newer minor's
  container) is read through, its tracks the section's: what an older reader does with `group` (`FlattenedKinds`,
  EC-244).
- **Templates** (`templates.ts`): a template is `{ source, kind, depth, order, filter }` (`depth` 0, `order` `key` when
  absent); its layers without data are not placed (no issue). `templateNeeds(view)` is the depth each template source
  needs. `templateNodes` selects the overlay's nodes of the kind at the depth under the source whose params equal the
  filter's values (as written, an integer by its digits: [data.md](data.md) "Data", Long integers), ordered by key or a
  param (numbers by value, else as strings; `-` descending), then by address.
  `expandTemplate(model, overlay, section, track)` gives a track a node, `<track>/(node :at <node>)`, labeled by the
  template's label and its top ancestor's key, its data-less layers drawing the node's annotation with its access plan
  and length, carried to the section along `overlay.path` (not placed without one); kept per overlay. Why at layout: the
  resolved view stays pure, and an arrival only makes a new overlay.
- A layer's `data` naming a ref (a chain of them) to one address is read as that address (Language, Refs).
- A layer's `data` may carry `access` and `length` (an instance's, from the overlay): what reads it takes them before
  the model's.
- **Navigators** (`ResolvedView.navigators`, `resolveNavigatorNode` for a host's definition of the same shape): each
  with its bound sections the view has (`of`, in order; `missing` those it lacks), its params with their defaults
  (`axes` `positions`, `content` `axis`, `place` `top`, `right` for rows; `content` one of the reader's pictures, else
  `axis`: Layer kinds), its params as written (`params`: a picture's own), the system it draws (`system`, else its first
  section's; `sectionAxis` when it draws that section's own axis: its range, pieces and direction) and the static path
  from each bound section's system to it (identity, a region into its chromosome, a protein into its gene). Over blocks
  (`blocks`: no `system` over a section of blocks, or `system` an assembly, `assemblies`) each bound section's path is
  its own identity, its window carried by places (Render, Navigators); `switch` (`none`, `include`).
- **A second consumer** (EC-183; `packages/seq/examples/src/_test/consumer/`, tests only): letters, ranges, values and
  variants of a section drawn as plain SVG, compared with core's SVG as positions, text, heights and colours, forward,
  reversed and across a tile edge. What an outside drawer needs is public: the resolved view, the model, the store, the
  theme compile (`theme`), and from `render` the data access (`layerSource`) and the token table (`LightTokens`); a test
  fails on any other import from `render` (layouts, draw lists, backends) and on any path into `src/`. Colours agree
  partly through shared code (the theme compile), positions, text, heights and the dedupe do not. Missing, replicated
  from the code or the spec text: the layer types' default channel forms (a letters scheme by alphabet, `token:value`,
  `token:range`, `token:variant`: render-private), the open values domain (the values in view down to zero: stated only
  in the code), the row filter (`compileRowFilter` is not exported: a consumer cannot apply a layer's query), the
  complement of a nucleotide on a reversed axis and the item key that drops a range seen in an earlier tile (both spec
  text, read again). Not drawn: a layer behind a path (the maps are public, `projectRanges`; not built).
- `seq.view.*` (`ViewIssues`): `section.system`, `section.complex`, `block.unit`, `layer.type`, `layer.data`,
  `layer.shape`, `layer.unplaced`, `follow.unplaced`, `section.pieces`, `direction.unresolved`, `direction.mixed`
  (info); a test checks the catalog.
