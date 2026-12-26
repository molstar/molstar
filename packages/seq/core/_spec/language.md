# @molstar/seq-core: the language

Part of the specification indexed in [README.md](README.md).

## Versions

- The language has one version, `SeqLanguageVersion` (`0.14.0`). Why: one language, one description, one number for
  readers to check.
- **Pre-release** (`0.x`): a change to the language moves the version with no migration (`0.1.0`: every child of the
  spec has an id, `layer` included; `0.2.0`: the `refs` container and the `ref` kind; `0.3.0`: the `snapshots` container
  and the `snapshot` kind; `0.4.0`: a section's `direction`, `pieces`, `collapsed`, `pad` and a layer's `complement`,
  `code`, the layer types `ruler`, `secondary`, `variants` and the layer params `numbering`, `encoding`, `style`,
  `line`, `arrow`, and the themes: the layer's channel slots `color`, `ink`, `size`, `opacity`, `line`, `arrow`, `shape`
  taking a value or a `seq.theme` form, its `scale`, the `scale` kind under `views`, a view's `export`, a view's
  `layout` `text` or `rings`, a section's `layout` and its text params `group`, `numbers`, `group_labels`, `align`,
  `max_width`, `height`, its rings params `rotation`, `labels`, its blocks params `arrange`, `copies`, the `block` kind
  under a section, a section's `of` optional when it has blocks, the view's `export.window`, the layer type `frame` and
  its `across`, the kinds `alignment` and `tree`, a section `of` an alignment, the layer types `rows` and `logo` and
  their params `tree`, `order`, `collapsed`, `pinned`, `hidden_rows`, `height`, `summary`, `numbers`, `tree_width`,
  `columns`, `logo_scale`, `correction`, `gaps`, and a source's transform `records`, `letters`, `system`, `base`,
  `ends`, `types`, `attribution`, `licence`, with `fields` read, and the `numbering` kind under a sequence; and a
  track's `padding`, an addition; `0.5.0`: the kinds `molecule`, `compounds`, `compound`, `complex` and `unit`, a
  `numbering` under a unit, `pairs` under a complex or a molecule with the link columns `a_unit`, `b_unit`, `a_atom`,
  `b_atom`, `order`, `occupancy` and its `a` optional, a sequence's `modified`, the data references widened to molecules
  and units and a section's `of` to a complex, a block's `form` and its `of` optional (an override of a derived unit), a
  section's `classes`, a layer's `modified`, a `ranges` layer taking `pairs`, a source's `ref` and a values node's
  `field`; a map's `priority`, its methods `segments` and `structure` with `segments` and `status`, a section's `via`,
  and a numbering's methods `offset` and `segments` with `by` and `segments`; `pairs.a`/`b`, `ranges.target` and
  `map.to` naming an alignment, its columns; extensions (Language, Extensions): the spec's `extensions`, a layer's
  `fallback`, `layer.type` a word (a built-in's or `<id>:<name>`), `layout`, `heights` and `content` a built-in's or
  `<id>:<name>`, and keys in an extension's namespace carried on any node; a layer's `legend`, `auto` or `none`;
  `0.6.0`: genomes (Language, Assemblies): the `assembly` kind, a `sequence` under an assembly (an override, its
  `alphabet` then optional, a sequence's `label`), `section.of` an assembly or a list of them, `section.include`,
  `block.direction`, `block.scale`, `navigator.switch`, `navigator.system` an assembly, `target`, `a`, `b`, `x`, `y`,
  `from`, `to` an assembly, a segments table's `from_name` and `to_name`; declared for the lanes that read them: the
  `bridge` kind (a layer under it), the `matrix` kind and layer type, `pairs.source`, `pairs.field`, `grid.source`,
  `grid.field` (`rows` and `values` then optional), `map.source`, a layer's `data` a segments `map` or a `matrix`, a
  grid section's `of_y` a rows system, `member_order`, `member_order_y`, a source's `features` and `samples`, the `line`
  word `gene` and the `shape` words `ribbon` and `line`); `0.7.0`: inline data over an assembly names its sequences
  (Language, Assemblies): a pairs row's `a_name` and `b_name`, a grid's `x_name` and `y_name`, a matrix's `name`;
  `0.8.0`: the `values` encoding `points` (Render, Layer types, `values`); `0.9.0`: the `tooltip` kind under `views` and
  a `view` (`on`, `target`, `rows`, `source`, `schema`, `block`, `category`, `field`, `text`, `label`, `format`;
  Language, Tooltips) and a view's `export.titles`; `0.10.0`: a rings section's `center` (`title`, `none`: what the hole
  holds; the render config's `rings.center` the default when absent); `0.11.0`: the `group` kind under a section
  (`label`, `collapsed`, `hidden`, `summary`) and a `track` under a group (Language, Groups of tracks), a `values`
  layer's `reference` (up to four lines `{ at, label, color, style }`; Render, Layer types, `values`), and
  `height: content` on a `track` and a `section` (no `track.maxPx`, `rows.maxPx` or `section.maxPx` cap; Render, Track
  heights, Section scroll; a rings section reads it as absent, a ring having no content height; an older reader reads
  the track as having no `height`: its default sizing, EC-244's lenient rule). `0.12.0`: a section's `folded` (the
  opening state of its fold to one line; Render, Track groups, A folded section). `0.13.0`: a `binned` palette's
  `closed` (`below`, `above`; Themes, Palettes) and a section's `summary` (the track its folded line draws; Render,
  Track groups, A folded section). `0.14.0`: a `values` node's `name` column (inline values over an assembly, each
  value's sequence; Language, Assemblies). A reader without groups (an older minor, another renderer; EC-244) draws a
  group's tracks as the section's, every group open, its `summary` track left out: `FlattenedKinds` lists `group` with
  the version it came in (and `FlattenedValues` the param values, `height: content`), and a spec of an older `version`
  holding one is told so (`seq.lang.version.kind`). A spec in an earlier `0.x` reads as one in this one, and is reported
  where it no longer fits: a `0.6.0` spec reads unchanged (every addition is optional; inline pairs, grids or matrices
  over an assembly, never read in 0.6, now need their names: `seq.lang.data.names`), with one change of behaviour:
  `a_name`/`b_name` columns on pairs over a sequence, a ride-along field before, are refused (`seq.lang.data.names`),
  but an extension's `requires: '0.6'` no longer covers it (0.x: the minor).

## Language

`lang/`: `SeqLanguage`, the description of SeqViewSpec on `@molstar/core/repr` (kinds, parents, params, docs), and the
checks it cannot express.

- **Kinds**: `spec` (root: `version`, `title`); the containers `data`, `views`, `refs` and `snapshots` (reserved ids of
  the same name); under `data`: `source`, `sequence`, `ranges` (its `rows` inline: `start`, `end`, `id`, `label`,
  `category`, `strand`; any other column rides along as a field a theme reads by name, text or numbers, a number through
  a palette or a scale: a score on a `continuous` ramp, keyed as one), `values`, `map`, `alignment` (rows over columns:
  its `rows` inline, a `label` and aligned `letters` a row, every row as wide, or a `source`; its `reference` row by
  label; the columns system its address, the rows system `rowsSystemOf(address)`, `<address>/(rows)`: rows are a system,
  EC-35), `tree` (`of` an alignment, `newick` its text; leaves matched to rows when drawn), `pairs` (two locations that
  belong together: `a` a system, `b` another or `a`'s, `a` required under `data` (`seq.lang.link.target`); its `rows`
  inline, `a_start`, `a_end`, `b_start`, `b_end` each pair's two ends, never wrapping, at least a position each (EC-10),
  self-pairs allowed; an open `type` its kind, since `kind` is reserved: canonical, wobble, contact; `id`, `label`,
  `a_strand` and `b_strand` (EC-206); any other column rides along as a field, text a data filter reads or numbers a
  theme reads (an occupancy on a continuous scale; NaN missing), `(item :tertiary yes)`), `grid` (a value per pair of
  positions: `x` a sequence, `y` another or `x`'s, `values` x-major float32, NaN missing, `|x| × |y|` of them:
  `seq.lang.grid.length`); under a `sequence`: `numbering` (Numberings, below); under `views`: `view`, then `section`,
  `block` (a piece of a section on a system of its own: `of` (absent: an override of a derived unit), `range`, `label`),
  `track` (`hidden`, default false: kept in the spec, its row collapsed; its layers keep their own; `padding`, px inside
  its well around its data, vertical only: a number top and bottom, or `{ top, bottom }` one or both, each non-negative,
  a `repr` issue otherwise; absent, the render config's `trackPadding`: Render, Tracks layout), `layer` (`hidden`,
  default false: kept in the spec and not drawn, so hiding is a one-key `set`). A `ranges` node's `map: 'codon'` makes
  each item (its rows by `id`) a coding sequence of its own (Overlay); a track's `for_each` makes it a template
  (Resolved view, Templates; its kind param is `node_kind`, since `kind` is reserved, and is `ranges` or `values`: what
  a layer draws). Reference params (`target`, `of`, `from`, `to`, `follow`, `source`, `data`) are `ref` params naming
  the kinds they take; a reference is an address.
- **The axis's params** (the writer's: what the figure is; never inferred from what a section draws, so adding a layer
  never turns a section over): a section's `direction` (`genomic`, `reversed`, `follow`, or
  `{ along: <sequence or map> }`; absent: `follow` for a section with `follow`, else `genomic`), `pieces` (`whole`,
  `coding`, a ref to a `ranges` node or a codon `map`, or a list of refs, their union; absent: `whole`, followers
  included), `collapsed` (the form `section.collapse` switches to; absent: `coding`) and `pad` (positions kept each side
  of a piece; absent: 0); a layer's `complement` (`auto`, `always`, `never`; absent: `auto`) and `code` (`auto`, `one`,
  `three`; absent: `auto`), read by `letters`; a layer's `numbering` (a numbering id; absent: the section's default,
  `ordinal`) and `units` (`none`, `bases`; absent: `none`), `unnumbered` (`mark`, `fallback`; absent: `mark`) and
  `fallbackNumbering` (a numbering id; absent: `ordinal`), read by `ruler`, `encoding` (`bars`, `line`, `area`,
  `points`; absent: `bars`) and `reference` (up to four lines `{ at, label, color, style }`, `style` `solid`, `dashed`
  (absent) or `dotted`; absent: none) by `values`, `style` (`blocks`) by `secondary`, `line` (`solid`, `dashed`,
  `dotted`, `wavy`, `double`, `box`, `highlight`, `gene`; absent: blocks) and `arrow` (`none`, `end`, `start`, `both`;
  absent: `none`) by `ranges`; a `ranges` layer's `connector` (`line`, the default, or `none`: the hairline joining an
  item's pieces across shown positions) and `lanes` (`packed`, the default, or `one`: every item in one lane, labels
  off, a later item over an earlier one, the track one lane high; a group's summary lane is one); a grid section's
  `of_y` (absent: `of`), `follow_y` (`x`, `none` or a section; absent: `x`) and `aspect` (a number or `none`; absent:
  1); by `pairs` its `side` (`above`, `below`; absent: `above`), `reach` (absent: 0.25), `height` (`span`; absent:
  `span`), `crossing` (`same`, `split`; absent: `same`), `across_lines` (absent: false) and `mirror` (absent: false: a
  pair drawn where its data puts it, never read off whether the two axes are one system; the tRNA's builder sets it); by
  `grid` its `aggregate` (`mean`, `max`, `min`; absent: `mean`); by both in a grid `triangle` (`both`, `upper`, `lower`;
  absent: `both`). Why: the figure's form is the writer's, never the host's or the data's: one spec draws the same in
  the canvas, the SVG and another viewer. The refs inside `direction` and `pieces` are checked by kind as top-level refs
  are, and a change's check reaches them (its reverse index walks a union's record member). Why: the composition is the
  application's.
- **Numberings** (`<sequence>/<id>`, a `numbering` child of a sequence): a label a position of its sequence, its id the
  name the forms read (`:numbering kabat`, Queries, Numberings and labels). `method` is `labels`, `offset` (a position
  plus `by`: UniProt's from 1, an author numbering from 94) or `segments` (runs `start`, `end`, `first`: a position in
  no run unlabelled, an `insertion` code on a run of one, `52A`; runs apart, `seq.lang.numbering.segments`); for
  `labels`, `labels` inline, a category column one a position in index order, `null` no label there; or `source` and
  `field` (absent: `label`): a source's rows, a row a position (its `position`, or its `start`), on the sequence by its
  name (Render, Numberings from a source); `scheme` an open word, lowercase (`^[a-z][a-z0-9_-]*$`: `kabat`, `imgt`,
  `chothia`, `uniprot`, `auth`), that says what the labels follow and changes none of them; any such word is accepted (a
  lab's own scheme too). Labels need no order (IMGT, EC-7) and carry insertion codes (`100A`, `111.1`). Checks: one of
  `labels` and `source`, `field` with a source only (`seq.lang.numbering.content`, which also says a param another
  method takes, or `by` or `segments` missing); an id no built-in has (`seq.lang.numbering.id`: the forms read `index`
  and `ordinal` as theirs, so one declared so would never be read); inline labels one a position of inline letters
  (`seq.lang.numbering.length`, error); a label at two positions said once (`seq.lang.numbering.duplicate`, warning: it
  names the first, the queries' rule). A change to a sequence checks its numberings again (Checks of a change). Why a
  child of the sequence: a numbering is the sequence's, and moving or removing the sequence takes its numberings with
  it.
- **Maps** (`map`, `from` and `to` systems): `method` `offset` (`by`), `codon` (`exons`, `strand`, `table`), `segments`
  (a `segments` table: `from`, `to`, `length` a run, `from + i ↦ to + i`, or `to − i` with `strand` `-`; runs apart on
  `from`, each at least a position; many-to-one on `to` allowed: a fusion onto its part, EC-20) and `structure` (a
  sequence onto a unit or the entity's molecule, SIFTS in abstract form: `segments` with a `provenance` word a run,
  `sifts`, `alignment`, `author`; and a `status` table, `start`, `end` on `to` and `conflict` or `unobserved`: the rest
  of a run paired, what no run holds unpaired; its runs apart on `to` too: a residue of the structure is one of the
  sequence). A param another method takes, or one missing, is `seq.lang.map.params`; bad runs or status rows
  `seq.lang.map.segments`. Any map's `priority` (an integer, 0 when absent, not filled in) ranks it among maps joining
  the same systems (Resolve, Paths: priorities sorted weakest first, compared in turn). Why `unpaired` is not written:
  it is what no run holds, so it cannot disagree with the runs.
- **A section's `via`** (a map, or a list): for that section's paths (its follow, its `direction: { along }`, its
  layers' data, what is projected onto it) the named maps' rivals are left out (Resolve, Paths); refs checked as
  `pieces`' are (`seq.lang.ref.target` at the item). Links carry none: where they land is the sections'. Why per use: a
  figure comparing SIFTS with an alignment shows both, a section each.
- **A source named by a host** (`ref`): a host's name for data with no file (an edited or predicted model), read by a
  host's adapter only. Beside a `uri` it is portable (a reader without the host opens the `uri`); alone it is allowed
  and said once (`seq.lang.source.host_only`, info, EC-185); beside an inline `value` it is `seq.lang.source.content`
  (inline data is never a host's). Why: the same spec opens with the host and without it.
- **A values channel** (`values.field`): with a `source`, the column of its values read (`plddt`, `b_factor`); the
  source's default value when absent; without a source `seq.lang.values.content`. Why: one source, one open and one
  parse serve every channel.
- **Navigators** (`views/<view>/navigators/<id>`, the `navigators` container's id is `navigators`): a `navigator` node
  is a part over a section's axis, its rows or both, placed by the host: `of` (a section or a list of them, refs),
  `axes` (`positions`, `rows`, `both`), `content` (`axis`, `tracks`, `bands`, `rows`, or a picture's `<id>:<name>`, its
  params plain beside these: `extensionParam` `content`), `tracks` (refs), `bands` (a `ranges` ref with a `stain`
  field), `system` (a sequence: a chromosome under a section on a region), `place` (`top`, `bottom`, `left`, `right`: a
  hint), `size` (px across, or `[width, height]`), `hidden`. Absent params are the form's: the builder's four helpers
  (`stripNavigator`, `ideogramNavigator`, `overviewNavigator`, `miniatureNavigator`) write them. The view's
  `export.navigators` (`omit`, `include`) says whether an export draws them. `content: bands` with no `bands` is
  `seq.lang.navigator.bands`. Why a node: a spec carries its navigators to another reader and an export can draw them;
  why not a section: it has no axis of its own to scroll, its window is a section's viewport.
- **Every child of the spec has an id**: each kind's ids are `required` in the description (a `layer`'s too), and the
  language's check `seq.lang.id.required` covers what the description cannot, an extension's kind. The bodies of slots
  are no children of the spec (a stored patch's ops have no ids). Why: every node is addressable, so hiding a layer is a
  one-key patch, and `repr/patch` can insert, remove and move under every parent.
- **Positions** are 0-based, ranges half-open. A range with `start > end` wraps the origin where its sequence is
  `cyclic` and is an error elsewhere; a section's `range` follows the same rule. Strands are `+` or `-`. Exons of a
  codon map are in genomic order and do not overlap (`strand` says which way the protein runs); on a cyclic gene the
  last exon may cross the origin (`end < start`, ending at or before the first exon's start, EC-11). Why: one convention
  for every coordinate the language writes.
- **Systems** a data reference takes (`ranges.target`, `values.target`, `pairs.a`/`b`, `grid.x`/`y`, `map.from`/`to`,
  `block.of`): a sequence, a molecule (its residues) or a unit; `section.of` a complex too (Molecules and complexes).
  `pairs.a`/`b`, `ranges.target` and `map.to` also take an alignment, meaning its columns system (EC-48's "an alignment
  its columns"): a family's consensus pairs (Stockholm's `SS_cons`) drawn over its rows, a chain mapped onto the columns
  through the seed row it is closest to (a `segments` map, a run a stretch of the row with no gap: a stopgap until the
  design's `alignment` map kind, the gapped row itself, is built; TODO.md). An inline alignment's width bounds their
  ends and ranges (`seq.lang.pairs.bounds`, `seq.lang.ranges.bounds`; a change to its rows checks them again). Why these
  four: they are what a family's annotation and a structure's link to it name; `map.from`, `values`, `grid` and
  `block.of` wait for a use (a map from the columns is the same map read back).
- **Defaults in params**: a codon map's `table` is the NCBI genetic code, 1 when absent; a sequence's `name` is the
  record its source knows it by, its id when absent. Neither is filled in by normalization, so a spec that leaves them
  out hashes as it did.
- **Gate order of `checkSeqSpec`**: (1) the version: a newer major is `seq.lang.version.unsupported` alone, since this
  version's description says nothing of a newer spec; (2) the description's validation with normalization (`repr.*`,
  columns typed, so a spec read from JSON is checked as one built); (3) the language's checks (`seq.lang.*`), only when
  step 2 found no error, so they read a valid, normalized tree. Why: each gate assumes what the one before settled.
  **Version-aware**: a spec of a newer minor of this major reads an unknown kind (`repr.schema.kind.unknown`) as a
  warning, the node kept and not drawn, the rest of the spec read as usual (an older reader draws what it knows, as for
  an extension's kind, EC-235); at this version's own minor or an older one it stays an error, and a newer major is
  refused before. Why: a newer minor only adds, so what it adds is not a mistake of the writer.
- **What the checks cover**: one of two params (`letters` or `source`, `rows` or `source`, `values` or `source`, `uri`
  or `value`), an `index` only for a file, letters of the alphabet (protein `A`–`Z` and `a`–`z`, `*`, `-`; DNA the IUPAC
  codes and `-`, either case; RNA the same with `U` for `T`: a letter outside is an error, since every reader of letters
  assumes its alphabet), row intervals, bounds and strands (the issue's path carries the row), what a map method needs,
  exons, a codon map's alphabets, section ranges, that a reference names a node of a kind its param takes, that a
  layer's data is what its type draws (reported once: a kind the param does not take is the reference's issue alone; a
  template's layer without data draws each instance's node), that a template's `source` names a source, that `follow`
  chains end. Extents are checked where the letters are inline.
- **Patches** are `@molstar/core/repr/patch`'s, applied with `SeqLanguage`: its conformance suite runs over the core's
  cases and Seq's own (a layer hidden, a track moved with a section's `follow` following a rename, a dangling ref
  refused, a layer without an id refused; with the checks of a change and the slots, a `seq.lang` refusal, a story step
  following a rename and counting in link integrity, a step with a base refused), and a 10-op patch on the p53 spec,
  applied and diffed back, is held under 1 ms in the heavy lane (`_test/patches.test.ts`). The slots' languages are
  `SeqValidateOptions` (`seqLanguages`: the stored patches' `seq.patch`), which validation, the builder and `applyPatch`
  take.
- **Checks of a change** (`check-changes.ts`, `checkSeqChanges`, `SeqPatchValidator`; their own entry,
  `@molstar/seq-core/lang/changes`, so reading a spec carries no editing and its persistent maps): the `seq.lang.*`
  checks as `repr/patch`'s validator, on what a patch's `Changes` reach: the nodes it made, set or moved; what names
  them, or named any node of a subtree it removed or moved away (walked in the old root); on through the user refs that
  name those, and through a ref with segments after it (`/refs/p/x` where `/refs/p` names a prefix of the node, at most
  the ref depth deep); a template's layers under a track whose params changed; a sequence's numberings when it changed;
  the sections and refs of a chain a changed one closes; a molecule's links (counted against its residues); a unit's
  numberings, what names it and its complex's links, also when it is reached through its molecule; and the links of a
  complex a unit left (removed or renamed: links name units by id, not by reference). What names what is a reverse index
  of the spec's references (a persistent set of referring nodes by the id run they name), built once a spec and derived
  from the last revision's along its changes. The same checks on the same nodes before the change are taken away, by
  code, node (through moves) and place in the node. Why: a patch is refused only for what it introduced (an error
  already there never blocks an edit beside it), and the cost follows the change, not the spec. Held by tests that
  compare it with the whole check's difference, patch by patch, along a chain of revisions and over seeded random
  patches of ref chains; and in the heavy lane, at 16,000 layers, the first check after a load and a fan-out to every
  node no worse than the whole check, a one-node edit a small part of it.
- **What an issue says**: as the description's (core `repr` schema.md, Validation): the address, letter, range or count
  written, and what it was held against (`The range [1, 10) is past its 4 positions`). A reference that names nothing
  gives the nearest sibling, looked for among 100 at most. Letters with no `alphabet` are the alphabet's issue alone.
- **Bounds** (`bounds.ts`, `SpecBounds`, `DefaultSpecBounds`; the core's `bounds` item, `SeqCoreConfig.bounds`): a spec
  comes from a URL, a link or an agent, so what it sizes is refused with a coded issue before the work starts.
  `checkSpecBounds` is the first gate of `checkSeqSpec`, before the version and the description: one iterative walk (a
  20,000-deep spec costs no stack) that allocates no tree and stops at the first bound the whole spec cannot pass.
  `maxBytes` (64 MB: strings by length, numbers 8 bytes, columns by their bytes: `seq.lang.bound.size`), `maxDepth` (256
  levels of nodes and of the values nested in params: `seq.lang.bound.depth`), `maxQueryDepth` (64 nested forms in an
  address string: `seq.lang.bound.query_depth`) and `maxColumnLength` (2^31 − 1: `seq.lang.bound.column`); a spec past
  size or depth gets that issue alone, one past the others the first place of each. The issues kept are bounded as they
  are reported (`IssueCaps`): the first `maxPlaces` (10) of a code, at most `maxNodeIssues` (100) a node, the rest
  counted in one `seq.lang.bound.issues` warning a code (`BoundIssues`; a patch's check keeps what it introduced the
  same way, after taking away what was there). The walk reads a node's children, params, `custom` data and `args` alike
  as values (no query depth in `custom`, the extension's) and charges a fixed overhead (8 bytes) for each node, record,
  array, key and element before it pushes or visits them, so a million empty records cost what they say; a node that is
  no record with a kind, or a `children` that is no list, is `seq.lang.bound.shape` (refused, never thrown on). A
  patch's check refuses the same nesting: `checkSeqChanges` walks the subtrees a change made or moved (to the depth the
  address already has) and the params it set, with `checkSubtreeDepth`, before it reads anything else (a subtree too
  deep to walk is refused alone); `seqPatchValidator(bounds)` is the validator with a composition's bounds, and
  `seqBoundsValidator(bounds)` the bounds alone (a preview, a story step). Its size bound is per patch: the bytes of
  what it makes and of the keys of `params` or `custom` it sets (only those keys are walked) against `maxBytes`; a moved
  subtree is walked for depth, not counted. Why: one rule for the two consumers, and the cost of the incremental check
  stays the change's. The table's other rows: nested sources are `maxNestedDepth` (Resolve), a column's length and a
  block's values the data's (Data, Tables) and an archive's the archive's (Data, Archives); regular expressions in
  search are the search's (Search, Regular expressions; Search, Bounds).
- **The theme slots** are the `seq.theme` sublanguage ("Themes"); a query in a layer's `data` waits for its sublanguage
  (TODO).
- **A source's transform** (its params besides `format`, `uri`, `index`, `value`, `assembly`): what the file's columns
  mean, written once beside its location, every one optional (Data, Records): `fields` (a role or any other field of the
  ranges, by column name or dotted path), `records` (the path to the records), `shape` (`records`, absent, or `matrix`:
  an array of arrays a grid reads whole as its values, found by `records`; a param because the format cannot say which a
  document is, and a matrix is no record form), `letters` (the path to the letters of the source's own system), `system`
  (its name; absent, the source node's id), `base` (`0` or `1`; absent, `1` for a file, `0` inline), `ends`
  (`inclusive`, `exclusive`; absent, `inclusive` for a file, `exclusive` inline), `types` (a field's type: `int32`,
  `float32`, `float64`, `category`, `string`), `attribution` and `licence` (carried, not read). Why on the source, not
  the reading node: the conventions are the file's whoever reads it, the store keys entries by source, and several
  readers of one file share one open; an edit of the transform is a patch of the source, which reopens it in place (one
  undo step, no side-by-side preview).

### Groups of tracks

`lang/group-language.ts`: a `group` is a section's child holding tracks (`TrackParents`: a track's parent a section or a
group), one level deep. Why a tree over a membership param: the order is the spec's and the membership where the track
is, one place to read and edit; the price is that a track moved in or out of a group changes its address
(`/views/v/<section>/<group>/<track>`).

- **A group's params**: `label` (its id when absent), `collapsed` (false: the opening state; the viewer's folds are
  session state after, viewer › ViewModel), `hidden` (false: it and its tracks not drawn; its tracks keep their own
  `hidden`), `summary` (`auto` when absent: its tracks' layers in their summary forms; `none`: the header alone; or the
  id of one of its tracks, a `ref` resolved `in` the group, drawn only while folded).
- **One level**: a group in a group is `repr.schema.parent.invalid`, as any parent the description refuses. Why: no
  example needs nesting, and the header, cursor and summary rules stay one level; `group.parents` gaining `group` later
  is additive.
- **`seq.lang.group.summary`** (error): a `summary` naming no track of the group (another parent's, or none).
- **A section's `summary`** (`auto` when absent): the track its folded line draws, named by its id (a group's by
  `<group>/<track>`), shown open as any track (Render, Track groups, A folded section). **`seq.lang.section.summary`**
  (error): naming no track of the section. Why the section's own param and not a group's `summary`: a group's names a
  track of its own drawn only while folded; a section's names one of its tracks, drawn open too.
- **`seq.lang.version.kind`** (warning, once a kind): a group in a spec whose `version` is older than `0.11.0`: a reader
  of that version flattens it (`FlattenedKinds`, EC-244).
- **The builder**: `section.group(id, params, body)` gives a `GroupBuilder` whose `track(...)` is a section's.

### Molecules and complexes

`lang/molecule-language.ts` (the kinds), `lang/check-molecules.ts` (their checks). Seq\* holds pointers and labels,
never chemistry: a component code, a SMILES, a GlyTouCan id are strings it matches and shows.

- **A sequence's `modified`**: a sparse table (`position` in order, `component`, `length` 1 when absent) of the
  positions whose component is not their letter's standard one; a position not listed has its letter's standard
  component. The letter is the parent's (MSE `M`, PSU `U`), `X` or `N` where there is none. Several rows at one position
  are alternatives (microheterogeneity), the first giving the letter; a component of `length` > 1 stands for several
  parents (CRO for T, Y, G) over their letters. Checks: positions in order (`seq.lang.modified.order`), within the
  inline letters with their length (`seq.lang.modified.bounds`), a length of at least 1 stopping before the next row's
  position (`seq.lang.modified.length`). Why sparse: a protein of 300 residues has a handful of modified ones; why the
  parent's letter: search, alignment, schemes and translation read letters, and the component changes no arithmetic.
- **A `molecule`** (under `data`): what is not a linear polymer of letters (a ligand, an ion, a glycan, a drug). Its
  positions are its `residues` (a component code each, a category column) or its `source`'s
  (`seq.lang.molecule.content`: one of them); its `atoms` optional, beside inline residues (`residue` non-decreasing and
  a position of the residues, `seq.lang.molecule.atoms`; `name`, `element`; heavy atoms only, a hydrogen is
  `seq.lang.molecule.hydrogen`, EC-64); its `class` an open word (`branched`, `ligand`, `ion`, `water`; `ligand` when
  absent); its `name`; its `identifiers` (`namespace` an open lowercase word, `seq.lang.molecule.identifier`; `value`
  matched exactly). Two systems: `<molecule>` (its residues) and `<molecule>/(atoms)`. A molecule with no identifier is
  valid (an unknown ligand). Why a kind and not a sequence: a sequence's arithmetic (alphabets, schemes, codons,
  aligners) does not apply, and folding both into one kind makes every reader of letters check a flag; why no hydrogens:
  they are often absent or model-dependent, so lengths and per-atom data would not line up across entries.
- **Compounds** (`/data/compounds/<code>`, the `compounds` container's id is `compounds`): a `compound` describes a
  component, its id the code (`name`, `parents` a list of codes, `class` the CCD's `type` word, `identifiers`). A code
  needs no node. Why a container: a compound is reference data, not a system, and its codes collide with the writer's
  ids of systems.
- **A `complex`** (under `data`, `name`): units shown together, in order, with the links between them; it adds no
  arithmetic. **A `unit`** (under a complex): an instance of a sequence or a molecule (`of`), its `range` on it (never
  wrapping, within it: `seq.lang.unit.range`, EC-13; all of it when absent), its `observed` runs (`start`, `end`, in
  order within its positions: `seq.lang.unit.observed`), `chain` (`label_asym_id`), `auth_chain`, `operator`
  (MolViewSpec's `instance_id`), `label`, `group` (a BIRD/PRD instance); its `numbering` children (`auth`) label its own
  positions. A unit is a system whose position i is its molecule's `range[0] + i` (Queries, Numberings and labels; the
  paths' unit steps); its built-in `index` and `ordinal` count its own positions, a declared numbering of its molecule
  is shifted to it. Units of one complex with equal `of` and `range` are copies, derived, never declared (EC-65).
- **Links** are a `pairs` child of a complex (between its units: `a_unit`, `b_unit` the units' ids, each end on its
  unit's positions) or of a molecule (between its residues); a child names no `a` or `b`, its parent is both
  (`seq.lang.link.target`); unit columns only under a complex, each end naming a unit of it (`seq.lang.link.unit`) and
  lying within it (`seq.lang.link.bounds`), each end one position (`seq.lang.link.position`: a link joins an atom of
  each; a site or contact of several positions is a pairs node under `data`); `type` (`covalent`, `disulfide`,
  `glycosidic`, `metal`, any word), `a_atom`, `b_atom`, `order`, `occupancy` (0 to 1, NaN 1: `seq.lang.link.occupancy`).
  Both ends on one unit is allowed (a disulfide in a chain); glycoforms and stochastic conjugation are several rows with
  occupancies. Why a `pairs` node: one shape for links and contacts, drawn by the pairs layer; never a map, so a
  glycan's selection never selects its site.
- **Views of them**: `section.of` takes a complex (a block a unit), `section.classes` the classes shown in order
  (`polymer` a sequence's units, else a molecule's class; `[polymer, branched, ligand, ion]` when absent: water left
  out); `block.form` (`whole`, `residues`, `atoms`; `whole` for a molecule or a unit of one, `residues` for a sequence
  or a unit of one, when absent; `atoms` on a system without them is `seq.lang.molecule.form`, a unit read through its
  molecule, a molecule from a source not judged); a `letters` layer's `modified` (`mark`, `code`, `tint`, `none`; `mark`
  when absent); a `ranges` layer takes `pairs` data (each end a mark at its site). What they draw is Render's.
- **Shared with dynamic nodes**: `checkDataNode` runs a molecule's and a sequence's `modified` checks and a pairs node's
  link checks (`DataNodeTargets.parent`), so a host's molecule is held to the spec's rules; `checkUnit` and `checkLinks`
  take what they read as arguments, for the overlay's complexes.

| Item                   | Default                                                                             | Why the default; the alternatives                                                        |
| ---------------------- | ----------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------- |
| `block.form`           | `whole` for a molecule or a unit of one, `residues` for a sequence or a unit of one | a molecule reads at the fit view; one rule for every non-polymer; `residues`, `atoms`    |
| `section.classes`      | `[polymer, branched, ligand, ion]`                                                  | Mol\*'s and MVS's order (EC-101); waters say nothing on an axis; any list, `water` added |
| `copies`               | `merge`                                                                             | unchanged; `each` (poses: the builder's for a pose set)                                  |
| `modified` (`letters`) | `mark`                                                                              | a modified residue drawn as its parent alone hides it; `code`, `tint`, `none`            |
| `code` (`letters`)     | `auto`                                                                              | the component's code where three letters have room; `one`, `three`                       |
| `class` (`molecule`)   | `ligand`                                                                            | the commonest non-polymer; `branched`, `ion`, `water`, any word                          |
| identifier namespaces  | open words                                                                          | a host's registry ids are pointers too; the documented vocabulary                        |
| `ref` (`source`)       | absent                                                                              | portable by `uri`; a host's name for data with no file                                   |
| `field` (`values`)     | the source's default value                                                          | one source, many channels                                                                |
| hydrogens in `atoms`   | refused (fixed)                                                                     | lengths and per-atom data line up across entries (EC-64)                                 |

### Assemblies

- **The kind** (`/data/<id>`, `assembly`): a genome's sequences, named and ordered, a system each, derived as a
  complex's units are (Resolve, Assemblies). Params: `name` (its accession or name, `GRCh38`, EC-187) and `aliases`
  (`hg38`), what `source.assembly` is checked against; `source` (a source listing its sequences with their lengths: a
  `chrom-sizes` table, a FASTA read whole, a host's adapter) and `sequences` (inline: `name`, `length`, `aliases` a list
  a row, `cyclic`), one or both (`seq.lang.assembly.content`); `alias_source` (a chromAlias-like table) and `names` (its
  column printed; with `alias_source` only); `alphabet` (`dna` when absent); `order` (`natural` when absent, `length`,
  `source`, or a list of names first); `include` (names and patterns `^…`, or `{ names, min_length }`; every sequence
  when absent); `match` (`chr` when absent: a leading `chr` added or dropped; `exact`). A `sequence` child overrides the
  derived one its `name` (else its id) is, through the names rule: `cyclic`, `label`, `alphabet` (the assembly's when
  absent, so `seq.lang.sequence.alphabet` applies under `data` only); its own `letters` or `source` is refused
  (`seq.lang.sequence.content`: its letters are the assembly's source's). Why a kind: a genome's hundreds of sequences
  written as nodes is a manifest by hand.
- **Over an assembly**: `ranges.target`, `values.target`, `pairs.a`/`b`, `grid.x`/`y`, `matrix.target`, `map.from`/`to`
  and `navigator.system` may name one; a row is on the sequence its `target` field names (Resolve). Inline rows of two
  ends or axes name theirs in columns parallel to a segments map's `from_name`/`to_name`: a pairs row's `a_name` and
  `b_name`, a grid value's `x_name` and `y_name` (a sequence pair's values x-major as one grid's, pairs joined), a
  matrix item's `name` (a sequence's items its positions in order, as one matrix's, sequences joined), a `values` node's
  `name`, one a value (a sequence's values its positions in order from its start, as one sequence's; why a name a value
  and not the sequences joined in the assembly's order: an `order` and an `include` are the figure's, and a value's
  sequence must not move when either does); each required where its side names an assembly and refused elsewhere, one a
  row (`seq.lang.data.names`). Why columns, not one node a sequence: one file's rows over every chromosome stay one
  node, as a BEDPE or a map's runs. A section `of` an assembly, or a list of them (a group each, EC-210), has a block a
  derived sequence; its `include` (the assembly's grammar, within the assembly's own) keeps some
  (`seq.lang.section.include`, a warning, on a section of none). A block's `direction` (`section` when absent,
  `reversed`) and `scale` (1 when absent, positive: `seq.lang.block.scale`) are the figure's; a block child overrides a
  derived block by its `of` (the derived sequence's address), or by an id that is the sequence's name.
  `navigator.switch` (`none` when absent, `include`).
- **Bridges**: the `bridge` kind under a view (`a`, `b` two sections, `seq.lang.bridge.sides`; `label`, `height`, `lock`
  `none` or `px`, `hidden`; its children layers), read by the resolved view (Resolved view, Bridges); a `pairs` layer's
  data a segments `map` (a run a pair), anywhere; in a bridge the `shape` words `ribbon` and `line`.
- **Declared, read by later lanes** (a reader that lacks one says so by the existing issue, never silently):
  `pairs.source` and `grid.source` with `field` (one of `rows`/`values` and `source`: `seq.lang.pairs.content`,
  `seq.lang.grid.content`); the `matrix` kind (`target`, inline `values` or `codes` with `states`, or `source` and
  `field`: `seq.lang.matrix.content`) and the `matrix` layer type (its data a matrix); `map.source` (a `segments` map's
  runs from a pairs source, instead of `segments`: `seq.lang.map.params`; read: Resolve, Maps read by region); a grid
  section's `of_y` a rows system (an alignment's, a matrix's states: `<alignment>/(rows)`, `<matrix>/(states)`; read:
  Resolved view, Grids), `member_order`, `member_order_y` (the rows layer's order values; read); a source's `features`
  (`transcripts` when absent, `genes`, `rows`) and `samples`; BED's columns named by number through `fields`
  (`{ stain: '4' }`); the `line` word `gene`.

| Item                                                                       | Whose       | Default                                                   | Why the default; the alternatives                                           |
| -------------------------------------------------------------------------- | ----------- | --------------------------------------------------------- | --------------------------------------------------------------------------- |
| `assembly.name`, `aliases`, `source`, `sequences`, `alias_source`, `names` | spec params | — (`source` or `sequences`; every sequence with a length) | what the genome is (EC-186 to EC-189)                                       |
| `assembly.order`                                                           | spec param  | `natural` (numbers, X, Y, W, Z, M, MT, the rest)          | one genome draws in one order whatever the file; `length`, `source`, a list |
| `assembly.include`                                                         | spec param  | every sequence                                            | which contigs matter is the figure's; names, patterns, `{ min_length }`     |
| `assembly.match`                                                           | spec param  | `chr`                                                     | UCSC's and Ensembl's names differ by the prefix; `exact`                    |
| `section.of`                                                               | spec param  | —                                                         | a system, a complex, an assembly, or a list of assemblies                   |
| `section.include`                                                          | spec param  | every block of `of`                                       | the chromosome or pair a section shows                                      |
| `navigator.switch`                                                         | spec param  | `none`                                                    | a click centres; `include` sets the bound section's `include`               |
| `block.direction`                                                          | spec param  | `section`                                                 | the section reads one way unless told; `reversed`                           |
| `block.scale`                                                              | spec param  | 1                                                         | lengths true unless the figure says; any positive number, labelled          |
| the locus text (1-based inclusive, commas, longest name first)             | fixed       | —                                                         | the precedents' text, typed as readers know it                              |

### Extensions

- **Names**: an extension's name is `<id>:<name>` (`ExtensionNamePattern`), its id the namespace (`seq` reserved);
  built-ins keep bare names. `layer.type` is a word, a built-in's or an extension's (not an enum: a type this reader
  lacks, an extension's or a newer built-in's, is drawn as its fallback and said by the resolved view, never refused);
  `section.layout`, `view.layout`, `section.heights` and `navigator.content` take a built-in's name or `<id>:<name>`.
- **Built-in types declare their fallbacks** (`LayerTypes`, each entry a `fallback`): `secondary`, `variants`, `bands`
  and `pairs` `ranges`, `matrix` `values`, every other `none` (a reader without it draws none: an outline or a rows
  layer drawn as another type would read as data); the table is the one declaration, the renderer's built-ins are its
  names.
- **A layer's `fallback`**: the built-in type a reader without its type draws (its chain after it), or `none`. An
  extension's type without one is `seq.lang.layer.fallback` (warning) and read as `none`. Why the writer's and not the
  descriptor's: a reader without the extension knows nothing of it.
- **Params**: an extension's type takes plain params beside the built-in ones (`layer`'s `extensionParam` is `type`:
  `repr` keeps them unchecked; so does a given `fallback`, `fallbackParam`, for a newer built-in's params); on another's
  node an extension's param is a key in its namespace (`'<id>:<param>'`, e.g. a hypothetical `'rondo:label'` on a
  `bands` layer; no shipped extension writes one yet: `rondo`'s `bundle` is a plain param of its own `rondo:ribbons`),
  carried on any kind. Both are checked only where the extension is composed (`SeqExtension.check`). Why: a reader
  without the extension keeps them, so a spec prints, patches and diffs the same with and without it.
- **The spec's `extensions`**: a map of id to the least version written for (`{ rondo: '0.1' }`), written by the builder
  for the extensions it is given (`createSeqSpec({ extensions })`, at `major.minor`); read by the resolved view (Layer
  kinds).
- The language check leaves an extension's layer's data to the resolved view (`seq.view.layer.shape`): what the type
  reads is its descriptor's.

### Refs

`lang/refs.ts`: user-defined names for addresses (bookmarks, regions, sets).

- **A `ref`** sits in the `refs` container: `to` (an address, or a non-empty list of them: a set), `label`, `color` (a
  hex literal or `token:<name>`). Its address is `/refs/<id>`, and it stands wherever an address does: in commands and
  links, in other refs, as a prefix (`/refs/p53/(range :from 1 :to 9)` when the ref names `/data/p53`), as an operand of
  a form, and as a layer's `data` (one address; the resolved view and the checks follow it). Why one kind for a bookmark
  and a set: a bookmark is a ref, so adding one is a patch like any other.
- **Following** (`followRef`): the address's leading `/refs/<id>` is replaced by the ref's target, again until no ref
  leads it, the segments after it kept; a set is followed member by member. Refused, never guessed: a cycle, a chain
  past `DefaultRefDepth` (8) refs, a set or a subtree followed by more segments (they would apply to each member).
- **Checks** (`seq.lang.*`, warnings, so the rest of the spec opens): a ref whose address's leading ids, once the refs
  it starts with are followed, name no node (`ref.unresolved`; forms after them are a query's, and a node data makes
  waits for its data), a chain that comes back or runs past the bound (`ref.cycle`).
- **Adding one is one patch** (`addRefPatch`): an insert at the end of `refs`, or of the container with the ref in it,
  made against the root's revision. Refs follow moves and renames (`repr/patch`); a removal that would leave one
  dangling is refused unless allowed.
- **Not followed yet**: refs in data nodes' params (`target`, `from`, `to`, `source`) and a section's `of` and `follow`:
  a ref there names a node of kind `ref`, which the checks refuse (`seq.lang.ref.target`).

### Story steps

`snapshot` nodes in the `snapshots` container (`/snapshots/<id>`): `label`, and one of `patch`, a stored patch in
`seq.patch` (`patchLanguage(SeqLanguage)`, `SeqPatchLanguage`) with no `base`, and `state`, a full state (a `spec` node
of the language itself, its refs resolved inside it); neither or both is `seq.lang.snapshot.content`. Beside them:
`from` (a ref to the step a patch applies over: a delta), `keep` (`full` or `spec`, the encoder's form), `view` (the
view and each section's viewport as positions) and the timing (`duration`, `easing`, `linger`). What they mean is
Stories.

- **A step applies over whatever the spec is**: entering one is navigation, never an edit (the viewer's `SpecModel`).
  Why no base: a story is written once and shown over every later revision.
- **Its addresses are refs of the spec** (`repr/patch`'s stored-patch rule): a rename or a move rewrites them, and link
  integrity counts them. A sibling named by a `place` is not rewritten: such a step no longer applies after the rename,
  and is shown as not applying.
- The builder writes one with
  `b.snapshots.snapshot(id, { patch | state, label, from, keep, view, duration, easing, linger })` (a `Patch` or its
  node; a base throws).

### Tooltips

`tooltip` nodes under `views` (every view's) or a `view` (that view's), ids required (`lang/tooltip-language.ts`): which
words attach to which data, read the same by every reader; the application composes the card (the viewer's
`card-provider` entries). Why apart: the spec is portable, the card is the host's.

- **Tied to something rendered**: a tooltip answers only on marks a layer draws (an item, a range, a pair, a cell, a
  letter, a value bar, a bin of them); a position no layer marks gets none. No outline of its own: the mark's hover is
  the tooltip's.
- **Two ways to attach, one result**: by data, `on` a data node or a layer (its items' own fields, each item's text on
  its own marks); by range, `target` and a table, inline `rows` or a `source` under `data` (each row's text on every
  mark its location covers, in any layer of the view). An address `on` is a one-row table (MVS's `tooltip { text }` on a
  component). Both or neither is `seq.lang.tooltip.content`.
- **`schema`**: how a table's rows locate: `ranges` (absent: `start`, `end`, a `target` column naming the sequence over
  an assembly), `address` (an `address` column, forms relative to `target`), or MVS's schemas (`whole_structure` …
  `all_atomic`, `MvsSchemaColumns` in `resolve/tooltip-tables.ts`), each read as MVS reads it, a row's other columns
  ignored. An inline table off `ranges` or `address` is `seq.lang.tooltip.schema`; one whose columns are none its MVS
  schema locates by is said at resolve (`seq.resolve.tooltip.schema`: the columns load with the tooltips, Resolve,
  Tooltip tables). Why said: a guess reads a chain file as residues.
- **`field`, `text`, `label`, `format`**: `text` is an f-string (`@molstar/core/util/string-format`, MVS's
  `text_format`; `"{}"` when absent; the check reads its braces and names alone, `templateFields`: the formatter loads
  with the tooltips, and a format spec it refuses gives no text), `{}` reading `field` (`tooltip` when absent); a row
  with a field it names undefined or empty gives no text; a field the table lacks (inline rows, or a data node's inline
  items) is `seq.lang.tooltip.field` (a warning). `label` is the card row's label; `format` `markdown` (absent: inline,
  in the template only, values escaped) or `text`. A template past `SpecBounds.tooltipText` (1,000) or not an f-string
  is `seq.lang.tooltip.text`. An item's own `tooltip` field shows only when a tooltip names it (MVS's rule: a column is
  no promise to show it).
- **MVS mapped**: `tooltip_from_uri` is a `source` node (`format`, `uri`, `fields` from `field_remapping`) and a tooltip
  with `source`, `schema`, `field`, `text`; `tooltip_from_source` is `block` and `category` over the structure's own
  source. A CIF category is unavailable until the structure runtime reads categories (`seq.lang.tooltip.category`, info,
  said once).
- **`on` naming nothing** is `seq.lang.tooltip.on` (a warning: that row inert, the rest opens).
- **A view's `export.titles`**: `name` (absent) or `card`, what an exported item's `<title>` says.
- The builder writes them with `b.views.tooltip(id, params)` and `view.tooltip(id, params)`; `check()` reports a
  template field the table lacks.

## Language builder

`createSeqSpec(options)`: the way most specs are written; `build()` is the normalized tree, `check()` is `checkSeqSpec`
of it.

- **Handles are addresses, branded by kind**: `Address<'sequence'>` is the string `/data/p53` that says what it names.
  Every call that adds a node takes its id and returns its address, a `layer`'s too (`track.layer(id, params)`).
  Section, track and view builders carry their `address` and a `toString`, and stand where an address of their kind
  does. A sequence's numberings are written in its body: `b.data.sequence(id, params, (s) => s.numbering(id, params))`.
- **A reference param takes** a handle (or builder) of a kind its description allows, or an address written out (any
  string); a handle of another kind is a type error. Which params are references is read from the description, in the
  types and when the builder converts a handle to its address. Why: no list of param names to keep in step with the
  language.
- **Molecules and complexes**: `b.data.molecule(id, params, (m) => m.links(id, params))`,
  `b.data.complex(id, params, (c) => { c.unit(id, params, (u) => u.numbering(id, params)); c.links(id, params) })`
  (links' params are a pairs node's but `a` and `b`), `b.data.compound(id, params)` (the `compounds` container made with
  the first); `modified(rows)` and `identifiers(record or pairs)` write the tables from rows.
- **Genomes**: `b.data.assembly(id, params, (a) => a.sequence(id, override))`, `b.data.matrix`,
  `view.bridge(id, params, (br) => br.layer(…))`; and the helpers in their own module (`lang/genome-builder.ts`,
  exported from `lang`, so a writer that writes no genome bundles none of them): `assembly(name, sequences, extra)` (an
  assembly's params from rows), `genome(view, id, of, { include, layout, center, height, labels, bands })` (a section of
  the assemblies with a ruler in bases and, given bands, an ideogram navigator: spelled, never inferred) and
  `colinearBlocks(runs, of, { minLength })` (the blocks of `of` in the order of a map's runs read once: a block a run of
  at least `minLength`, 100 kb by default, shorter runs merged into the block before as their hull, `reversed` where a
  run is; explicit data, exported as drawn). Why a helper and not a block's `{ along }`: a map read by region would turn
  a block over as regions arrive.
- **Misuse** that types do not reach (an id twice under one parent, a malformed id) throws where it is written; the rest
  is found by `check`. Calls are recorded and replayed on the engine of `@molstar/core/repr/builder` at `build`.
- **Type tests** (`_test/types.test.ts`) mark wrong kinds and params with `@ts-expect-error`; they are checked by
  `tsc -p tsconfig.test.json`, which the package build does not run.
