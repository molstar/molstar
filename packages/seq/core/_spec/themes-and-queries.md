# @molstar/seq-core: themes, queries, addressing

Part of the specification indexed in [README.md](README.md).

## Themes

`theme/` (the entry `theme/index`) and `lang/theme-language.ts`: what a layer's channels show, as data. A channel slot
holds a value (a color, a number, a word) or a form of the `seq.theme` sublanguage; the layer type compiles it once a
layout per token table, held domains and the reader's substitution (`LayerChannels`, kept while they agree) to a
`Channel`: a constant, or `at(datum)` over a mark's datum (a field, its value, its letter, its extent).

- **Forms**: `uniform` (one value), `field` (a measure through a palette or a scale), `rules` (clauses tried in order,
  then a default), `scheme` (a registered scheme by name, its params overriding), `letters` (by letter). Palettes:
  `categorical` (values to colors; unlisted values `missing`, `others` or `hash`: FNV-1a over UTF-8 into the list),
  `direct` (the value is the color), `binned` (edges; a bin closed below, the last closed, or with `closed: above` a bin
  closed above, the first closed), `continuous` (stops interpolated in Oklab through a 256-entry table). Clauses: `eq`,
  `ne`, `lt`, `le`, `gt`, `ge`, `one-of`, `in`, `within`. Measures: `field`, `value`, `letter`, and the measures a host
  registers (a column's share, a reference row) offered only where registered. Why words for clauses: a kind is a word
  in the description.
- **`in` and `within`** read a mark's place (`render/theme-locations.ts`): the address is resolved as an overlay's is,
  on the layer's own system, or carried onto it by the static maps between the two; `in` where the two overlap, `within`
  where the mark lies inside. A mark has a place in `letters`, `ranges`, `variants`, `secondary`, `bands`, `logo` and
  `rows` (its column). `values`, `pairs`, `grid` and `matrix` have none; that, and rows still to be read or no path, is
  `seq.render.theme.measure` and the clause does not hold. Why: a place is said once, on its own sequence, and colors
  whatever stands there.
- **A layer with no color takes the next categorical color** (a ranges layer whose spec gives no `color`): the theme's
  `seq-cat-<n>` by its order in the view (`LayoutContext.colorIndex`), counted by what it shows: one data node shown in
  two sections (a ring and its detail) one color, a template's instances one, and over every ranges layer, coloured or
  not (a coloured one keeps its place unused); a spec's color always wins, and a layer's items stay one color. Why: one
  steel blue for every colourless layer reads as a placeholder (the defaults audit); counted over the coloured too, a
  layer's default never moves when another is coloured (or previewed).
- **Scales**: `linear`, `log`, `sqrt`; a `domain` with an open end follows the data in view, computed when the view
  settles and held while it does not (a `log` scale's open low end the smallest positive value in view, a tenth of its
  high end before any is held: zero has no place on it); `non_positive` on `log`: `missing` (no color, before any bin or
  end color) or `clamp` (the domain's low end) (`seq.render.scale.log`). A center (`mid`) makes a number's default
  palette the diverging one. A `scale` node (`/views/<id>`) is shared: every layer and channel naming it reads one
  domain, its open ends the union over them at settle (one relayout); a values layer's reference lines are part of what
  its open ends are computed from (Render, Layer types, `values`).
- **Palettes are Mol\*'s value palettes**, evaluated by `@molstar/core/util/color/value-palette-eval` (scale, mid,
  unlisted hash; the module without Mol\*'s named lists, which `value-palette` re-exports with them), converted both
  ways with MolViewSpec's palettes, their scale with them (`toMvsPalette`; `fromMvsPalette` and `fromMvsScale`: type,
  domain, center, `non_positive`, the colors past the ends). A palette closed above is written with its edges as they
  are: MolViewSpec's discrete palette is closed below, so a value on an inner edge reads one bin up there. Why: one
  palette model across Mol\*. A named list is one the schemes use (`NamedLists`: viridis, cividis, magma, blues, greens,
  greens-r (greens dark to light), rd-bu, okabe-ito, tableau10, category10) or a token list (ramp, diverging,
  categories); no other of Mol\*'s lists. Why: a spec reads the same wherever Seq\* runs, and a list added to Mol\* is
  not one here until named. Each is imported by its constant (`ColorListViridis`, …), never through `ColorLists`: a
  bundle ships those lists, none of Mol\*'s others.
- **Schemes** (`SchemeRegistry`, `builtInSchemes()`): residue schemes as data from core (Clustal X, Zappo, Taylor,
  hydrophobicity, helix, strand, turn, buried), nucleotide ones, ramps and categories (viridis, cividis, magma, blues,
  rd-bu, pLDDT's bands: AlphaFold DB's, closed above, `> 90` very high, `> 70` confident, `> 50` low, Okabe–Ito, Tableau
  10), secondary structure, Giemsa; each says its subject, the measures it needs, whether it is safe under the three
  color-vision deficiencies (checked: 0.06 Oklab apart under Machado 2009) and the safe one a reader's substitution
  draws instead (`theme.cvdSafe`). Every substitute is itself safe (a test over the registry): an unsafe protein scheme
  (`classes`, the default, included) substitutes to `classes-safe`, `classes`' groups on Okabe–Ito hues, the same in
  both tables. Why: the substitution must never draw an unsafe scheme. A scheme's literal colors are the light table's;
  the dark table's are derived (lightness mapped into the dark band, Oklab L 0.30–0.62, hue kept) unless it is safe as
  it is. The band is bounded by the ink: above about 0.62 neither ink reaches 4.5:1. Provenance is `theme/provenance`'s
  (`schemeProvenance`), read by a picker, never by drawing.
- **Column schemes** read the rows layer's measures (`share`, `identity`, `matches-reference`: Render, The rows layer):
  `clustal-x` (`share`), `percent-identity` (`identity` above 0.8, 0.6, 0.4 in three blues), `blosum62` (by
  `matches-reference`: a letter matching the reference row's; no substitution score yet), `espript` (EC-135: identical
  where every row of the column has the letter, gaps counted against it, `gaps: count` by default; similar where the
  letter's group holds at least `similarity`, 0.7, of the column; `mode: bw` black and grey, so it reads in print with
  no hue): rules forms over the measures, stated as an approximation of ESPript's score by groups. A scheme that does
  not fit the layer (another alphabet, a measure the layer does not register) draws the layer's default and says what it
  needs (`seq.render.theme.scheme`). Why: a column's conservation is a measure of the alignment, so the schemes stay
  data and the layer that holds the cells computes it once.
- **Colors as spelled** (`theme/spelling`: `parseColor`, `isColorSpelling`, `resolveColor`) need no color space: the
  spec reader's checks import them alone.
- **Legends** are data (`Legend`: swatches, a ramp with ticks placed by its scale (a log scale's decades, a center at
  the middle), steps, sizes on the channel's own scale (a radius's `sqrt`); the vocabulary listed, or the values painted
  where unlisted values are hashed: `seq.render.legend.unlisted`), merged when they say the same (two layers on one
  scale: one legend), and converted to Mol*'s legends. A letters form's swatches name their letters: a letters layer
  passes the letters it laid out (`painted`), so its key lists only those (an RNA's U, never its T; no gap swatch where
  there is no gap), then a color once; before any is drawn, every letter. **A layer's swatches are what it draws in view
  over all its strips** (`unionLegends`: a block's strip draws its own cells, a chain its letters and a chip its color,
  so each strip's swatches join, each (label, color) once, never the first strip's alone); a rules form lists its rules,
  then its `else`'s own letters (a scheme's groups, those drawn), and a molecule's chip no rule matched
  (`LettersLay.plain`) lists `otherwise` in the color it is drawn in. A view's legends (`viewLegends`) are its tracks'
  layers' and its sections' own layers' (a pairs layer's arcs and dots), titled by the track holding the layer (a
  letters layer by its own `label` or `title`, else "<track> letters": its key is a scheme, and the track's name alone
  reads as one category's), then its bridges' layers' (their ribbons), titled by the bridge's `label` and noting `width`
  (a ribbon's width is its aligned length) where a drawn ribbon's width is (an item's, never a bin's or a
  `shape: line`'s); after the merge, legends of one title but of different channels (a layer's colors and sizes) carry
  `qualifier` (the channel; `legendTitle`: "Variants (size)"), `title` staying the track's (the Mol* converter has no
  title and drops sizes). **A layer's `legend` param** (`auto`, the default; `none`) is the figure's say on its key:
  `viewLegends` skips a layer that says `none` (a constant color that says nothing), so the viewer's legends, the
  export's band and the Mol* legends follow; a legend two layers share stays while one of them keys it (the items of the
  `none` layer then no longer outline that entry on hover: the entry is the keyed layers'). Why the layer's: what a
  figure keys is the figure's (a spec's), where a key sits is the host's, and no session command hides one (language
  0.5.0). `Legend.hidden` lists the layers of `layers` the spec hides: never set by `viewLegends` (a hidden layer is not
  laid out, so it keys nothing here); `keepHiddenLegends(layout, view, shown, last, names)` puts a hidden layer's last
  legends back in their place, or a row of its name alone where it has none kept (the viewer's Legends: a layer's row
  keeps its place when hidden), the caller keeping `last` across settles. **A layer's name** (`layerName`, beside
  `hiddenTrackName`): its `label`, else its `title`, else its track's or bridge's label where it is the only layer there
  (a letters layer says its kind wherever it is, beside others too: "<label> letters", never doubled when the label ends
  with it), else its id (its type without one); a folded group's summary layer carries its member track's label (else
  "<group label> <type>") as its `label`, so its row, eye and hidden row never say `<layer>#summary`; every list of
  layers says it (a track header's menus, a legend's eye and title, a hidden layer's row: `viewLegends` and
  `keepHiddenLegends` both call it). Why one: two consumers naming one layer apart read as two layers.
- **Builder**: `theme.uniform|field|rules|scheme|letters|categorical|…` and `measure.*`; a layer's `field` form over an
  inline table's text column gets the column's values listed (the legend is the vocabulary); a `ranges` layer over a
  `category` column, a `variants` one over a `consequence` column and a `pairs` one over a `type` column default to a
  field form on it.
- **Checks** (`seq.lang.theme.*`): a form or palette that does not exist (`form`), a color that does not read (`color`),
  a channel a form cannot fill (`channel`), a field of the wrong type (`type`), stops out of order (`stops`), a scale
  that does not exist (`scale`), forms nested past `themeDepth` (4, `depth`).
- **Filters**: a theme never hides; a filter does. An item layer's `data` written as a query
  (`<annotation>/(except :of (item :<field> v))`) leaves out the rows its form rejects as the shared item reader reads
  them (`item` by `:id` or a field, a list param any of its values; `not`, `and`, `or`), compiled once a prepare
  (`compileRowFilter`); the track's header shows "n filtered", its `seq:filtered` state (Render, Track headers: a chip
  of `TrackLayout.header`, its `address` the filtered layer, hit `header-state`), laid out and drawn as every state. A
  form not read row by row filters nothing and is `seq.render.filter`. **One rule for the base and the filter**
  (`splitDataForms`, read by the layers and the viewer's `dataFilter` alike): a leading run of item forms (`and` and
  `or` of them too) is the track's base (`<annotation>/(item :category Domain)`; `ResolvedLayer.data.base`,
  `LayerSource.base`): its rejected rows are left out and not counted as filtered; a trailing `(not …)` is the user's
  (`data.filter`) and counted. Why: one read of a file serves a layer a feature type, and the chip counts what the user
  hid, not what the track is. A lone form of another kind stays the filter (and is `seq.render.filter` when no row reads
  it); any other mix of forms is `seq.render.filter` too (`data.unread`), every row drawn. Density tables take neither
  the base nor the wrap: they are counts of what a source served.

## Issues

`seq.lang.*` codes (`LangIssues`, and `BoundIssues`, `seq.lang.bound.*`, the bounds'), each with a severity, a
description and a hint; a test fails on a code a source uses and the catalog lacks, and on one cataloged and never used,
and a misuse for each code is in `_test/lang.test.ts`. The namespaces are `repr.*` (the tree core's), `seq.lang.*`,
`seq.query.*`, and the later `seq.resolve.*`, `seq.source.*`, `seq.store.*`, `seq.view.*`, `seq.render.*`,
`seq.address.*`. An issue's `path` is the step path and its `address` the node's, where it has one.

## Queries

`src/query/` (`@molstar/seq-core/query`): locations, keys, the three result types, and the query forms as `repr` form
resolvers over a model of systems, numberings, annotations and structures; property access apart from the language
(Queries, Language; Properties). Forms and addresses are one language: a form is a segment of an address,
`/data/p53/(range :from 94 :to 292)`.

### Result types

- **Nodes** (exact addresses of spec nodes and of nodes data makes), **Keys** (keys of what data makes: an annotation's
  items, a structure's groups; the type was _Elements_, renamed by the author, 2026-11-20) and **Location** (positions
  on systems). A form gives one of them; they travel as `repr`'s `Named` (`{ kind: 'nodes' }`,
  `{ kind: 'other', type: 'keys' | 'location', value }`). A `Named` whose value lacks its type's shape is no query
  result (`fromNamed` checks it). Why: a hover, a click and a layer each hold the type they act on, and no form guesses
  a conversion.
- **Conversions are forms**: `(extent :of <keys>)` gives a Location, `(items :overlapping <location>)` Keys. A form
  given another type is `seq.query.form.type`.
- **Pairs answer `items`**: a pairs annotation is queried as its items, a pair one item with a row per end, each row on
  its own system (`QueryItem.system`; a ranges row's is its annotation's `target`): `(items :overlapping <location>)`
  gives the pairs with an end in the location, on either system; `(item :type …)` reads a pair's fields (`type`,
  `label`, its other columns); `extent` and a result's location cover both ends. Why: a host asks which pairs touch a
  range (the viewer's `linkedPairs`). A location part on neither target is read against the rows' systems before it is
  said unreachable.
- **An end without a strand** (`.` in BEDPE) is held unknown (`strandKnown` false), never read as `+`: a card says it as
  `.`, and a rule over strands (reversed, same) does not count it. Why: a contact file's ends are often unstranded, and
  reading them as `+` called half the links reversed.

### Location

- `{ parts: { system, ranges: Int32Array }[], rects: { a: part, b: part }[] }`: one part per system (sorted by address),
  its ranges sorted, merged (adjacent ones too), half-open `[start, end)` index pairs, none empty; a cyclic system's
  wrapped range is two ranges. Rects pair two parts (two axes), sorted, each once.
- **A value**: built normalized (`location`), frozen, never mutated. Equality is structural (`locationsEqual`): equal
  parts and an equal list of rects. Rects are never merged, so two rects covering the cells of one are another value.
  `hashLocation` is equal for equal Locations, cached per value.
- **Positions are int32**: `normalizeRanges` throws on an end that is not an int32 integer (a programmer error, never a
  wrap); the forms check data first and report `seq.query.position.invalid`.
- **Set operations** per system: union, intersection, subtraction. Rects intersect side by side over the same two
  systems; **rects subtract** rects over the same two systems: `A × B` less `C × D` is `(A − C) × B` and
  `(A ∩ C) × (B − D)` (at most two rects, their sides of several ranges; four with one range a side), so the cells stay
  exact and a rect selection's Alt+drag is a Location; rects never merge and parts never subtract rects. A rect's
  complement is refused (`seq.query.form.unsupported`).
- **Overlap** of an item `[start, end)`: a boundary (zero length) at `p` overlaps `[s, e)` when `s ≤ p < e`; one at the
  system's end (`p = length`) overlaps a range ending there, so `(all)` holds it. O(log n).

### Keys

- `{ owner, key }` (`Key`; `query/keys.ts`): the owner's canonical address and the data's own key, a string or a number.
  A number never equals a string (`1` is not `"1"`), as in an address. Keys are sorted (owner, numbers before strings)
  and each once; compared and hashed as values.
- **Their extent** (`key-extent.ts`): an annotation's items by their ranges; a structure group's (`groups`) by its
  owner: a residues or atoms system's position, a complex's unit by its id, or its entity's units.

### Numberings and labels

- **Indices** are 0-based half-open inside; **labels** are inclusive names at the edge, converted once where a form is
  read.
- **Built-ins**: `index` (0-based) and `ordinal` (1-based), on every system; without `:numbering` a form reads
  `ordinal`. A declared numbering (a sequence's `numbering` child, Language, Numberings; `labelsNumbering`: an index of
  its labels built on first use, a label found by its spelling, else ignoring case, as the order of labels ignores it;
  no `snap`, so its positions are scanned) is looked up on the system, then on its molecule (`parent`, shifted by the
  unit's start, clipped to the unit): a unit's own beats its molecule's of the same id. Only a declared numbering is
  shifted: a unit's `index` and `ordinal` are its own (the ordinal 1 of a unit over `[2, 20)` is its molecule's ordinal
  3). Why: the author's numbering of a chain wins over the entity's. Not across a codon step: that waits for paths.
- **A label** is an integer with an optional suffix, letters (`94A`) or `.n` (`"100.1"`), or else a name. One total
  order: by integer; no suffix, then letters (shorter first, then alphabetic ignoring case), then `.n` by n; names after
  every number; spelling breaks the last ties. A `.n` label is written quoted: bare, `100.1` is the number 100.1 (the
  atoms' rule) and is refused with a hint to quote it; quoted, `"100.10"` and `"100.1"` are distinct labels. An integer
  outside int32 is refused (`seq.query.label.int32`). A repeated label names its first position.
- **Insertion codes**: `(at :label 94 :ins A)` is `94A`; `""`, `?`, `.` mean none; a code on a range, or on a label with
  a suffix, is `seq.query.label.insertion`.
- **Resolving a range**: each end is its label's position; a missing end snaps inward (a start to the first position
  whose label is at or after it, an end to the last at or before it, `seq.query.label.snapped`, info). Then one rule in
  index order for exact and snapped ends alike, never assuming labels rise with the index (IMGT): `from ≤ to` is the
  range; ends snapped past each other over positions with no label are empty (`seq.query.range.empty`); otherwise a
  cyclic system wraps as two ranges short of a whole lap (`seq.query.range.lap`), and any other is
  `seq.query.range.backwards`. A missing `:from` or `:to` is the system's own end.
- **Bounded label work**: a numbering may answer `snap` and `nearest` itself (`index` and `ordinal` do, in O(1));
  otherwise the positions are scanned, each a visit (signal, deadline). A hint lists the labels nearest an unknown one,
  kept a few at a time (no list of every label), and none past `HintScanLimit` positions.

### Forms

| Form                                                                        | Prefix                               | Result                                                                                                          |
| --------------------------------------------------------------------------- | ------------------------------------ | --------------------------------------------------------------------------------------------------------------- |
| `(range :from l :to l :numbering n)`                                        | systems                              | Location                                                                                                        |
| `(at :label l :ins c :numbering n)`                                         | systems                              | Location (one position)                                                                                         |
| `(all)`                                                                     | systems                              | Location                                                                                                        |
| `(rect :a <location> :b <location>)`                                        | as its sides need                    | Location (one rect; each side one system; sides never wrap, `seq.query.range.wrap`)                             |
| `(row :key k)`, `(row :key [k …])`                                          | alignments                           | Location: the rows by key (label), positions of its rows system (`seq.query.row.unknown`, `.pending`): a side   |
| `(item :id k)`, `(item :<field> v …)`                                       | annotations                          | Keys (every param matches; a list param matches any of its atoms; a field the annotations lack is an issue)     |
| `(items :overlapping <location>)`                                           | annotations                          | Keys (every item without `:overlapping`)                                                                        |
| `(node :key k)`                                                             | nodes                                | Nodes, addressed by the form itself (`/data/1tup/(node :key T1)`), so location forms may follow a node          |
| `(chain :id A :operator 1_555)`, `(chain :auth B)`                          | a complex                            | Nodes: its units by chain, operator and author chain, each by its id; elsewhere a chain data makes, by the form |
| `(molecule :identifier "ccd:ATP")`, `:class ligand`, `:entity 3`            | `data`, a complex                    | Nodes: molecules (a complex's: its units', by their entity)                                                     |
| `(atoms)`                                                                   | a molecule, a unit                   | Nodes: its atoms system, `<system>/(atoms)`                                                                     |
| `(sequence :name n)`                                                        | an assembly                          | Nodes: its derived sequence by any name or alias, addressed by the form with its printed name (EC-200)          |
| `(locus :text "chr17:7,668,402-7,687,550")`                                 | an assembly, a section of assemblies | Location: `name`, `name:p` or `name:a-b` (1-based, inclusive, commas), the name longest first                   |
| `(block :name n)`                                                           | a section of assemblies              | Location: the derived block's sequence, whole                                                                   |
| `(elements <items>)`                                                        | structures (Language)                | Location: the schema selection, residues or atoms by its finest field                                           |
| `(groups :residue-test p … :by level)`                                      | structures                           | Keys: a key a group                                                                                             |
| `(filter :test p)`                                                          | a Location, Keys, nodes              | the prefix's type, a subset                                                                                     |
| `(expand :to residue \| unit \| molecule)`, `(linked :via <pairs> :type w)` | a Location, Keys                     | Location                                                                                                        |
| `(extent :of <keys>)`                                                       | any                                  | Location                                                                                                        |
| `(merge :of […])`, `(intersect :of […])`, `(except :of [a b …])`            | any                                  | the operands' one type                                                                                          |

- **Combinators take `:of`** (`query/combinators.ts`), renamed from `or`, `and`, `not` (the author, 2026-11-20,
  "Rename"; MolQL's names, `and`, `or`, `not` being predicate logic): `merge` and `intersect` a list; `except` its first
  operand less the others, and with one operand (alone or a list of one) the complement within what the prefix names:
  its systems' positions, its annotations' items, its nodes' children with ids. Dynamic nodes are not in that universe
  yet. A rect has no complement; `(except :of [<rect> <rect>])` is a rect less a rect, exact (Location). Operands of
  different types are `seq.query.form.type`. A layer's data filter is a trailing `(except :of …)` (Themes, Filters).
- **The genome forms** (`sequence`, `locus`, `block`; `query/genome-forms.ts`) are loaded the first time a query names
  one or a spec holds an assembly (`loadGenomeForms`; `query/genome-door.ts` the door): until then, and while their
  assembly's source has not opened (`QueryModel.assemblySequence` answers `pending`), the form waits (incomplete, its
  address `waiting`), never unknown. A name no sequence has is `seq.query.locus.name`, said whole: a locus reads a
  position only after a known name (`HLA-A*01:01:01:02` is one unknown name, not `HLA-A*01:01:01` at 2); positions that
  do not parse `seq.query.position.invalid`; a range past the sequence is clamped to it. A bare number as a name is
  `seq.query.form.param` (the reader made `01` the number 1, its text lost: quote it); `(block :name …)` under a section
  not of assemblies is `seq.query.form.prefix`. Why a form: a link, a bookmark and a host's box carry the text the
  reader typed; it prints as the canonical `(sequence :name …)` and range.
- **`row`** reads the model's `row(rows, key)`: an inline alignment's labels, else a source's rows the query model holds
  (Overlay); while `rowsPending(rows)` the form waits over the whole rows system (`seq.query.row.pending`, the address
  `waiting`); a key no held row has is `seq.query.row.unknown`.
- **`item` by `:id`**: an integer finds the text id of its digits and the row keyed by it; text finds text only
  ([data.md](data.md) "Data", Long integers).
- **Operands**: a nested form is evaluated against the same prefix (its resolver, else `repr`'s child selection;
  `query/evaluate.ts`); an address from the root. The location of `items :overlapping` is evaluated against the
  annotations' targets; a part on a system no target is reports `seq.query.location.unreachable` (projection is not
  built), a rect is refused. An operand naming a ref is refused (`seq.query.ref.unresolved`): addressing follows refs
  before the forms read an address (Addressing; `:via` is an operand too), so only a caller of `evaluateQuery` itself
  meets it.
- **Composition** (MolQL's, monadic; decided by the author, 2026-11-20): a form maps over every element its prefix
  yields (nodes, a Location, Keys read as their extents) and concatenates what each gives; a prefix element with nothing
  to give (a unit with no atoms, a complex with no such chain) yields nothing, said by a warning, never a failure of the
  whole query. A prefix of the wrong type is still `seq.query.form.prefix`.
- **Molecule node forms** (`query/molecule-forms.ts`; the forms' shared kit `query/form-kit.ts`): codes and identifiers
  match exactly (`ccd:atp` is not `ccd:ATP`); a host's `equivalents` adds identifiers to an asked one. A chain form
  gives a unit by its id, so one system has one address whichever form found it (a chain addressed by its form is the
  fallback where the prefix is no complex). `atom`, `entity` and `component` are gone (the author, 2026-11-20: "we
  should not really have (atom), we should have (elements ....)"): `(elements :atom O1G)`, `(elements :component MSE)`,
  `(elements :standard false)`, `(elements :modified true)`, `(elements :component-class saccharide)`,
  `(molecule :entity 3)`.
- **The table**: `queryResolvers(model, extra?, extensions?)`, the built-ins and the registry's forms; an extra kind
  named as a query form throws (a form's meaning is never replaced silently). `evaluateQuery` is `selectAddress` with
  the table, typed; `options.extensions` the registry's (`SeqContext.query`), none by default.

### Language

The forms by role (Queries, Language; MolQL's split): generators `elements` and `groups`, the filter `filter`, the
modifiers `expand` and `linked`, the combinators, and the expression forms a predicate is written in
(`query/expressions.ts`). Structure forms walk a prefix's **frames** (`query/structure.ts`): a unit of a complex (or a
lone molecule or sequence) with its residues system and its atoms when it has them, and what the prefix holds of them;
over nodes, a complex's units, a unit, a molecule, else the complexes under the node (`QueryModel.complexes`: a
source's).

- **`elements`** (`query/elements-form.ts`): its items (`query/items.ts`) are one item as params
  (`(elements :chain A :seq 33)`), columns as lists (row i across them one item, a scalar the same in every row, lists
  zipped, unequal lengths an error), or records `:items [(fields …) …]` (alone; `fields` never evaluated); `itemsOf`
  (exported `selectionItemsOf`, `readItems` as `readSelectionItems`) reads JSON's object or array of objects. Normalized
  to columns by the short names, typed by each property (a literal read as its type: `:entity 3` is the word `"3"`), a
  field absent in every row dropped, a row given twice once; `elementsForm` prints the shorter layout (one item as
  params, else columns or records by the printed length, ties to columns), so `parse(print(a))` equals `a`
  (`itemsEqual`). Range fields: `beg`/`end` over `seq`, `auth-beg`/`auth-end` over the auth numbering in its order (EC-1
  to EC-8: an end it lacks snaps inward); `seq` with `beg` or `end` in one row, `beg` past `end`, one property under two
  names: errors naming the row. Rows count against the limit.
- **Its depth** is its finest field: none below a unit, every matching unit's whole residues system; residue fields,
  those positions; an atom field, positions on the units' atoms systems. A frame without atoms held (a polymer's unit)
  is tested by residue: an atom field reads the heavy atoms of its standard component (`query/residue-atoms.ts`, PYL and
  SEC included, made once a code; a modified residue by its parent, its letter's), so the result is the residues that
  have that atom, as a structure viewer reads them, and a viewer given them picks the atoms (the author, 2026-11-20:
  "Residues, as a structure viewer reads them"); `atom-index` lacks there. Why: the record says how deep it goes, as
  MolViewSpec's does.
- **Sugar, exactly** (`itemsPredicate`): a field `:f v` is `(= (prop f) v)`, `:beg b :end e` `(in-range (prop seq) b e)`
  (an end alone `>=` or `<=`), a row `and` of its fields, items `or` of their rows; a property test holds the walk equal
  to `filter` with that predicate over the same elements. The walk differs in speed only: rows indexed by their molecule
  and unit fields (a mask of the fields a row gives, then the values), each frame looking its rows up once; a row's
  positions found by index from `seq`, its range or its author number (an index of the frame's author numbers, built
  once a frame); only the rest tested per element, residue fields before atom fields. Rows plus matches, never rows ×
  units (a quick representative counts the units' reads).
- **`groups`** tests each level by its own `:<level>-test` (molecule, unit, residue, atom; a finer level's property in a
  test is `seq.query.property.level`) and gives a key a group by `:by` (`residue` by default): a residue or an atom
  (owner its residues or atoms system, key its 0-based position), a unit (owner its complex, key its id), a molecule
  (owner the complex, key the entity id).
- **`filter :test p`**: per position of a Location (a residue, or an atom on an atoms system), per key of Keys (by its
  extent), per unit of nodes (a unit-level test; a node passes when one of its units does). A test reading finer than
  its elements is `seq.query.property.level`.
- **`expand :to`** `residue` (atoms to the residues holding them), `unit` (whole units), `molecule` (the units of one
  molecule in the complex). **`linked :via <pairs> :type w`**: the prefix's residues and every end of a pair (of `type`
  `w` or a list) with an end in them; never a projection through the pairs (links are never maps). Not built:
  `include-surroundings` (no coordinates; a host's contacts are pairs, reached by `linked`).
- **Expressions take positional operands** (the author, 2026-11-20, "Accept, but allow positional operands"), held in a
  node's `args`: `=`, `!=` (on a set of words, membership), `<`, `<=`, `>`, `>=`, `(in-range x lo hi)`, `(in x [ … ])`,
  `(and p …)`, `(or p …)`, `(not p)`, `(prop name)`, `(value <values annotation> :field f)`. Any other form with a
  positional operand is `seq.query.form.param`. `@molstar/core`'s address grammar reads them (`args`, before keyword
  params) and the operator symbols as heads (`OperatorKinds`; the author, 2026-11-20, "Accept the core change"), so
  `/data/1fin/(elements :chain A :atom CA)/(filter :test (> (prop b-factor) 60))` is text, printed back the same. A
  filter over an empty prefix tests nothing and refuses nothing.
- **Types are checked when a test is compiled**: a literal reads as the other operand's type (a number as a word where
  the property is one); an operator over a word and a number, a test that is not boolean, logic over a value:
  `seq.query.form.type`. An element whose test reads no value (a property it lacks) fails the test.

### Properties

`query/properties.ts`: a typed symbol read per element of one level, apart from the language.

- **Typed, read two ways**: `word`, `integer`, `number`, `boolean`, `words` (a set: `=` on it is membership, a
  position's alternative components); `(prop chain)` in a predicate, or `:chain A` as an `elements` field (sugar for
  `(= (prop chain) A)`). A row giving one property under both its names is `seq.query.form.param`. Not held:
  `label_alt_id`, `auth_comp_id`, `auth_atom_id`, `atom_id` (one atom name a residue, no author names). Why short names
  printed: one printed form keeps equal selections equal as text; the long names are a structure viewer's, so reading
  them is a copy.

- **Built in**, the short name printed and the long one read: molecule `entity` (`label_entity_id`), `molecule-class`,
  `identifier` (words); unit `chain` (`label_asym_id`), `auth-chain` (`auth_asym_id`), `operator` (`instance_id`);
  residue `seq` (`label_seq_id`, 1-based on the molecule), `auth-seq` (`auth_seq_id`), `ins` (`pdbx_PDB_ins_code`),
  `index` (`residue_index`), `component` (`label_comp_id`, words: the alternatives), `component-class` (the words of the
  components' classes), `standard`, `modified` (non-standard, or under a `modified`-type annotation item: `type`, else
  `category`, `modified`, `glycosylation` or `lipidation`); atom `atom` (`label_atom_id`), `element` (`type_symbol`),
  `atom-index` (`atom_index`); `b-factor` (`B_iso_or_equiv`) and `occupancy`, values channels read where their channel
  lies (an atoms channel an atom's, a residues channel, as the mmCIF runtime serves them, a residue's: residue-level, so
  a residue's test may read them; the author, 2026-11-20). A bare unknown name is `seq.query.form.param`, its hint
  listing the names (a near spelling first); a namespaced one nobody registered `seq.query.extension.missing`.
- **How each is read** (`FrameReads`, made once a frame and a property): the units (`QueryUnit.entity`, `chain`, …), the
  molecules, the components and the modified index, the numberings (`auth`), the atoms (`QueryAtoms.names`, `element`,
  `residue`, `atomsOf`); a residue property on an atom reads its residue's. `b-factor`, `occupancy` and `(value …)` are
  values channels the `QueryModel.property(system, name, field?)` hook answers (on the atoms system first, then the
  residues) (`resolve/query-values.ts`: a `values` annotation on the system from the store's tiles, `'pending'` while
  one is not loaded, the frame then staged with `seq.query.property.pending`); a polymer's atoms read their residues'
  standard components (Language, `elements`).
- **An element that lacks a property** fails its test and yields nothing; one warning a property,
  `seq.query.property.absent`, naming it and the count. Why: monadic composition.

### Extensions

`query/extensions.ts`; the `query-form` and `query-property` entries.

- `{ kind: 'query-form', name, role, params, result, resolve(ctx) }` for a generator, filter, modifier or combinator
  (`ctx`: the model, the form, the prefix as a result, `evaluate`, `tick`, `limit`);
  `{ kind: 'query-form', name, role: 'operator', result: 'value', type, resolve(args) }` over values;
  `{ kind: 'query-property', name, level, type, aliases?, read }`, `read` a function over the model and a system or
  `{ values, field }` (a values annotation's field, by its address or its id on the system).
- **Composed** by `queryExtensions(entries, builtIns)` (the context's `queryExtensionsOf(registry)`): every name and
  alias `<id>:<name>`, none a built-in's, two entries under one name refused; every problem in one error
  (`seq.context.extension.namespace` for a bare one). **Checked by role** when evaluated: a result of its declared type;
  a filter's a subset of its prefix (`seq.query.form.type`). A namespaced form nobody registered is
  `seq.query.extension.missing`, before the selection runs; no fallback. A form's params print by the grammar, sorted
  (core's printer), not in declared order.

### The model the forms read

- An interface (`QueryModel`): `system(address)` (length, cyclic, numberings, parent), `annotation(address)` (target,
  fields, `items(over?)` with what is pending, a row's `system` when not the target: a pair's ends), `node(owner, key)`
  and `chain(owner, id)` for nodes data makes; for the molecule forms, optionally, `components(system)`
  (`QueryComponents`: a sequence's modified rows beside its standard components, a molecule's codes),
  `compoundClass(code)`, `annotationsOn(system)`, `units(complex)` (`QueryUnit`), `molecule(address)` (`QueryMolecule`),
  `equivalents(identifier)`, `atoms(system)` (`QueryAtoms`: names, elements, each atom's residue, a residue's atoms),
  `complexes(owner)` (the complexes at or under an address) and `property(system, name, field?)` (values channels,
  Properties). The static model and the overlay's query model implement it; tests use a hand-written one.

### Staged and bounded

- **Staged**: over data read by region an evaluation gives `{ result, complete, pending }`, `pending` a Location of the
  regions not loaded; a form unions its operands' pending regions. Across two resolved segments of one address the
  selection keeps the last segment's (the union is `repr`'s, to come).
- **Bounded**: the caller's `limit` bounds the nodes and elements a form gives (more is
  `repr.tree.address.limit_exceeded`, never a truncation); the signal and the deadline are read every `CancelEvery`
  visits, one counter across nested forms and nested addresses (`repr.tree.address.cancelled`, `deadline_exceeded`). A
  Location's size is not bounded yet.

### Issues

- `seq.query.*` (`QueryIssues`): `form.prefix`, `form.param`, `form.type`, `form.unsupported`, `numbering.unknown`,
  `numbering.pending` (info), `label.syntax`, `label.int32`, `label.unknown` (with the nearest labels),
  `label.insertion`, `label.snapped` (info), `range.backwards`, `range.lap`, `range.wrap`, `range.empty` (warning),
  `position.invalid`, `location.unreachable` (warning), `ref.unresolved`, `node.missing` (warning), `property.level`,
  `property.absent` (warning), `property.pending` (info), `extension.missing`. A resolver's errors fail the selection;
  its warnings and infos are carried. A test checks the catalog against the codes the sources use.

### Examples

The stories `Features/Query` (`packages/seq/storybook/src/_stories/features/query/`) are the examples of the language: a
query box on p53 (what is typed is parsed, checked and resolved by `parseAddress`, `printAddress` and the viewer's
`AddressModel`, its result selected or highlighted, its canonical form, kind, size and issues with hints shown), and one
worked story each for items by category, ranges and slices, a result on the gene (projection is the view's, drawn from
the protein's Location), `merge`/`intersect`/`except`, and an alignment's rows and columns. Each has a headless twin in
`_test/` checking the printed form and the result's positions per system. The structure forms' examples are tests
(`query/_test/elements.test.ts`, `elements-pdb.test.ts`: 4HHB, 1FIN, 3SGJ, 1EHZ) until a structure story lands (ST2); a
form of the design not built yet (`search`, `onto`) has no story.

## Addressing

`query/address.ts`, `query/links.ts` (`@molstar/seq-core/query`): an address resolved to what it names and back, and
links that carry addresses. Forms and addresses are one language, so this sits with the queries.

### Resolving

- `resolveAddressIn(root, model, address, bounds)`: the leading ref followed (`followRef`), the refs nested in form
  operands followed (`:of`, `:a`, `:b`, `:overlapping`, `:via`; a set as `(merge :of [...])`), then the query forms over
  `model`; a set's members give one type of result, together (else `seq.address.type`), gathered and normalized once
  (linear in the members). Why operands only: a quoted string reads as the same value as an address, and elsewhere a
  string is a value (an id, a label) that must never be rewritten. It answers a status, the result, the refs passed
  (`via`), the issues, and what is pending.
- **Status**: `resolved`; `waiting` when the result is empty and a node data makes is not held (`(node :key k)`), or the
  data is not loaded (`seq.address.waiting`, info: it resolves when they arrive); `missing` when it is empty otherwise
  (`seq.address.missing`, warning); `failed` on an error. An issue's `address` is the address asked, its `places` the
  refs passed and what they led to: an address that no longer resolves is reported with what it named, never re-bound.
- **Waiting for nodes** (`waitsFor`): a resolution waiting on nodes not held lists each `(node :key k)` of what it names
  (a string key), by its holder's address (a source, or a held source node) and key, outer first, so whoever resolves
  may ask the source for it; a source that, asked, has no such key is said by the asker as `seq.address.node.unknown`
  (`unknownNodeIssue`: the address asked, the source its place). Why: a node not held may be evicted, or never read, and
  only its source knows where it is; a waiting address holds no data.
- **Streamed things in patches**: a ref (a bookmark) naming a dynamic node is a patch like any other, whether or not its
  node is held: the patch's dangling check reads its leading ids alone (the source), so it is never dangling while its
  source is in the spec, and evicting the node's region leaves it waiting, the spec untouched (EC-175); undo restores
  roots, never the store. Why: a bookmark on a transcript read by region must survive the region's eviction.
- **Bounded**: `limit` (10,000 nodes or elements; more is `repr.tree.address.limit_exceeded`, never a truncation),
  `maxDepth` (64), `refDepth` (8); a signal and a deadline as a selection takes them.
- **As positions** (`locationOfResult`): a Location itself; elements by their items' extents; a system's node whole; an
  annotation's by all its items; a section (and what is under it) by the region it shows. What focus and reveal read.
- **The overlay's query model** (`overlayQueryModel(model, overlay, rows?)`, `resolve/query-model.ts`): the static
  model's systems and annotations, then the overlay's (item systems, dynamic annotations), and `(node :key k)` naming a
  node the store holds (a string key: `1` is not `"1"`); one per model, overlay and rows source. With a `RowsSource`
  (`{ data, want? }`: the store, and how whoever resolves asks for tiles; the viewer's and an export's), `(row :key k)`
  on an alignment read from a source names the first row of the label in its rows' tiles (indexed label → row once a
  table); while any is not loaded the form is pending and asks for the whole rows system through `want`, so no layer
  needs to have read them. Why: a ref to a dynamic node, or to a source's row, resolves when its data arrives, through
  the same forms.

### Back

- `addressFor(root, model, result, { prefer, numbering })`: the shortest stable address, by `prefer` (`['ref', 'ids']`):
  a ref of the spec that names exactly it (equal Location, Keys, or set of node addresses; each ref resolved once per
  root and model, `refResults`), else ids and forms. Positions as `(range :from :to)`, one as `(at :label)`, a whole
  system `(all)`, a cyclic range over the origin one wrapping range, several under `(merge :of [...])` (from the root
  when they span systems); a rect `(rect :a … :b …)`; elements `(item :id k)` or `(item :id [k …])`; nodes by their
  addresses.
- **Labels** in the numbering asked (`ordinal` by default; an integer label a number, others strings). The address is
  resolved again and kept only when it reads back to the same result; else `ordinal`, which always does (a repeated
  label, a hole). Why: an address that names something else is worse than a longer one.

### Links

- **Mol\*'s link grammar** (`printLink`, `parseLink`): `!key=value&…`, each key and value percent-encoded as a whole
  (`&`, `=`, `#`, spaces, brackets, parentheses, quotes, `!` and `*` too, so an address with `)` survives in a markdown
  destination; `/` kept readable: `!seq-focus=/refs/dbd`), split before decoding. Keys of the prefix (`seq-` by default)
  are actions (`focus`, `reveal`, `select`, `highlight`, `hover`) and `channel`; other keys are kept in order for the
  viewer that knows them. A link is data: never markup.
- **Refused**: an address that does not parse fails the link (nothing runs from a half-read link), a bad encoding
  (`seq.address.link.syntax`), a link past `maxLength` (8,192) or with more than `maxActions` (16) actions
  (`seq.address.link.limit`); an unknown action of the prefix is left out with a warning (`seq.address.link.action`).
- **Tension**: Mol\*'s own reader decodes the whole link before splitting, so an address holding `&` or `=` (only inside
  a quoted string) reads wrong there; this reader is exact.

### Configuration

The viewer's `address.*`, `copyLink.*` and `links.*` items; `DefaultAddressBounds`, `DefaultLinkOptions`.

| Item                           | Default          | Why the default; the alternatives                                                                       |
| ------------------------------ | ---------------- | ------------------------------------------------------------------------------------------------------- |
| `limit`                        | 10,000           | the most nodes or elements an address names: past it an issue, never a truncation                       |
| `maxDepth`                     | 64               | how deep a walk goes: an address comes from a link or an agent                                          |
| `refDepth`                     | 8                | how many refs a chain passes (`DefaultRefDepth`): a cycle or a runaway chain is refused, never followed |
| `prefer`                       | `['ref', 'ids']` | the forms the way back tries, in order: a ref naming exactly it survives edits; `['ids']`               |
| `numbering`                    | `ordinal`        | the labels the way back prints (1-based, every system has it); a declared numbering that reads back     |
| link `prefix`                  | `seq-`           | this viewer's keys in a link, so one href carries Mol\*'s and Seq\*'s                                   |
| link `maxLength`, `maxActions` | 8,192, 16        | a link's bounds: a link is untrusted input                                                              |

### Issues

`seq.address.*` (`AddressIssues`): `missing`, `waiting` (info), `node.unknown` (warning), `ref.cycle`, `ref.depth`,
`ref.set`, `ref.empty`, `type`, `link.syntax`, `link.action` (warning), `link.limit`; a test checks the catalog against
the sources.

### Performance

A set of 16,000 addresses resolves in about 7.5 times the time of 2,000 (the heavy lane bounds the ratio at 16; a
pairwise union was 62). Resolving 1,000 addresses (ids, forms and refs mixed) on the p53 spec: 6 ms median, 5.6 to 12.9
over 20 runs; the heavy lane bounds one sample at 40 ms (`resolve/_test/addressing.test.ts`).
