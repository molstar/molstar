# repr: languages

Part of the [`repr` spec](README.md): a language as data, definitions and their parameters, validation and
normalization.

## Schema

- **A language is plain data** (`Language`: `id`, `version`, `doc`, `root`, `kinds`, and `definitions` when it has
  them); `defineLanguage<const L>` checks it (`checkLanguage`) and throws on a broken one: a programmer error. Its type
  gives the builder's types.
- **Kinds**: `doc`, `parents`, `ids`, `params`, `data` (a data form's positionals), `fallback` (what a reader without
  the kind uses; documented, not acted on), `ordered` (its children's order is meaning: a reorder under it is a
  structural change class, [patches.md](patches.md) "Patches", Change classes; default false, children a set by id, so a
  reorder is `order` and rebuilds nothing), `idIsHead` (its id may be left implied by its head in text,
  [codecs.md](codecs.md) "Codecs", An implied id: only on a kind that is an id, with `ids: 'required'`, and no data
  form, else `repr.schema.language.name`, since a node with no id would print as one whose id is its head).
- **Operator kinds** a language reads in the tree it declares as kinds with `data` (`checkLanguage`: one without `data`,
  or with `ids` other than `forbidden`, is `repr.schema.language.name`); an undeclared one in the tree is
  `repr.schema.kind.unknown`, as an undeclared word is. Inside an address a form stays its resolver's, declared or not.
  Why: a language says which expressions it reads, and checks their arity and types as any data form's.
- **Param types**: `string`, `number`, `integer`, `boolean`, `list`, `record`, `map`, `union`, `node` (a slot, its
  language by id, resolved late), `ref` (an address word, or a bare id with `in`), `any`, the atom objects' and the
  delta:
  - `symbol`: `{ enum?, pattern? }`, both on its name; `quantity`: `{ unit? }`, only quantities, with `unit` one the
    units hook accepts; `bytes`: `{ max-length? }`. `ParamValue` types them `Sym`, `Quantity`, `Bytes`, and a number
    with a unit `number | Quantity` (its `Q`; the builder's adds a quantity string).
  - `column`: `{ of, missing?, min-length?, max-length? }`. A float column's missing value is NaN; a category's is
    `null` where `missing` says so; `missing` on an integer column is refused by `checkLanguage`: an integer has no
    missing value without a validity list. A `uint64` column takes ids ([README.md](README.md) "Values", Integer ids); a
    float column takes a bigint as its nearest number; every other refuses one.
  - `table`: `{ columns, key? }`, columns `column` or `list`, each required by its own `required` (as a record's field);
    equal lengths checked; extra columns kept, each a column or a list; `key` values unique, an id compared in its one
    form.
- **A long integer** (a bigint, digits past 2^53 − 1) by its slot: a `number`, a unit's or not, takes its nearest number
  (a measured value); an `integer` refuses it (`repr.schema.param.range`: it would be another integer), unless it is
  declared `long: true`, for ids, which takes it in an id's one form within `min` and `max`; `string` and `symbol`
  refuse it with the hint to quote it; `any` keeps it, and the slot's reader decides; a union takes the member that
  rounds the fewest in the value, at any depth (Validation, A union). Why: rounding a measure loses nothing it had,
  rounding an id or a count is wrong with no message.
- **Slots read atoms by type**: a `string` slot takes a string, a symbol (its name) or a quantity (its printing,
  `7.1uM`); a `symbol` slot a symbol or a string; a `number` slot with a `unit` a number or a quantity; a quantity where
  a pure number is, `repr.schema.param.unit`. Outside typed slots (`any`, `custom`, a record of `any`) a value is what
  the text wrote. A symbol where a `ref` with `in` takes a bare id, or in a category column's plain list, is its name
  (the `typed` dialect reads `p53` and `[a b]` as symbols). The words `.` and `..`, read as address atoms under `typed`,
  are their text in a `string` or `symbol` slot. Why: a blank insertion code is `.`.
- **A plain `ref` (no `in`) holds an address atom**: normalization makes an address string there its atom (one that does
  not parse stays a string, its issue validation's); `ParamValue`'s third parameter `R` (`AddressAtom`) types it, and
  the builder takes a string or an atom and writes the atom. A `ref` with `in` (a bare id) stays a string, and an atom
  there is `repr.schema.ref.address`. A union reads an atom by its plain `ref` member. Why: a ref is then a ref by its
  value, anywhere, with or without a language ([patches.md](patches.md) "Patches", Refs follow a move or a rename).
- **Units are a hook** (`UnitsHook`): with it, `checkLanguage` checks a param's `unit` and validation asks whether a
  quantity fits a slot's unit (`accepts`: its dimension, the table's; never converting). A quantity string in a `number`
  slot with a `unit` (`4.2nm`) is read by the unit grammar alone (interning nothing), hook or not, as the quantity
  normalization makes of it; any other string there is the hook's (`quantity`), a type issue without one. Without a hook
  any quantity fits whatever its unit. `min`, `max` and a list item's finiteness apply to a quantity's value when its
  unit is the slot's, or through the hook's conversion (`quantity` of its printing); when neither can compare it, it is
  not range-checked. So `validate(x)` and `validate(normalize(x))` report the same. Why: units are a language's table,
  not the core's.

### Definitions

A subtree written once and used by name: a **definition** holding one body root, with typed parameters; a **use** naming
it by address, with arguments by name and overrides. The surface and the exposed names are
[definitions.md](definitions.md) "The surface"'s.

- **A language opts in** (`Language.definitions`, a `DefinitionsSpec`): it names the def kind, the use kind, the hole
  kind (`param`), the exposed step's word (`exposed`) and the keys by their role (`DefinitionKeys`: `parameters` on a
  def, `exposes` on its body root, `def`, `with` and `set` on a use), the default bounds `maxNesting` and `maxNodes`,
  and optionally a **record kind** (`recordKind`, Record kinds below); their defaults are [README.md](README.md)
  "Configuration"'s. Absent: no definitions. Why: no word of `repr`'s sits in a language's tree.
- **`checkLanguage` checks them** (`repr.schema.language.definitions`): the three kinds are the language's, the exposed
  step a word that is no kind of it, no kind, form or key named twice, the keys ids, the bounds positive integers; the
  def kind takes an id and declares `parameters`, and the use kind `with`, as untyped records (`any`, both spellings; a
  `map` of `any`, records only: a `record` would make every name it lacks an unknown param; with a record kind, a `node`
  slot of the language whose `kinds` is the record kind alone, its nodes only), the use kind `def` as a plain `ref` and
  `set` as a `node` slot of `<language id>.override`; the hole is a data form of one positional value, its name, a
  `string`; the record kind a kind of the language with `ids` absent or `forbidden`, no `data`, no params, and no other
  role of definitions. Why untyped: parameters and arguments are read as data and typed by validation, so a text reads
  alike with and without its library.
- **Record kinds**: at a def's `parameters`, a use's `with` and a body root's `exposes`, a node of the record kind (no
  id, no children, no args) is read as the record of its params, a record as itself (`keyRecord`), by every pass that
  reads the key: validation and the instance skeleton, normalization, expansion (the arguments, the exposed table, the
  cache key), ref following and link integrity, re-validation of uses, change validation, the placed counts. Inside
  `parameters` the same holds at every record position of a parameter's type as data (the type, a list's or map's `of`,
  a record's `fields`, a table's `columns`, a union's members). Its params are typed by the role, never by the kind: the
  record kind declares none, and the generic walk of params and slots skips the key there (no `param.unknown`), the scan
  for holes and uses reading its params; elsewhere it is a node of its kind like any other. Malformed (a node of another
  kind, a record-kind node with an id, children or args, one at a key declared a `map`, or a record at a key declared a
  node slot) is the key's one issue at the key (`repr.schema.def.parameter`, `repr.schema.param.type` for arguments and
  exposed names), never a slot issue beside it. Its refs are its holder's, as a record's are (a relative one resolves
  from the def, the use or the body root), where the holder's role reads the key (a def kind's `parameters`, at every
  record position of a type but never inside a type's own `default`, a value as written: a field or a column named
  `default` is a type; a use kind's `with`; a def's body root's `exposes`); at a key of the same name on another kind it
  is a node like any other, its refs with no holder. Normalization normalizes its params as the record's and keeps the
  node; its remarks are its own. The tree holds what was written: a record and a record-kind node with the same params
  are two values with two hashes. Why: a language whose values are all headed forms has no bare record, and a second
  reading in one pass is a place two passes disagree on a use; one named kind, so a node of the language's own kind at
  `with` never becomes a record by accident.
- **A def**: its id its name. Its `parameters` a record from a name (an id) to a param type as data (a symbol is its
  name, a `doc` optional), each checked as a language's param is (`repr.schema.def.parameter`; a default not of its type
  `repr.schema.def.default`; required or defaulted, never both). It holds one child, the **body root**, with an id (else
  `repr.schema.def.body`), checked with no parent rule: that rule is read at each use. Defs stay in the tree as written,
  their bodies unexpanded; where they live (a container, a library slot) is the language's.
- **A def by address**: a use's `def` names the tree's def there, else the **def resolver**'s
  (`ValidateOptions.resolve`, a `DefResolver`: an address to a def and its hash, call-stable); an address the tree holds
  another kind at is no def. A `def` spelled as a subtree or a form (`/defs/*`, `/defs/(def :id g)`) is
  `repr.schema.ref.address`, an error: a def is named by a plain address of one node. A relative `def` resolves against
  its use; inside a body, or on a use with no address, it is refused (`repr.schema.def.outward`,
  `repr.tree.address.relative`). A use whose def is found nowhere is `repr.schema.def.unresolved`, a warning, and its
  parent rule, params and arguments are not checked; its `set`'s shape, holes, outward refs and addresses' form are, as
  they need no instance. Why a warning: a library may come later, and what is unknown is not wrong.
- **A use is read as its def root's kind**: its parent rule, a kind-typed slot and a union's node member read that kind;
  its params other than the definition keys are typed by the root kind's (validation), a param the chain's roots write
  not required of it, and stay as written (normalization does not read them by the root kind). Why: as for `with`, a
  tree's hash must not depend on resolving its defs; its id is its own kind's rule. It has no children
  (`repr.schema.parent.invalid`): its content is its overrides. A chain (a body root that is a use) is followed: a def
  reached again is `repr.schema.def.cycle` at the uses of the cycle's defs; a def that only reaches a cycle is said
  once, at a use outside every body, never at each use on the way; nesting past `maxNesting` is
  `repr.schema.def.nesting`. Why: a use fits wherever its instance would, and one cycle is one mistake.
- **The instance skeleton**: a def's body as ids and kinds, its chain followed, the uses inside it placed as their
  instances, each use's `set` dry-run over ids, holes left unfilled, a parameter's default holding a use built as the
  body's uses are (a cycle through a default is one, as expansion places it where its hole is). Validation, a selection
  through an exposed step and a ref through a use read it; one call builds each def's once and asks the def resolver
  once an address (an `exposedResolver` over its own life: [definitions.md](definitions.md) "The surface",
  `(<exposed> <name>)`). Why: a cache across calls is expansion's, keyed by the expanded hash. An instance costs only
  what its use's `set` changes, and an exposed name is an id path from its instance's root that follows a move as a ref
  does.
- **Placed values are bounded** by `maxNodes` ([definitions.md](definitions.md) "Expansion", Bounded), for every def,
  used or not, and every use: a shared instance at every place, a node in a slot, an id-less node, each list item and
  record field in a param, in custom data and in args (these two as written: no use in them is placed), a use's
  arguments' values (once, at the use: where they land is expansion's to count) and a `set`'s inserts, a body root's
  `exposes` not (the instance drops it); a record-kind node at a key of definitions as the record it is read as (a def's
  `parameters` at every record position of a type), so the two spellings meet the bound alike; a def's own values (all
  its params, its parameters among them, and its custom data) apart, as expansion counts them before keying it, said at
  the parameters' key when they alone pass it, and at each use of the tree's def at its `def` (counted once a def; the
  use read no further, as expansion stops there); a use whose def has no body is unresolved alone, never the def whose
  body or override holds it. Past it is `repr.schema.def.nodes`, an error at the def and at each use of it, never a
  truncation; the count costs the distinct objects, so a doubling of uses (2^n placed) costs n. Why: validation refuses
  a def or a use that alone places past the bound, as expansion would; the whole derived tree's count is expansion's.
- **The dry run** is `applyPatch`'s on ids: an op is refused for the reasons `applyPatch` refuses it (a node or parent
  missing, the root removed or moved, an id missing, malformed or taken, a place naming no sibling, a move under itself,
  a parent with an id-less child), on trees whose siblings' ids are unique (validation holds them so; a resolver's defs
  are never validated), and under an override an op that names no node is skipped. A use a `set` inserts is placed as
  any use: a cycle, nesting or node bound it meets is said at the op and is its instance's. Why: validation, refs
  through uses and expansion read one structure, and a dry run that disagreed with the apply would judge an override
  against ids it never has.
- **The ops' shapes** (`Op` and its eight, the patch language's kinds as data) are declared in `schema` and re-exported
  by `repr/patch`, which applies them; the **override patch language** (`<language id>.override`: the patch language's
  kinds, `at` and `parent` relative to an instance's root, no `base` or `result`; [patches.md](patches.md) "Patches",
  The override patch language) is described here, one object a language, and resolved by validation and normalization
  with no registration (`repr.schema.slot.language` never fires for it). Why: imports go `schema` ← `patch`, and the
  skeleton reads overrides.
- **A use's overrides** are a patch of the override language, its ops checked by that language; an op's value and an
  embedded node are read in the use's body, at the node the op writes (the use's address, then the op's ids): holes by
  the enclosing def's parameters (`repr.schema.def.hole_outside` outside every body), relative refs kept inside the
  use's instance (`repr.schema.def.outward`), inside a body or not; a node an op writes in a value has no address there,
  so a relative ref in it has no holder (`repr.tree.address.relative`). Why: the instance is what the op writes into.
- **Changes**: `validateChanges` checks a use whose keys changed whole, a def's changed `parameters` and a body root's
  changed `exposes` by their role (either spelling), and a node made or a param changed inside a body with that body's
  parameters, read in the language as validation reads them (a hole in a typed slot by its parameter's type).

### Parameters inside a body

- **The hole**, `(<param> <name>)`: a data form the language declares, so every codec reads it by `dataFormsOf`; its
  name a string. A body writes it where a value goes. In a typed slot it fits where every value of its parameter's type
  fits the slot (else `repr.schema.def.hole_type`): a constraint the parameter does not carry (a range, an enum, a
  pattern, a unit, kinds) does not fit, and a string goes where a symbol does and back, as validation reads them; in
  `any` it always fits. A hole of an optional parameter with no default in a required slot is
  `repr.schema.def.hole_type` too: the def gives it a default or makes it required. Why: an absent argument would leave
  the slot empty. A name its def lacks is `repr.schema.def.hole_unknown`; a hole outside every body
  `repr.schema.def.hole_outside`. Why: an instance's values are then of their slots' types whatever its arguments.
- **A default lives only in the parameter's declaration**; a hole carries none. Why: one place for a default, and the
  holes of one parameter never disagree.
- **Arguments are a record by name** (`with`): a name the def lacks is `repr.schema.def.arg_unknown`, a required one
  absent `repr.schema.def.arg_missing`, a value checked by its parameter's type (validation's codes); an argument may be
  a hole of an enclosing def, checked by that parameter's type and, in a required parameter, its presence as a hole is.
  `with` is untyped for the codecs and normalization: always tagged, lossless.
- **A ref argument** that is relative resolves against its use, so it names the same node wherever the body places it;
  inside a body it is `repr.schema.def.outward`.
- **Relative refs inside a body stay inside it**: one whose resolution leaves the body root is `repr.schema.def.outward`
  (one with no holder: [README.md](README.md) "Addresses", Relative addresses). An absolute ref names the same node from
  every instance. Why: an instance is shared by its uses, and a ref leaving it would name a different node at each
  place.

## Validation

- **Every issue**, capped by `maxIssues` ([README.md](README.md) "Configuration"), then a `repr.schema.limit_exceeded`
  warning. Unknown params, missing required ones, types, enums, patterns, ranges, ids (missing, forbidden, duplicate
  among siblings), parents, slots (language, kind), refs' spelling, data forms' arity, columns' element types, tables.
- **What an issue says**: the name or value written, in backticks, cut at 40 characters and without control characters
  (`quoted`), and for an unknown kind, param or enum value the nearest one ("did you mean", `util/nearest.ts`); the
  names there are go in the hint. Why: the message alone is often all that is shown, and its reader has a typo to find.
- **An unknown kind in a foreign namespace** is `repr.schema.kind.extension`, a warning: kept, reported, skipped. An
  unknown kind without one is an error. Either way its children are checked with the language's kinds, with no parent
  rule for them (what sits under it is the extension's); normalization goes on below it too. Why: a spec with one
  extension node keeps every check of what the language does know.
- **Extension params**: a param or custom key is any non-reserved string; one in a namespace (a prefix before `:`,
  dotted or not: `ext:bundle`, `org.tool:key`) other than the language's id is an extension's: kept, carried and not
  checked, on any kind. A kind's `extensionParam` names the param whose value, when namespaced (`type: 'ext:ribbons'`),
  makes the node an extension's: its undeclared params are then kept unchecked too (the declared ones are checked); so
  does its `fallbackParam` when given (`fallback`: what a reader lacking the node's type draws, the type's params kept
  unchecked, a warning said elsewhere). Why: an extension's params ride on the language's nodes, checked by the
  extension that owns the namespace; a reader without it keeps them, so a spec prints and patches the same with and
  without it.
- **A union** reads a node by the member that takes its kind, anything else by the first member of its own type it fits
  quietly (a symbol a `symbol`, a quantity a `quantity` or a number with a unit, a string a `string`), then by the first
  member it fits quietly: a lenient reading (a symbol as its name, a string as a symbol) only when no member takes the
  value as it is. When that first member makes a long integer its nearest number (the slot that does counts it, a
  `number` or a float column, at any depth), the later ones are tried and the one that rounds the fewest is taken, the
  first on a tie. Normalization reads it by the same member. Why counted where it happens: a value with no long integer
  costs nothing more, and no second walk can disagree with the reading; what a nested union found is kept while the
  outermost is read, or the work doubles a level.
- **Untyped values are read once an object** where they are read (holes and relative refs; the context the verdict
  depends on, its body, instance and holder, apart), so a value doubled 2^n times costs its n distinct objects; an issue
  in a shared object is said at its first place. Why: a written value is no cost a caller pays for every place it is
  held.
- **Refs**: their spelling, and a relative one's holder ([README.md](README.md) "Addresses", Relative addresses): an
  address atom (an address by construction) or a string that parses in a plain `ref`, an id with `in`. What they name is
  a resolve pass's; link integrity judges it under a patch.

## Normalization

- **Codecs stay schema-free; reading types the columns**: `normalize(language, tree)` turns every value of a `column`
  param (a table's declared columns included, inside lists, records, maps, unions and slots) into its declared typed
  array; best effort, a value that does not fit is left for validation to report. `validateAndNormalize` is the read
  pipeline's last step (decode → migrate → validate and normalize). Why: every tree the passes see has typed columns,
  and equality, hashing and printing are defined on normalized trees.
- **Atoms by their slot**: a string in a `symbol` slot becomes the symbol, a symbol in a `string` slot its name, a
  quantity there its printing, a quantity string in a `number` slot with a `unit` the quantity as written. So a spec
  read in either text dialect normalizes to one tree, one hash, in its typed slots.
- **Structural sharing**: an unchanged subtree is the same object; a normalized tree normalizes to itself (a list is
  copied from its first changed item only).
- **`normalizeValue(type, value)`** normalizes one value as `normalize` reads a param of that type: what a patch's `set`
  writes. `validateChanges(language, root, changes)` is validation of what a change introduced ([patches.md](patches.md)
  "Patches", Validation).
