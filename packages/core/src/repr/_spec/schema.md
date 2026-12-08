# repr: languages

Part of the [`repr` spec](README.md): a language as data, validation and normalization.

## Schema

- **A language is plain data** (`Language`: `id`, `version`, `doc`, `root`, `kinds`); `defineLanguage<const L>` checks
  it (`checkLanguage`) and throws on a broken one: a programmer error. Its type gives the builder's types.
- **Kinds**: `doc`, `parents`, `ids`, `params`, `data` (a data form's positionals), `fallback` (what a reader without
  the kind uses; documented, not acted on), `ordered` (its children's order is meaning: a reorder under it is a
  structural change class, Patches; default false, children a set by id, so a reorder is `order` and rebuilds nothing).
- **Param types**: `string`, `number`, `integer`, `boolean`, `list`, `record`, `map`, `union`, `node` (a slot, its
  language by id, resolved late), `ref` (an address word, or a bare id with `in`), `any`, the atom objects' and the
  delta:
  - `symbol`: `{ enum?, pattern? }`, both on its name; `quantity`: `{ unit? }`, only quantities, with `unit` one the
    units hook accepts; `bytes`: `{ max-length? }`. `ParamValue` types them `Sym`, `Quantity`, `Bytes`, and a number
    with a unit `number | Quantity` (its `Q`; the builder's adds a quantity string).
  - `column`: `{ of, missing?, min-length?, max-length? }`. A float column's missing value is NaN; a category's is
    `null` where `missing` says so; `missing` on an integer column is refused by `checkLanguage`: an integer has no
    missing value without a validity list.
  - `table`: `{ columns, key? }`, columns `column` or `list`, each required by its own `required` (as a record's field);
    equal lengths checked; extra columns kept, each a column or a list; `key` values unique.
- **Slots read atoms by type**: a `string` slot takes a string, a symbol (its name) or a quantity (its printing,
  `7.1uM`); a `symbol` slot a symbol or a string; a `number` slot with a `unit` a number or a quantity; a quantity where
  a pure number is, `repr.schema.param.unit`. Outside typed slots (`any`, `custom`, a record of `any`) a value is what
  the text wrote. A symbol where a `ref` with `in` takes a bare id, or in a category column's plain list, is its name
  (the `typed` dialect reads `p53` and `[a b]` as symbols).
- **A plain `ref` (no `in`) holds an address atom**: normalization makes an address string there its atom (one that does
  not parse stays a string, its issue validation's); `ParamValue`'s third parameter `R` (`AddressAtom`) types it, and
  the builder takes a string or an atom and writes the atom. A `ref` with `in` (a bare id) stays a string, and an atom
  there is `repr.schema.ref.address`. A union reads an atom by its plain `ref` member. Why: a ref is then a ref by its
  value, anywhere, with or without a language (Patches).
- **Units are a hook** (`UnitsHook`): with it, `checkLanguage` checks a param's `unit` and validation asks whether a
  quantity fits a slot's unit (`accepts`: its dimension, the table's; never converting). A quantity string in a `number`
  slot with a `unit` (`4.2nm`) is read by the unit grammar alone (`readQuantity`, interning nothing), hook or not, as
  the quantity normalization makes of it; any other string there is the hook's (`quantity`), a type issue without one.
  Without a hook any quantity fits whatever its unit. `min`, `max` and a list item's finiteness apply to a quantity's
  value when its unit is the slot's, or through the hook's conversion (`quantity` of its printing); when neither can
  compare it, it is not range-checked. So `validate(x)` and `validate(normalize(x))` report the same. Why: units are a
  language's table, not the core's.
- **No definitions**: no `def` type, no uses, no `(arg …)`, no containers of definitions.

## Validation

- **Every issue**, capped by `maxIssues` (default 100, then a `repr.schema.limit_exceeded` warning). Unknown params,
  missing required ones, types, enums, patterns, ranges, ids (missing, forbidden, duplicate among siblings), parents,
  slots (language, kind), refs' spelling, data forms' arity, columns' element types, tables.
- **An unknown kind in a foreign namespace** is `repr.schema.kind.extension`, a warning: kept, reported, skipped An
  unknown kind without one is an error. Either way its children are checked with the language's kinds, with no parent
  rule for them (what sits under it is the extension's); normalization goes on below it too. Why: a spec with one
  extension node keeps every check of what the language does know.
- **Extension params**: a param key in a namespace other than the language's (`ext:bundle`) is an extension's: kept,
  carried and not checked, on any kind. A kind's `extensionParam` names the param whose value, when namespaced
  (`type: 'ext:ribbons'`), makes the node an extension's: its undeclared params are then kept unchecked too (the
  declared ones are checked as ever); so does its `fallbackParam` when given (`fallback`: a newer type's params kept by
  an older reader, which warns elsewhere). Why: an extension's params ride on the language's nodes, checked by the
  extension that owns the namespace; a reader without it keeps them, so a spec prints and patches the same with and
  without it.
- **A union** reads a node by the member that takes its kind, anything else by the first member of its own type it fits
  quietly (a symbol a `symbol`, a quantity a `quantity` or a number with a unit, a string a `string`), then by the first
  member it fits quietly: a lenient reading (a symbol as its name, a string as a symbol) only when no member takes the
  value as it is. Normalization reads it by the same member.
- **Refs**: their spelling only: an address atom (an address by construction) or a string that parses in a plain `ref`,
  an id with `in`. What they name is a resolve pass's; link integrity judges it under a patch.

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
  writes. `validateChanges(language, root, changes)` is validation of what a change introduced (Patches).
