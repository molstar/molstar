# repr: the tree core

`@molstar/core/repr` (`packages/core/src/repr/`): the codec-independent tree core languages are described and written
on: one node shape, values with identity, languages as data, validation with every issue, addresses with query segments,
a typed builder. Not `@molstar/graphics/repr` (visual representations): `repr` here is a representation of a spec. This
spec is what is built: rules and their reasons.

| Folder           | What                                                                                 |
| ---------------- | ------------------------------------------------------------------------------------ |
| `tree/`          | the node, values and typed columns, identity, the atoms' spelling, addresses, issues |
| `schema/`        | languages as data, `checkLanguage`, validation, normalization, defaults, docs        |
| `builder/`       | the typed builder's engine                                                           |
| `codec/`         | the codec interface and its conformance suite; no codec                              |
| `codecs/json`    | the JSON codec, the default interchange                                              |
| `codecs/sexpr`   | the S-expression's reader and its two printings: for people and stored               |
| `codecs/msgpack` | the MessagePack codec, on `data/msgpack`; its column extensions as a decoder hook    |
| `codecs/cbor`    | the CBOR codec, on `data/cbor` (its typed-array tags are `data/cbor`'s hooks)        |
| `patch/`         | revisions, patches, diff and merge; the patch language; the conformance suite        |

**Imports go one way**: `tree` ← `schema` ← `builder`; `tree` ← `schema` ← `patch` ← `def`; `codec` imports `tree` and
`schema` (the conformance trees are normalized); `codecs/*` import `tree`, `schema` (where a language's declared columns
sit) and `codec`; `codecs/msgpack` also `data/msgpack` (MessagePack's encoder and decoder), `codecs/cbor` also
`data/cbor` (CBOR's). Nothing here imports outside `@molstar/core` (`data/util/hash-functions`, `data/int`,
`util/array`, `util/number`, `util/utf8`, `util/base64`, `data/msgpack` and `data/cbor` are its dependencies). Each
folder is an entry of the package (`@molstar/core/repr/tree`, …, `@molstar/core/repr/codecs/sexpr`), exported as
`./state` is; `patch/`'s entry is `repr/patch.ts` (as `data/int.ts` is `data/int/`'s), reached through the wildcard
export, its suite `@molstar/core/repr/patch/conformance`. Why: a codec needs no language and the tree needs no codec.
`@molstar/io` re-exports MessagePack's encoder and decoder (`@molstar/core/data/msgpack`) and this codec: a reader of
JSON's binary twin needs no io dependency.

## The tree

- **One node shape**: `{ kind, id?, params?, custom?, children?, args?, remarks? }`. `id` is local (unique among
  siblings), so an address is the path of ids. `args` holds a data form's positional values (a query, a theme
  expression); a node with `args` has no id and no children. Why: one recursive form every language is spelled in.
- **Remarks** (`Remark { type, text?, data?, at }`): comments and a tool's data on any node (an addressed node, a slot's
  node, a data form in a list or in args), outside its meaning; `text`'s lines joined by `\n`. `type` a word as a kind
  is (`comment` is the text spellings' `;`; any other a tool's, `editor`, `ext:layout`), never `kind`: the JSON and
  MessagePack readers take an object with `kind` for a node. `at` (`RemarkAnchor`): `head` (before the node's own form:
  a comment above a child travels with it on a move), `tail` (after its last item), `{ key, where? }` (before a param,
  or a custom key), `{ arg }` (before a data form's positional value). An anchor stays as written: one whose key is
  unset or whose arg is gone is kept, and printed at the tail; set the key again and it is back in place. Never
  validated, never normalized, never a ref (an address atom in `data` is data). `assertPrintable` checks their shape
  (`remarkMisfit`). Why: a hand-written spec keeps its comments and an editor its data through any save and edit, and
  neither re-runs what a holder computed from the tree.
- **Ids** (`IdPattern`): a letter, digit or `_`, then letters, digits, `_`, `.`, `+` or `-` (Unicode letters and
  digits). A name outside it (one with a space, a `:` or a `/`) is reached by a form, never by loosening the pattern.
  Why: an address of ids is a bare word with nothing to quote.
- **`custom`** is extension data on any node: kept, hashed and encoded, never validated against the kind. Its columns
  are encoded tagged (Codecs), so they come back typed with no language.
- **Kinds** are words, optionally namespaced: `^([a-z][a-z0-9_-]*:)?[a-z][a-z0-9_-]*$` (`ext:track`). Why: extension
  kinds stay apart from the language's and from each other's.
- **Reserved keys**: `kind`, `__proto__` and `$…` in params, custom data and records. `$` is the encodings' (JSON's
  tagged atoms and `$column`, the printing's `:$custom` and `:$column`).
- **Readers are bounded** at `MaxDepth` (512) levels; trees built in code are hashed, printed and validated by
  recursion.

## Values

- **Atoms** are lossless: float64 numbers with -0, NaN and the infinities, bigints, strings, booleans, `null`; and four
  atom objects (`tree/values.ts`), so a reader with no language keeps names, measured values, links and payloads apart
  from text:
  - a **symbol** `Sym { name }`, made by `sym(name)` and interned (one live object a name, a realm, the table holding it
    weakly so untrusted names do not grow it for ever; a number slot's strings are read by the unit grammar and never
    interned): equality is identity, a column of symbols costs nothing a repeat, and `sym('a')` is never the string
    `'a'`;
  - a **quantity** `Quantity { value, unit }` (`quantity(value, unit)`): a float64 and its unit as written, a unit a
    letter then letters, digits and `^ * . / -` (`UnitPattern`: `uM`, `eV`, `kT/nm2`, `Å`); `7.1uM` and `0.0071mM` are
    two quantities, converting is an edit, never a normalization;
  - an **address** `AddressAtom { text, pattern }` (`address(text)`, which throws on a malformed one): a parsed address
    carried as a value, `text` its canonical printing (also its `toString`, so a ref read by `String` or a template
    literal is its address); the addresses nested in its forms are part of it;
  - **bytes** `Bytes { data }` (`bytes(data)`): a byte string the tree owns as it owns a column, apart from a `uint8`
    column (a value a row).
- **Each atom object is a frozen object of a private class** (`isSym`, `isQuantity`, `isAddressAtom`, `isBytes`), one
  base class for the four, so every generic object walker checks them first with one `instanceof` (`isNode` and
  `isRecord`, the hash, `valuesEqual`, `setIn`, a value's height, normalization, validation, the encoders): a record can
  never be mistaken for one, nor forge one, and no `$` key enters the tree in memory. Why: tagged records in memory
  would enter every walker's record branch. Trees cross a realm only through a codec: `structuredClone` and
  `postMessage` drop the classes (a clone is plain records, which no check can tell), and interning is per realm. The
  classes carry a registered brand (`Symbol.for('molstar.repr.atom')`): an object with it that is not of this copy's
  classes (a second copy of the module, another bundle) makes the walkers throw, never read as a record.
- **Typed columns** (`tree/column.ts`): `Int8Array` … `Float64Array` (not `Uint8ClampedArray`, whose writes clamp), and
  `CategoryColumn` (`{ dict, codes: Int32Array }`, `-1` missing). Why: real data without a per-value cost.
- **A category is canonical**: made by `categoryColumn` / `categoryFromCodes` only, its dictionary in the order of first
  use with no unused entry. Why: its identity is then the sequence of its values, so an encoding that writes the values
  (JSON's plain array) gives the same bytes back.
- **The tree owns a column it is given** (`toColumn`, `normalize`, the builder, and `applyPatch` for the values and
  nodes a patch carries, hashed as the tree's): no copy is made, its NaNs are made the canonical NaN in place, its hash
  is cached per column object as a node's is per node, so it is never mutated after (a `set-rows` writes a copy,
  Patches). Why: a large column costs no copy, and its hash is computed once.
- **One NaN**: every NaN of a float column is the canonical NaN (any payload or sign bit rewritten, `canonicalColumn`,
  once per column, also before hashing and comparing). Why: identity is by bytes, and NaN means missing, one value.

## Identity

- **`hashNode`**: MurmurHash3 x86 128-bit (core's) over a canonical text: record keys sorted, every atom kind told
  apart, children by their hashes (Merkle), cached per node. Absent `params`, `custom`, `children` hash as empty ones.
  The seed and the text are pinned (a pinned test). Why: equal across key order and encodings; an unchanged subtree
  costs nothing.
- **Columns by element type and bytes** (`hashColumn`, `columnsEqual`): NaN equals NaN, -0 is not 0, an `Int8Array` is
  not a `Uint8Array` of the same bytes, a typed column is not the plain array of its values. Bytes are the platform's
  (little-endian on every engine that runs this). Two columns whose cached hashes differ are unequal without a scan.
- **The atom objects' prefixes** in the canonical text, none that another value's text opens with: `y"<name>"`,
  `q<number>"<unit>"` (the number as a bare number's: NaN one, -0 apart), `@"<canonical text>"`, `b<hash of the bytes>`
  (cached per object). Each has a pinned hash.
- **`valuesEqual`** compares atoms by `Object.is`, the atom objects by content (a symbol by identity, a quantity by
  `Object.is` of its number and its unit, an address by its text, bytes by their bytes; never equal to a string, a
  record or a column), columns by bytes, lists and records structurally, nodes by hash. A query form matches an atom
  object by content too. `nodesEqual` and `valuesEqual` are meaning equality: remarks aside.
- **Two hashes**: `hashNode` is the meaning hash and skips remarks everywhere (a slot's node included), so every hash
  stored without remarks stands and a tree hashes the same with or without them. `hashRemarks(node)` (the same function
  and seed) is over the node's remarks (type, text, data, anchor) and its children's and its values' nodes' remark
  hashes, each at its place in the walk; `''` for a subtree with none. It is computed in `hashNode`'s walk and cached
  beside it (a module-level counter saved around each node, no allocation a node), so a subtree's "no remarks" costs
  nothing past its meaning hash. A node in a remark's data counts by both its hashes, walked apart (the counter reset
  for it and restored after), so a tree's revision never depends on what was hashed before it. Remarks are grouped by
  anchor: the order among one anchor's remarks is data, the order across anchors is not (a text spelling prints them by
  anchor). Why: a holder that computes reads the meaning hash, so a comment edited re-runs nothing; a holder that saves
  or diffs reads both.
- **A revision is named by both**: `revisionOf(root)` is the meaning hash when the remark hash is empty, else
  `<meaning>+<remarks>`; a tree without remarks is named by its meaning hash alone. `sameRevision(a, b)` (two nodes, or
  two values: their nodes' remarks by place) is equal meaning and equal remarks; `remarksEqual` compares two lists. What
  decides "no change" compares so (Patches, Merge): otherwise a change only in remarks would be dropped as a no-op.

## Atoms' spelling

One spelling for addresses and the S-expression printing (`tree/atoms.ts`), so an address reads the same alone and in a
spec, in two **dialects** chosen by the reader and the printer (`ReadOptions.atoms`, `PrintOptions.atoms`,
`parseAddress`'s `atoms`), never by the text:

| Word                                                               | `strings` (the default) | `typed`                        |
| ------------------------------------------------------------------ | ----------------------- | ------------------------------ |
| `true false nil nan +inf -inf`, `123n`, a decimal number           | its atom                | its atom                       |
| `cytoplasm`, `GO:0005737`, `0x10`                                  | a string                | a symbol                       |
| `7.1uM`, `2eV`, `0.05um3` (the longest decimal, then a unit)       | a string                | a quantity                     |
| `0.51/s`, `94/A` (what follows the number is no unit)              | a string                | a symbol                       |
| `"text"`                                                           | a string                | a string                       |
| `/a/b` (outside an address)                                        | a string                | an address atom                |
| `.`, `..`, `./a`, `../c` (a relative address)                      | a string                | an address atom                |
| `94A`                                                              | a string                | a quantity (`94` `A`): `"94A"` |
| `(:$sym a)`, `(:$q nan uM)`, `(:$addr "/a/b")`, `(:$bytes "AQI=")` | the atom                | the atom                       |

- **The word rule**: a word `.`, `..`, `./…` or `../…` reads as `/a/b` does: a string under `strings`, an address atom
  under `typed` and in a plain `ref` slot (normalization makes the string its atom). Under `typed`, `.` and `..` read as
  address atoms, no longer symbols; a symbol named so prints tagged (`(:$sym .)`). `.5` stays a number and `.x` a word.
  Inside a form of an address, `./b` and `../c` are refused (Addresses, Relative addresses) and a bare `.` or `..` stays
  a word. Why: a relative ref is written as an absolute one is, and a blank insertion code is `.`.
- **A decimal number** is a word JavaScript reads as one (`-1`, `1e5`, `.5`); a zero then a radix letter (`0x10`, `0b1`,
  `0o7`, the prefix in either case) is never a quantity. Why: residue labels and quantities need no quotes under
  `strings`, and no units table is needed to read them under either.
- **The printer writes a bare word only where its dialect reads the atom back**, else a quoted string or the tagged
  form: a string prints bare under `strings` when it reads back as itself and holds no `/` (else quoted:
  `"HBA_HUMAN/1-141"`), except a canonical address; under `typed` every string is quoted. A symbol is tagged under
  `strings`, and under `typed` where its name is no plain word (`(:$sym true)`, `(:$sym "0.51/s")`); a quantity whose
  number is NaN, infinite or -0, or whose unit holds `/` inside an address, is tagged (`(:$q nan uM)`,
  `(:$q 2 "kT/nm2")`); bytes always.
- **Ids, kinds, keys and an address's id steps are strings in both dialects**: a word where the grammar places an id, a
  kind or a key is read as `strings` reads it. A form's keyword values follow the dialect (`(chain :id A)` holds a
  symbol under `typed`); an address nested in a form is a string (part of the outer one). An address atom's text is
  printed under `strings` (its atom objects tagged), so it reads back the same in both; under `typed` the printer
  re-prints it in the dialect.
- **A ref in a declared plain `ref` slot prints as a word** when the printer has the language (Codecs, Where an atom is
  plain): its canonical address, bare under `strings` (a string, which normalization makes its atom again) and the atom
  under `typed`. Without the language it is tagged (`(:$addr "/a/b")`). Why: a spec printed with its language reads as
  it was written.
- **The default is `strings`**, so a text reads as written with no option. A language that wants `typed` says so to its
  reader. Why: every existing text, fixture and stored patch would read differently at once.

## Addresses

- **Grammar**: `address = "/" | ("/" step)+ ["/*"]`, `step = id | form`, `form = "(" head value* (":" key value)* ")"`,
  `head = kind | operator`, `value = atom | list | form | address`. Read by the tree's own small reader (no codec),
  printed canonically on one line, a form's keys sorted: `(range :from 94 :to 292)` whatever order it was written in, so
  equal addresses print alike. `parse(print(a)) = a` up to key order. Messages never quote the address: an offset says
  where.
- **Positional values** (a form's `args`) come before its keyword params, in order: an expression's operands,
  `(filter :test (> (prop b-factor) 60))`. Which forms take them is the language's that reads the form; the tree reads
  and prints them. A positional value after a keyword is `repr.tree.address.form`. **Operator heads**: `OperatorKinds`
  (`=`, `!=`, `<`, `<=`, `>`, `>=`) head a form beside a kind; never a node's kind in a tree (`KindPattern` is
  unchanged). Why: a predicate nests deep and reads as MolQL's.
- **A numeric-looking key is a number**: `(chain :id 1)` compares the number 1 and never matches a string id `"1"`;
  quote it to match one, `(chain :id "1")`. The atoms' rule decides, not the param's type (a form is read without a
  language).
- **The child index**: a lookup by id (`resolveAddress`, and inside `repr` `childIndex` and `childById` of
  `tree/select.ts`, not exported by `repr/tree`; the grammar, its reader and its printing are `tree/address.ts`'s) scans
  up to `ChildIndexThreshold` (8) children; past it, a native `Map` from id to position, built on the first lookup and
  cached per children array in a `WeakMap`. The first of two siblings with one id wins, as a scan. Why: an edit's path
  copy makes a new array, indexed again on its first lookup, O(fan-out) as the copy was; no persistent collection is
  needed, since an insert shifts every later position.
- **Selection** (`selectAddress`) is bounded: a required `limit`, `maxDepth`, a `signal` and a `deadline`; more is an
  issue, never a truncation. Kinds and params of forms are checked against the caller's when given.
- **The form-resolver table** (`SelectOptions.resolvers`, by form kind): a resolver receives what the prefix names
  (`Named`: `{ kind: 'nodes', matches }` or `{ kind: 'other', type, value }`) with the caller's `limit`, `maxDepth`,
  `signal` and `deadline`, and returns a result or issues. A form without a resolver is plain child selection
  (`matchesForm`), which applies to nodes only; an id, a resolver-less form or `/*` after a result that is not nodes is
  `repr.tree.address.resolver`. Why: one grammar, each language deciding what its forms mean.
- **`exactAddress`** reads a string or an address atom (by its text) and gives the canonical printing of an exact
  one-node address, else undefined: a ref as normalized and as written read alike.
- **A selected node's address is segments**: ids, or a form where a resolver names a node no id path does
  (`/data/genes/(node :key T1)`, a dynamic node).
- **A resolver's errors fail the selection; its warnings and infos are carried** into the selection's issues. Its
  `complete: false` and `pending` are carried too, reserved for evaluation over data read by region.
- **Staged selection** (a pattern with a resolved form) goes segment by segment: the `limit` bounds the final matches,
  not a step's; the signal and the deadline are read between steps and every `CancelEvery` nodes inside them and the
  `/*` walk, which keeps one path stack per root. Without resolvers in the pattern, the walk is the plain one (one path
  stack, an address copied per match).
- **Matching** (`matchesForm`): the same atom (`Object.is`), an atom held by a list param, an equal list, or a node
  fitting a nested form. Defaults are not applied.
- **Relative addresses**: `relative = ("." ("/" step)* | ".." ("/" "..")* ("/" step)*) ["/*"]`: `.`, `./a/b`, `../c`,
  `../../c/*`. Its pattern has `up` (`AddressPattern.up`: absent for an address from the root, else the count of `..`,
  `.` 0); printed canonically (`printPattern`), its atom equal and hashed by that text, never equal to an absolute one.
  - **One base**: a relative address names a node from its holder, the node whose value holds it;
    `resolveRelative(pattern, holder)` gives the absolute pattern. In a patch op's value, the holder is the node the op
    writes, at its place in the dry run: a `set`'s target, an inserted or replacing node and its descendants by their
    ids. Content with no address (a node in a slot, a data form child) has no base, and a step above the root names
    nothing: both `repr.tree.address.relative`.
  - **Read only where asked** (`parseAddress`'s `relative`; `address()`, the codecs and normalization ask): every other
    reader gets `repr.tree.address.relative`. Why: a reader that rebuilds an address from `segments` would read a
    relative one as from the root; one rule keeps every such reader safe without a change.
  - **Unresolved, it names nothing**: `isExactAddress` false, `exactAddress` undefined, `matchesAddress` false,
    `selectAddress` `repr.tree.address.relative`. A relative address inside a form of another (`/a/(f :x ./b)`) is
    `repr.tree.address.relative` too: a nested address is part of the outer one, which has no holder of its own.

## Issues

- **One shape**: `{ code, severity, message, hint?, offset?, path?, address?, count?, places? }`; `count` and `places`
  (the first ten) are for deduplicated issues. `code` is stable and namespaced (`repr.tree.*`, `repr.schema.*`,
  `repr.schema.language.*`, `repr.codec.*`); `severity` is the code's, from its catalog: `error` the input is invalid,
  `warning` something is lost (kept, skipped, not reported), `info` never changes what is drawn. `path` is the step path
  (`['children', 3, 'params', 'x']`); `address` is beside it where the place has one.
- **Catalogs** (`defineIssues`): each code with its severity, description and hint; a test fails on a code used in a
  source and not cataloged. Messages name only the language's vocabulary, never what the input wrote.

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

## Codecs

- **The interface** (`codec/codec.ts`): `encode`, `decode` (never throws: issues), `typedColumns`, `elides`. The
  guarantees: `decode(encode(x))` normalized is `x` (by revision: remarks too) unless the codec elides; `encode` is
  deterministic. `checkCodec(codec, { remarks: false })` holds a reader that skips remarks (the S-expression's people's
  printing) to the meaning hash only.
- **The conformance suite** (`codec/conformance.ts`) is data and a function (`checkCodec`), no test framework, so a
  codec elsewhere runs the same suite from its own test. Its trees cover every atom, odd keys, slots, data forms, custom
  data, extension kinds, columns of every element type with their edge values, NaNs with a payload and a sign bit,
  columns in custom data and in an `any` param, a table, the atom objects at every value position (a param, a list, a
  record, custom data, a data form's args, a table's extra column) with the names, numbers and units a spelling might
  get wrong, remarks at every anchor and place (two at one anchor, a comment without text or with data, a tool's data
  with atom objects and a column, anchors gone, an arg anchor before an arg that is a form, texts with lines, blank
  lines, brackets and `;`), and a deep tree; its columns are short (at most 8 values).
- **Where a column is plain and where tagged**: given the language (`language`, `languages` options), an encoder writes
  a column in a declared column param (a table's declared columns included; `declaredColumnPlaces`) as a plain list,
  which normalization types on read. Every other column (in `custom`, an `any` param, an undeclared table column, or all
  of them without a language) is tagged, and decodes typed with no language. Why: JSON stays plain where a reader knows
  the language, and no column is ever lost to a plain array nothing types.
- **Where an atom is plain**: the same places mark an address atom in a declared plain `ref` slot
  (`declaredColumnPlaces`, a list's, record's, union's or table's included): JSON writes its text as a plain string, the
  S-expression printer a word (Atoms' spelling), and normalization makes it the atom again. Everywhere else, and without
  a language, it is tagged: in a union whose member for its text is not a plain ref (a `string` first), and in a
  container an untyped place (custom, `any`, an undeclared param or arg) holds too, the same object (a codec writes it
  once; a column there is tagged too). MessagePack and CBOR take no language and always tag it (`0x1d`, the block's
  address tag); so do archives (read back with no language). The tagged JSON and the binary spellings carry no dialect:
  the dialects are the text's.
- **JSON** (`codecs/json`): `{ kind, id?, params?, custom?, children?, args?, remarks? }`; atoms JSON lacks as
  `{ "$number": "NaN" | "Infinity" | "-Infinity" | "-0" }` and `{ "$bigint": "…" }`; the atom objects `{ "$sym": "a" }`,
  `{ "$q": [7.1, "uM"] }` (the number by the `$number` rule), `{ "$addr": "/a/b" }` (relative text too: `"../a"`),
  `{ "$bytes": "<base-64>" }` (malformed: `repr.tree.value.tag`; an address that does not parse, its own
  `repr.tree.address.*` issue with the offset into it); a plain column a plain array, a float column's NaN `null` (its
  infinities and -0 tagged), a category's values strings and `null`; a tagged column
  `{ "$column": "int32", "values": […] }` or `{ "$column": "category", "dict": […], "codes": […] }` (malformed:
  `repr.tree.value.tag`). Strict: a key given twice in an object is `repr.codec.json.duplicate_key` (JSON.parse would
  keep the last silently), every issue with its path; a byte order mark skipped.
- **Remarks in JSON, MessagePack and CBOR** (`codec/remarks.ts`): a node's `remarks` key, after `args`, a list of
  `{ type, text?, data?, at }`, `at` as `"head"`, `"tail"`, `{ "key": …, "where"?: "custom" }` (a params key without
  `where`: an anchor has one spelling, `anchorOf`) or `{ "arg": … }`; `data` a record encoded with no language (its
  columns and atoms tagged). The readers take the entries as remarks by position, never as nodes; a malformed one (an
  object with `kind`, a type not a word, a text not a string, data not a record, an anchor of another shape, another
  key) is `repr.tree.node.shape` at its path. A record is a plain map, so data that is an atom, a column or a node is no
  record; a malformed extension or tag as data is `repr.tree.value.tag` at its path.
- **S-expressions** (`codecs/sexpr`: `read.ts` the reader, `print.ts` the printer, `sexpr.ts` the grammar and the
  codec): one grammar, one reader, two printings of `sexprCodec`. Why: two readers of one grammar would drift.
  `(kind id :param value … :$custom (…) child …)`; one line when it fits in 80 columns, else one argument a line; a word
  opening with `/` is an address, read through its forms (a string, an address atom under `typed`). Words read and print
  in the codec's dialect (Atoms' spelling); the tagged atom forms `(:$sym a)`, `(:$q nan uM)`, `(:$addr "/a/b")`,
  `(:$bytes "AQI=")` read the same in both, as `(:$column …)` does (malformed: `repr.tree.value.tag`). A plain column
  prints as a list, a tagged one as `(:$column int32 :values [1 2])` or
  `(:$column category :dict [a b] :codes [0 1 -1])`, in the people's printing up to the head (8 by default); past it a
  column is elided in a brace form, `{float32 × 3,000,000: 0.5 0.5 … …}`, which no value reads as (braces are reserved)
  and the reader refuses (`repr.codec.sexpr.elided`). Data forms are read as such when the reader is told their kinds
  (`dataForms`).
  - **The people's** (the default; docs, tests, agents): columns elided past their head, remarks skipped on reading
    (`elides: true`, conformance by meaning). Never stored: its reader refuses the brace form.
  - **The stored** (`sexprCodec({ stored: true })`, `elides: false`): every column whole (`head` ignored), every remark
    printed (`remarks` ignored) and read back (`ReadOptions.remarks`), so `decode(encode(x))` is `x` by both hashes and
    the conformance suite holds whole by revision. A stored text is a document; a bound on inline size is the language's
    (one that keeps bulk outside writes references), not the codec's.
  - **Floats**, in both printings: a float64 by JavaScript's shortest text, a float32 (a column's element) by the
    shortest decimal that reads back to the same float32 bits (at most 9 digits; at a power of two the nearest decimal
    or one unit beside it: `float32Text` in `util/number`), not its float64's; NaN `nan` (canonical: a column's payload
    is not kept), `+inf`, `-inf`, `-0`. Why: a float32 printed through its float64 takes up to 17 digits.
  - **Canonical order** (`PrintOptions.order`: `held`, the default, as each record holds its keys; or `declared`,
    `order.ts`): a node's params in its kind's declared order (by `PrintOptions.language` and the languages its slots
    name), a declared record's fields and a table's columns likewise, every key nothing declares after them (custom
    data, an `any`, an extension's params, all without a language) sorted as the hash sorts. The printer passes each
    place's declaration down as it walks, so a record shared by two places prints as two equal copies would. Why: equal
    trees of one language print alike, so line diffs of stored texts stay small. Key order is not part of a tree's
    identity (the hash sorts keys): a language that needs an order of columns states it as data (a list).
  - **Remarks** (`codecs/sexpr/remarks.ts`) print unless `PrintOptions.remarks` is `false` (`comments`: comments only, a
    people's view): `head` before the node's form (by whoever prints it), a key's before its keyword (a custom key's
    inside `:$custom`), an arg's before that value, `tail` before the closing bracket. One comment with text (no `\r`)
    and no data at an anchor prints as `;` lines (`; ` a line, `;` an empty one; a form holding one never prints on one
    line, and its bracket goes on the next line); a second at that anchor, a comment without text or with data, and any
    other remark print as `(@type "text" :key value …)`, the data its pairs. Where the place cannot say the anchor (a
    key unset, an arg gone: at the tail; an arg anchor before an arg that is a form, whose head comes first) the form
    adds `:$at` (`"head"`, `"tail"`, `(:key "k" :where "custom")`, `(:arg 0)`; `$` keeps it apart from data keys).
    `printSexprLine` prints comments as forms.
  - **Read only when asked** (`ReadOptions.remarks`; the stored codec's): a run of `;` lines on adjacent lines is one
    comment remark (a blank `;` line an empty line of its text), a `(@type …)` form a remark as written, each at the
    anchor its place gives (before a child or a node's form its head; before a keyword that key's; inside a non-node
    value (a tagged column or atom included) the key's or arg's holding it; inside a remark form, that remark's anchor,
    after it (remarks do not nest); before a data form's positional value that arg's; at the end the tail; before the
    root its head) unless its `:$at` says; a malformed form (a second `:$at` too) is `repr.codec.sexpr.shape`. The
    default reader skips `;` comments and `(@…)` forms (at the reader, wherever they stand), so reading a text without
    remarks gives its meaning alone.
- **MessagePack** (`codecs/msgpack`, `MsgPackCodec`, a `Codec<Uint8Array>`), on `data/msgpack`'s `encodeMsgPack` and
  `decodeMsgPack`/`parseMsgPackValue` and their extension hooks. A node is a map
  `{ kind, id?, params?, custom?, children?, args?, remarks? }` (keys in that order), a list an array, a record a map
  without `kind`: JSON's shape, so `json(msgpack(x))` is `json(x)`; a reader tells the encodings apart by the first byte
  (a map, never `{`). What MessagePack lacks is an extension (type, payload): `0x10` NaN, ±Infinity, -0 (one byte: 0
  NaN, 1 +Infinity, 2 -Infinity, 3 -0); `0x11`–`0x18` a typed column (the elements' bytes, little-endian: int8, uint8,
  int16, uint16, int32, uint32, float32, float64); `0x19` a category column (u32 dictionary size; each entry a u32 byte
  length and its UTF-8; the int32 codes); `0x1a` a bigint (its decimal digits); `0x1b` a symbol (its name, UTF-8),
  `0x1c` a quantity (its float64, little-endian, then its unit, UTF-8), `0x1d` an address (its canonical text, UTF-8,
  relative or not); bytes are MessagePack's `bin`. Why: `encodeMsgPack` writes a non-finite number as nil and -0 as 0,
  and has no bigint; the specials are one byte, being rare. A column is always tagged (`typedColumns: true`).
  - **Zero copy**: the encoder writes a column's bytes where they are; the wire is little-endian, a big-endian host
    byte-swaps a copy on both sides (`swapBytes`). The decoder gives a column as a view into its input where the
    payload's offset is a multiple of the element size, else one copy; never writing into its input, so a float column
    holding a NaN is copied (the tree makes NaN canonical in a column it owns; a foreign encoder may write a payload). A
    tree decoded in place shares its input's memory: the caller does not change the input afterwards.
  - **Reading what is not a tree**: `decode` never throws. Bytes that are not one MessagePack value are
    `repr.codec.msgpack.syntax` with the offset reached; only the parser's stack overflow is `repr.tree.depth_exceeded`;
    a key given twice is `repr.codec.msgpack.duplicate_key`, a key not a string `repr.codec.msgpack.key_type` (a second
    pass finds them, the decoder keeping the last and stringifying), each with offset and path. A decoded value that is
    no tree has the JSON codec's issues (a `bin` is bytes, never a column: only an extension the decoder made is; a
    malformed extension is `repr.tree.value.tag`). Strings are read as values (a leading U+FEFF kept), the extensions'
    UTF-8 strict; encoding refuses a lone surrogate (it throws): UTF-8 cannot hold it.
  - **The column extensions for a plain value** (`msgPackColumnDecoder`, a `MsgPackExtDecoder`): `0x10` and
    `0x11`–`0x19` read as above, a payload that does not read throws, any other type (the bigint and the atom objects'
    `0x1a`–`0x1d` among them) is the decoder's `{ type, data }`; maps stay maps, never nodes. Why: a reader of records
    (a table as MessagePack) keeps typed columns without the tree's meaning of `kind`.
- **CBOR** (`codecs/cbor`, `cborCodec(options)`, `CborCodec` its defaults, a `Codec<Uint8Array>`), on `data/cbor`'s
  `encodeCbor` and `decodeCbor` and their tag hooks. The shape is MessagePack's: a node is a map
  `{ kind, id?, params?, custom?, children?, args?, remarks? }` (keys in that order) under the **node tag**, a record a
  map with no tag, a list an array; so a reader with no tag table sees maps, and `json(cbor(x))` is `json(x)`. A node
  tag over anything but a map is `repr.tree.value.tag`; a map with no tag where a node stands is `repr.tree.node.shape`
  (its hint names the node tag expected: the base), and one holding `kind` where a record stands
  `repr.tree.value.reserved_key`.
  - **Atoms are CBOR's where it has them**: a number an integer when a safe integer and not -0, else a float64; NaN
    (one: `f97e00`), ±Infinity and -0 half floats; a bigint a bignum (tags 2, 3) always, and an integer a foreign
    encoder wrote past ±2^53 a bigint (a re-encoder that writes `5n` as the integer 5 makes it a number: the codec's
    limit); half and single floats read as numbers; a string a text string (UTF-8; a lone surrogate throws on write);
    bytes a byte string. Why: CBOR has them, and a reader with no tag table reads them.
  - **The tag block**: what CBOR lacks is eight tags from `CborOptions.tagBase`: `+0` the node, `+1` a symbol (its
    name), `+2` a quantity (`[value, unit]`), `+3` an address (its canonical text, relative or not), `+4` a category
    column (`[dict, codes]`, codes an int32 typed array); `+5`–`+7` spare (`CborTreeTag`). The default base
    (`DefaultCborTagBase`, 45504–45511, `0xb1c0`) is in IANA's first-come first-served range (32768 and up), below 65536
    so a node's tag is three bytes; checked free in the registry, not registered; a holder that writes documents names
    the base it used beside them. A block over a tag CBOR defines (2, 3, 64–87, 55799) throws. Why: CBOR's tag space is
    open and registered, so an extension's values stay apart from another's.
  - **Columns**: RFC 8746's little-endian typed-array tags over a byte string (uint8 64, int8 72, uint16 69, int16 77,
    uint32 70, int32 78, float32 85, float64 86), written where the bytes lie and read as MessagePack's are (a view
    where aligned, else one copy; a float column with a NaN copied; never writing the input). From a foreign encoder:
    the big-endian tags (65, 66, 73, 74, 81, 82) with a swap, uint8-clamped (68) as uint8; the 64-bit integer, float16
    and float128 tags are `repr.codec.cbor.tag` (no column holds them). A byte string under no tag is bytes, never a
    column. A column is always tagged (`typedColumns: true`).
  - **The self-describe prefix** (tag 55799, `d9d9f7`) is written by default (`selfDescribe: true`) and skipped on read
    wherever it stands (RFC 8949 §3.4.6 allows it on any item, not only the first), so a reader tells CBOR, MessagePack
    and JSON apart by their first bytes. Without it a tag's head (`0xd8`–`0xdb`) is also a MessagePack head (fixext 16,
    str 8/16/32): sniffing then holds only for a tree, whose MessagePack starts with a map.
  - **Reading what is not a tree**: `decode` never throws. Bytes that are not one CBOR item (truncated, bad UTF-8,
    reserved additional information, a break outside an indefinite item, bytes after it) are `repr.codec.cbor.syntax`; a
    key given twice `repr.codec.cbor.duplicate_key`; a key not a text string `repr.codec.cbor.key_type`; a tag the tree
    has no value for (an unknown one, a spare of the block, a refused typed array, a document of another base)
    `repr.codec.cbor.tag`, each with its offset (the decoder stops at the first: no path); nesting past the decoder's
    bound `repr.tree.depth_exceeded`. A known tag over content that does not read is `repr.tree.value.tag` at its path;
    `undefined` and the other simple values `repr.tree.value.shape`. Indefinite lengths are read, never written.
  - **For a plain value**: `data/cbor`'s `cborColumnDecoder` and `cborColumnEncoder` read and write the typed-array
    tags; the block's tags are the codec's.

## Builder

- **`createBuilder(language)`**: a kind's method on the bodies of the kinds it sits under, an id as the kind says, its
  params the description's `ParamValues` (a column takes its typed array or a plain array; a number with a unit a number
  or a quantity string). Misuse is a type error where it is written, and thrown at run time where types do not reach (an
  id twice under one parent, a malformed id, a kind under the wrong parent).
- **It builds the normalized tree**: `root` and `forms` return what `normalize` gives, so a built tree and the same tree
  read from JSON are equal. `check` is `validate`. Printing is the codecs' (`printSexpr`).
- **Handles are addresses**: a kind's method returns the new node's address (`/data/p53`) when it has one (an id under
  the root or under a node with an address), else `undefined`; the types say which (a slot's body, or a body under a
  node without an id, builds no addresses). A language's builder wraps them.
- **It imports `tree` and `schema` only** (a test): a script that writes specs loads no codec and no language.

## Patches

`repr/patch` (`patch/`; entry `repr/patch.ts`). Git's model: revisions are the truth, patches derived.

- **A revision** is an immutable root named by `revisionOf` (Identity: both hashes; its `hashNode` when it has no
  remarks). A patch is what `diff(a, b)` says takes `a` to `b`, or what a writer asks for; applying one gives a
  revision, and the revision is what a history records (its patch from a parent is `diff(parent, root)` when wanted).
  The core has no commit type and no undo stack: a holder's history is its own. The hash (MurmurHash3) names revisions
  and is no security boundary.
- **A patch**: `{ ops, base?, result? }`, no metadata (that is its holder's). Checks in order: `result` equal to the
  root's revision is already applied (`changed: false`, the caller's root, no inverse); else a `base` that is not the
  root's revision is `repr.patch.stale` (never rebased automatically); else, with `requireBase`, no `base` is
  `repr.patch.base`. `changed` and the result's `revision` are by `revisionOf`: a remark-only patch is a change, not
  already applied.
- **Eight ops** by address of ids (`[]` the root; an applied op never targets a form or `/*`): `set` and `unset` one key
  (`where` params by default, or custom; a record param set whole; an equal value, by `sameRevision`, or an absent key
  is a no-op keeping the node; a reserved key `repr.patch.key`); `insert` a node with an id unique among its new
  siblings at a `place` (after a sibling, first with `after: null`, or last); `remove` a subtree; `move` to a parent and
  place, `rename` giving a new id (never under itself: `repr.patch.cycle`); `replace` a whole node keeping its id, its
  kind free (equal by both hashes: a no-op keeping the old object; equal by meaning only: the `remark` ops between the
  two, the node kept, reported in `Changes.remarks` alone); `remark` (`{ at, path?, remarks }`) sets the remark list of
  the node at `at` whole, or with `path` of a node inside its values (`['params', 'q']`, `['args', 0]`, deeper through
  lists, records and a node's `params`, `custom` and `args`, and `['children', i]` to a child without an id (one with an
  id is reached by its address: `repr.patch.op`); never through `remarks`); an empty list takes them all, an equal one
  is a no-op, its inverse sets the old list; a malformed list or path `repr.patch.op`, a path to no node
  `repr.patch.target`. Every other op keeps a node's remarks with their anchors (`set`, `unset`, `move` and its rename);
  `replace` writes the new node's (a writer that keeps them copies them), `remove` takes them with the subtree, a `set`
  writes those inside its value. No op moves a remark, so every inverse restores them with the rest. On the root: `set`,
  `unset`, `set-rows`, `replace` and `remark` only (`repr.patch.op`). Under a parent with any child without an id,
  `insert`, `remove` and `move` are `repr.patch.unaddressable`: a position after a sibling cannot be restored among
  siblings with no names, so that parent changes by `replace`.
- **`set-rows`** (`{ at, key, where?, path?, rows, values }`, `patch/rows.ts`) writes some rows of a column, its length
  kept: the column at `key`, or with `path` one inside its value (a table's or record's, through records and lists,
  never a node; `valueAtPath`, the one path walker of `repr`); `rows` a range `{ from, count }` or sorted unique
  `{ rows: Int32Array }`; `values` one a row in their order, a column of the column's element type (with a language, a
  plain list the column declared at the path types). A category takes a category's values (every code in its dictionary
  or -1); written floats' NaN is the canonical NaN. `repr.patch.rows`: no column there, another element type, a row out
  of the column, rows not sorted and unique, values of another length, a category code out of its dictionary, a list
  that does not fit the declared column; malformed rows, a path, or values not a column where no declared column types a
  list (without a language, or under a union or `any`) `repr.patch.op`. A length change, or another element type, is a
  `set` of the whole column. Why: a few rows of a large column travel as those rows, and their inverse as the rows
  overwritten. Its inverse is a `set-rows` at the same rows with the values it overwrote. A `set-rows` whose rows
  already hold its values is a no-op (no copy, no inverse): a numeric column by bytes (NaN canonical: -0 is not 0), a
  category by its strings.
  - **Categories are canonical** (Values): `set-rows` assumes it. A column built with `new CategoryColumn` with unused
    or repeated dictionary entries is misuse: its no-op test and its inverse read strings, so the inverse gives the
    values back but not the hash.
  - **Copy once a patch**: the first `set-rows` of a patch on a column copies it into the draft (the tree never mutates
    a column it owns), held with where it is; its later ones write that copy in place (a category's new strings at the
    end of its dictionary). The copy stays out of the caches until it is the tree's: a `finalize` of its node or above
    (a `replace` or `remove` above it, the end), or a `set` or `unset` of its key, seals it (the op reads it whole,
    hashes or keeps it), a category made canonical then, once (O(rows of the column)), and a later `set-rows` copies
    again. A move's height check reads the draft without sealing. Why: hashes are cached per column object, and one
    taken before a write would stay wrong for good.
  - **Cost**: an apply pays one copy and the new column's hash; the compare only when the hashes agree (`changes()`).
    1,000 rows into a 10^7-row float32 column, dense or sparse, about 23.5 ms (a copy 1–3 ms, a hash 22 ms), against
    22–36 ms for a whole `set` of the same rows plus the writer's copy; a 10^7-row category about 30 ms for one write or
    ten in a patch (`rows.heavy.test.ts`, which counts one whole-column copy and one hash).
- **All or nothing** (`patch/work.ts`): a draft over the root holds the nodes along the touched paths, each knowing its
  origin (the old root's node and address, or made). Every op is checked whole before it changes anything, and the first
  refused op refuses the patch: the caller's root is never touched. `finalize` shares every untouched subtree. Bounds:
  `maxOps` (10,000; `Infinity` for a diff, so law 1 holds on any diff, `repr.patch.limit`), and depth(parent) +
  height(node), a value's nesting counted, at most `MaxDepth` (`repr.patch.depth`). A materialized parent keeps its kids
  by id in a `Map` (the first of two with one id) and a count of kids without one, so a lookup, a taken id, a place and
  the addressable check are O(1) and many ops on one wide parent are not quadratic (a splice stays O(fan-out)).
- **The inverse** is each op's inverse against the state just before it, in reverse order, with `base` the new revision
  and `result` the old.
- **With a language** (`ApplyOptions.language`, slots through `validate.languages`), in order after the ops (refs
  following, the index and link integrity run without one too, on address atoms):
  - **Normalization** of what the patch made: an inserted or replaced node by `normalize`, a `set` value against its
    kind's param by `normalizeValue`, a `set-rows`'s values by the column declared at its key and path (a plain list to
    its typed array; a category's missing values typed, for validation to say). It costs what the patch made. Without a
    language nothing is normalized.
  - **Refs follow a move or a rename**, op by op, so a ref an earlier op wrote follows a later move. A ref is an address
    atom anywhere (params, custom data, `any`, lists, records, maps, tables, data forms' args and slots), with or
    without a language; and, with one, an address string in a value typed `ref` (not with `in`) in params, inside lists,
    records, maps, unions (the member validation would choose), tables, data forms' args and slots. A string anywhere
    else is never a ref, and nothing in remarks is (a node's remarks are never walked, nor a stored `remark` op's
    `remarks` in an untyped place). With a language, a value whose type cannot hold an atom in a valid tree
    (`list<number>`, a record of strings: not a plain ref, `any`, a slot, a table or a container of one) is not walked,
    so an atom there (refused by validation) is no ref; a large typed number list costs nothing (20 lists of 10,000
    numbers: 0.009 ms). A ref matches by its leading id run, forms after it kept; addresses nested in its forms follow
    too. A rewritten atom stays an atom, a rewritten string a string, printed canonically; an untouched one keeps its
    spelling. Without a language only atoms are rewritten, and the result says so: `refs: 'rewritten'` when a move
    rewrote one, else `refs: 'not-rewritten'`; with one, no `refs`. It speaks of atoms only: in a tree not normalized
    (refs as strings in typed slots) a move without a language leaves the string refs naming the old addresses under
    either value, so a caller holding such a tree normalizes it first or applies with the language.
  - **Relative refs** resolve against their holder (Addresses, Relative addresses), in the ref index and in link
    integrity: a site's runs are its holder's address resolved. One whose holder and target move together is unchanged
    (it names the same node from where its holder is now); one whose holder or target moves apart is rewritten as the
    relative address from its holder's place to its target's, kept relative, the addresses nested in its forms rewritten
    as a ref's. Why: the ref follows what it named, as an absolute one does, and stays readable where its holder is.
    Unresolved (no base, above the root), it names nothing: written by a patch, it dangles. An apply keeps a revision's
    relative sites apart from its index by first id and reads them from where their holders are now, so a tree without
    one costs nothing more. The inverse's restoring sets follow a relative ref's holder through the inverse's moves;
    merge's dependencies read it from its holder.
  - **A stored patch's `at` and `parent` are from the root**: a relative one is `repr.patch.op`. Why: no holder stands
    for them in a stored patch; only an override patch language reads them relative to an instance.
  - **A stored patch** (a slot of a patch language) is walked by its own rule, not by its params' types: `at` and
    `parent`; the refs of an embedded node, by the target language; a `set` value when the target language types its key
    as a ref in any kind that has it. Typing reads the language alone, never the spec: whether a value is a ref never
    changes under a patch, so a move takes along the same refs forward and back, and no edit walks the steps again. The
    dry run (the spec with the step's earlier ops applied) decides only what a ref names: `at` and `parent` before their
    op, an embedded node's and a `set` value's refs through it. A stored patch inside an op's node or value has its own
    dry run, started from that op's state. So a step that inserts a node and sets a key on it is not dangling, and a
    stored patch follows renames and counts in link integrity as any ref: left dangling or rebound, it refuses. An op of
    a step that does not apply after the edit (its target gone, its sibling renamed, its own move refused) is the step's
    to report, never a refusal of the edit that caused it. `place.after` (a bare sibling id) is not rewritten. Without a
    language a stored patch's atoms are refs too (its strings are not), and with no target language to run its steps
    they resolve against the spec's root: an atom naming a node its own earlier op inserts dangles without a language
    (refused unless `allowDangling`) and is accepted with one, and merge's dependencies read it the same way.
  - **The ref index** (`patch/ref-index.ts`, internal): `RefIndex` answers `under(prefix)` and `dangling()`, on plain
    `Map`s, cached per root, language (or none: atoms only) and options. Why plain maps: at 10,000 refs a persistent
    `HashMap` (`data/immutable`) buys nothing. A site is keyed in its node by where it is: a param's key, custom data's
    and a data form's args' marked apart (`siteKey`), so a set, an unset and a rewrite of custom data or args are
    tracked as a param's are. Its sites are kept in chunks by node object (a node's own sites, a chunk per child that
    has any): `derive` walks only the paths the ops changed and shares every chunk of a node that is the same object at
    the same position (a subtree without sites is skipped at any position; no site reads the root, a stored patch's
    included; `derive` is by identity and position and reads no `Changes`). Cost: on 10,000 refs, deriving about 0.3 ms
    against 4.5 ms to build.
    - **Pending**: `applyPatch` leaves the new root's index pending when the old root has one: the nearest index that
      exists, never another pending one, derived when the next apply (or a read) needs it, so a chain of applies builds
      once and a run of sets that read no index walks nothing. Why: walking every step on each set costs 3–30 ms on a
      10,000-ref spec. A pending entry keeps that index alive (its root, chunks and caches): one revision, however long
      the run.
    - **Lookups**: `under` groups the sites by first id on the first query with a prefix. The caches hit only for the
      same `validate` object a caller passes (held weakly). A site's `path` holds child indices, so an insert or remove
      in a wide parent rebuilds the sites of its later siblings (nothing reads `path`).
    - **An apply's refs** (`LiveRefs`), derived across its ops: the old root's index for what the ops left alone (a site
      counts while its node is where the moves so far put it, still the old root's, and its key untouched), and an
      overlay, by the draft that holds it, for each key an op set or a rewrite changed and each node an op made. The old
      root's index is built only when an op changes an address (a move to another parent, a rename, an insert, a remove,
      a replace); a patch of sets and reorders builds none. It is built with or without a language (without one it reads
      atoms only). Cost: normalized refs add about 5% to the build.
  - **Validation** (`validateChanges` in `repr/schema`, on the net `Changes`): a made node whole (its subtree, kept
    children under a changed kind included, its parent rule, a root's kind); a node whose params changed, for the
    changed keys and that no unset key is required (a key `set-rows` alone changed: its written rows only, never the
    whole column, a category's missing values by row; a table's key column, or a column no declaration types at its path
    (a union, `any`), the whole value, as a `set` of it); a moved node, for its parent rule; a changed child list, for
    the uniqueness of the ids the change brought. A path copy is checked for nothing, so an error present before is
    never reported again and only what the patch introduced refuses it.
  - **Link integrity**, the old root against the new, never op by op, with or without a language (without one, of atoms
    only: setting a dangling atom is refused unless `allowDangling`). Read through the apply's index: the refs the ops
    wrote, made or rewrote, and the old root's under an address the patch changed (removed, made, moved from or to). A
    stored patch's ref under none of them is not judged, though an edit may change its dry run: that is an op of the
    step not applying after the edit, the step's to report.
    - Dangling: a ref naming no node that named one in the old root or was written by the patch (made, or a key an op
      set), `repr.patch.dangling`, a warning with `allowDangling`. A ref in made content that was in the old root with
      the same value at the same place and dangled there is not written: a replace that keeps it is not refused. A node
      without an address is placed by its nearest addressed ancestor and the child positions below it.
    - Rebound: a ref the patch did not change whose target changed identity, `repr.patch.rebound` unless `allowRebind`:
      it named no node and names one now, or the node it named was removed or moved away and its address names another
      node. A ref a move rewrote is judged the same way, by what it named before and names now. Identity is lineage: the
      old root's node a draft descends from; a replacement is an edit in place (its node, and below it a node at an id
      the old node had, keep the old identity), an inserted node has none. So a remove then an insert at the address a
      ref names rebinds it, and one below what a ref names passes.
  - **The language's validators** (`validators`), last: `(before, after, changes) => issues`, an error refusing.
- **The result check**: a `result` other than the new revision is `repr.patch.result`.
- **`Changes`** (declared in `repr/schema`, re-exported here) is net: one entry a node whatever ops reached it; `made`
  and `children` in the new root, `removed` in the old (the top of each removed subtree, and a node moved into it from
  elsewhere at its own old address), `moved` from old to new; a made node is not also in `params` or `children`; a node
  removed after other ops changed it is only in `removed`; a reorder is in `children`, never `moved`; ref rewrites are
  `params` (or custom keys). `reordered` (absent when none): the parents whose kept children (under them in both roots,
  renamed or not) changed their relative order, `{ at, kind }` in the new root, each in `children` too; membership alone
  (an insert, a remove, a move in or out) is no reorder. `ParamChange.rewritten` (absent when none): the keys of `keys`
  only a ref rewrite changed, no `set`, `unset` or `set-rows` (a key set before or after its rewrite is not one), and
  whose refs a rewrite changed all name a node at the end (one whose node a later op removed is a value change: link
  integrity reads it). Both are recorded by the draft from the nodes it touched (a parent's kept kids against its
  origin's child ids), never a walk of the tree. A key `set-rows` alone changed has `rows` in its entry
  (`ParamChange.rows`, `ColumnRows` a column: its key, path, and the union of the rows written, by `OrderedSet` inside
  the apply, as a range or sorted rows); a key an op set, unset or rewrote whole, before or after, is in `keys` alone. A
  rewrite no key names (in a node's args, or in a node without an address) is an entry at the nearest addressed node
  with no keys, or, when that node has an entry already, `relinked: true` on it. `moved` is net: a node back under its
  old parent (by lineage) with its old id is no move, whatever address its parent's move gave it. `remarks` (absent when
  none): the nodes not made whose remark list changed, in the new root, `{ at }` or `{ at, path }` for a node in its
  values (a `set` that changed only the remarks inside a value: `[where, key]`; a remark op's path into a key a later
  `set` or `unset` wrote is not one). Nothing else moves for a remark-only patch: validation, link integrity and the
  validators see no change.
- **Change classes** (`classifyChanges(changes, { language? })`, `patch/classes.ts`): what kind of change, read from
  `Changes` alone in time proportional to them, so every holder that redoes the least after a patch reads the same
  classes. `ClassedChange`: `{ class, at, was?, keys?, where?, rows?, removed? }`, in this order of `Changes`:
  - `structural`: each node made (`made`) and each removed (`removed`, at its old address, `removed: true`): rebuild
    there. A node removed and another made at its address are two entries, told apart by `removed`. A node replaced and
    moved is one entry with `was`, its old address, and no move of its own: a holder drops the old state and rebuilds
    once.
  - `value`: a `params` entry's keys an op changed (`keys` but `rewritten`), with `where` and its `rows`.
  - `relink`: its `rewritten` keys (what they name is the same node at another address: re-key, recompute nothing); an
    entry of no keys or `relinked` (a rewrite in args or below a node without an address) is a keyless relink, no `keys`
    named and no `where`. Never one key in both. A keyless relink stays one when its ref names nothing at the end
    (`Changes` cannot say which ref).
  - `rename` and `reparent`, each `moved` entry at its new address, `was` its old: a rename when the old parent,
    followed through the nearest of its own or its ancestors' moves (none when one nearer was removed), is the new
    parent and nothing between that move's new address and the parent was made (a replaced parent is itself, by lineage;
    a parent inside a replaced node's new content is another; what sits above the move's new address says nothing of
    it); else a reparent (what it inherits is the holder's to read).
  - `order`: each `reordered` parent; `structural` instead when the language given declares its kind `ordered` (Schema).
  - `remark`: each node in `remarks`, once (its own list and its values' at once).

  One entry a node, class and `where`; a parent in `children` only for its children's sake has none. `diff` infers no
  move across parents and no rename, so its patches (and `merge3`'s changes) class such a change `structural`, with a
  `value` for a ref it sets, where the written patch would class `reparent` and `relink`. A node moved away from an
  address and another put back at it (its old parent removed, a new one inserted) is no move in `Changes`: the same
  address. A resource that resolves to other bytes, or a declaration of another version, is no change here: it is the
  holder's.

- **The inverse's restoring sets**: every ref the inverse's moves would take along without the forward patch having
  rewritten it gets a `set` of its key's old value at the end of the inverse. Each ref is followed from where the
  inverse has it (the new root, the op restoring its key, or the content a remove or replace restores, by lineage)
  through the inverse's later moves; one that would not end as the old root has it is set back: its key (a param, a
  custom key) set to its old value. A ref no op can set (in a node's args, or in a node without an address, a data form
  child) is set back by one replace of the node, or of its nearest addressed ancestor, as the old root has it, each of
  its refs followed from the op that restores it; that content's refs are judged against the old root (`inverseNeeds`).
  So a move back never drags a ref the move forward did not touch. Content the inverse restores is walked whole, its
  anonymous descendants too: a ref there that dangled in the old root makes the inverse need `allowDangling`.
- **The allowances turned around** (`inverseNeeds`): a patch that left refs dangling has an inverse that rebinds them
  (`allowRebind`); one that rebound refs, an inverse that needs both. The inverse also needs `allowDangling` when it
  writes a ref that dangled in the old root (a restoring set, or content it restores: an inverse's restored content is
  made, and the old root of the inverse does not hold it, so the "same place" exception cannot see it), each key it
  writes judged as the old root holds it (a restored step may hold an `at` a move rewrote, so its own dry run is not the
  old root's), and `allowRebind` when it makes again content an old root's ref named (from the inverse's side, a node it
  made). Law 3 holds with these only: the patch's own allowances are not the inverse's.
- **Issue paths**: an issue about the spec has the new root's path and address; one about an op the patch tree's
  (`['children', i, 'params', key]`, as `patchToNode` lays it out). Codes: `repr.patch.*` (`PatchIssues`).
- **`diff(a, b)`** (`patch/diff.ts`): `base` and `result` the two revisions. Merkle descent (equal revisions skipped,
  `sameRevision`: a subtree equal by meaning and other in remarks is descended into); children matched by id within a
  parent; a kept id with a changed subtree descended into. Fallbacks: a kind change, a `replace` of that node; duplicate
  ids or a child without an id among either side's children, a `replace` of the parent (the nearest node with an
  address); a root of another kind or id, a `replace` of the root. Moves within a parent are the fewest that keep the
  longest run in order (a longest increasing subsequence, O(n log n)). Emission, so every `place` is valid in order:
  removes, then `b`'s children left to right (each not in the kept run placed after its predecessor in `b`), then the
  descents. Changes of parent and renames come out as a remove and an insert. Where only remarks differ it emits
  `remark` ops: a node's own list at its address; a value equal by meaning (a param, a custom key, a data form's args)
  walked to each node whose list differs, at its path; children equal by meaning under a parent with a child without an
  id, per child (`['children', i]`) rather than a `replace`. Remarks are compared only after the meaning is equal.
- **The patch as a tree** (`patch/language.ts`): `patchToNode` lays a patch out as `(patch :base … op …)`, one child per
  op, `at` and `parent` plain address strings, a place as `:after id`, `:first true` or `:last true`, an embedded node a
  slot; `(remark :at … :path [...] :remarks [...])`, each remark a record (`type`, `text`, `data`, `at`), both `any` (a
  stored remark op's `at` follows renames as any op's; its remarks are no refs, with a language);
  `(set-rows :at … :key … :from … :count … :values …)` or `:rows (:$column int32 …)` (a list of integers read as one),
  `:where`, `:path` and `:values` (a column or a plain list) `any`. `patchLanguage(language)` describes it for a
  language (memoized; id `<id>.patch`, embedded nodes slots of the language); `AnyPatchLanguage` over none (embedded
  nodes `any`). `patchFromNode` reads it back, a malformed op `repr.patch.op` at its path.
- **The conformance suite** (`patch/conformance.ts`, `@molstar/core/repr/patch/conformance`; the atom cases in
  `conformance-atoms.ts`, `set-rows`'s in `conformance-rows.ts`: every element type dense and sparse, paths, refusals;
  the change classes' in `conformance-classes.ts`: each class, an ordered kind, and the sequences that must land in one
  class): `PatchCases`, each with its options, and `checkPatches(apply, cases?)`. A case with a language is written as
  text reads and checked on its roots normalized (a ref slot's address string its atom). It checks the result and its
  codes as expected, the root by hash, the `changes`, their `classes` (with the case's language), `inverseNeeds` and
  `refs` where a case gives them, the caller's root unchanged, and every inverse giving the root back applied with its
  `inverseNeeds` only (the case's allowances stripped). A language runs it with its own cases.

## Merge

`merge3(base, ours, theirs, options)` in `repr/patch` (`patch/merge.ts`): three-way, by node identity.

- **Only `ok: true` has a `root`**, with `changes` the net change from ours to it (`Changes`, so a holder recompiles
  only what the merge changed; the merged apply's, `reordered` and `rewritten` included). `ok: false` has the
  `conflicts` and a `partial`. Why: a caller cannot commit a merge and ignore its conflicts by accident.
- **Keyed by node**: `diff(base, ours)` and `diff(base, theirs)`, each change keyed by the address in the base it
  touches: a set's key on its node, a remove's or replace's node, an insert's new node, a reorder's parent. `diff`
  infers no move across parents and no rename, so every address it writes stands in the base, and in the other side
  unless that side removed or replaced it or above it.
- **Changes that both apply**: to different nodes, to different keys of one node; equal changes (the same value and the
  same node by `sameRevision`, the same remark list, both removed, the same new order) once. A remove under what the
  other side removed is in it.
- **Conflicts**, each row both ways round, one a key, node or parent: `set` (a key set to two values, or set and unset);
  `remove` (any change at or under what the other removed, but a remove: a set, an unset, an insert under it, a reorder
  of its children, a replace of it or under it); `insert` (one id under one parent, other content); `replace` (any
  change under it, or another replace of it); `order` (two different new orders of the children on both sides); `remark`
  (a node's remark list is one key: two different lists for one node and path, or a list set inside a value the other
  side set or unset; a remark at or under what the other removed is a `remove` conflict). `move` is reserved for a merge
  of written patches: `diff` gives no move across parents and no rename, so `merge3` never gives one. `at` is in the
  base, but for `invalid`; `ours` and `theirs` the ops of the two diffs, in their order.
- **Orders are compared as orders**, so the result never depends on which child `diff` chose to move: per parent, the
  children on both sides: kept from the base, or inserted on both with equal content. One side's new order of the kept
  children is taken, the same one once; two different ones, or a node both inserted placed two ways, conflict and ours
  is kept. Why: the merge is then symmetric up to the order of siblings one side alone inserted.
- **Placement**: a child only one side inserted (or kept while the other's remove of it conflicts) goes after its
  nearest predecessor on that side that still stands, else first; ours' before theirs' after one sibling. It never fails
  the merge.
- **Independence by node**: a change of theirs depends on theirs' changes that made what it names: the sibling its place
  names when theirs inserted it, and the targets of the refs it writes (by their id runs, under an insert or a replace
  of theirs; its atoms with or without a language, its string refs with one; every run of a ref, those of the addresses
  nested in its forms too). A stored patch's refs make none: they name nodes of its own dry run, and link integrity
  judges them. A change whose dependency is in a conflict is left out with it, listed in that conflict's `theirs`. Other
  changes to one node do not make a dependency (two keys of one node both apply).
- **Theirs as one patch on ours**, under the options (`applyPatch` with `maxOps` unbounded): removes, replaces, sets and
  unsets as they are, then per parent the merged child order by the fewest moves that keep the longest run, as `diff`
  emits them. So normalization, link integrity and the validators judge the merged root against ours: a ref of ours to
  what theirs removed, or two links making a cycle, are refused there. Nothing to apply gives ours, the same object.
- **`partial`** is ours with every change of theirs independent of every conflict, applied the same way; when that is
  refused, ours. **`invalid`**: the merged root refused, `at` the address of the first error in the merged root (or
  `[]`), `ours` empty, `theirs` every change left out, `issues` the refusal's; `partial` ours.
- **Issues**: the apply's warnings (dangling refs kept under `allowDangling`), and without a language
  `repr.patch.unvalidated` (an info): nothing was normalized or validated, and only atoms were rewritten.
- **Columns as keys**: `diff` writes a changed column as a whole `set` (never a `set-rows`), so `merge3` sees one key:
  two different writes of a column conflict as any `set`, even on disjoint rows. Why: a column is one value to `diff`,
  so one key to merge.
- **Rebase**: a stale patch `p` made on `base` is `merge3(base, current, applyPatch(base, p, options).root, options)`,
  the same options on both, so `p`'s moves rewrite refs as they would have. The host's opt-in; `repr` has no helper.

## Configuration

| Item                                                                                                | Default                                                | Why                                                                                                             |
| --------------------------------------------------------------------------------------------------- | ------------------------------------------------------ | --------------------------------------------------------------------------------------------------------------- |
| The atoms' dialect (`ReadOptions.atoms`, `PrintOptions.atoms`, `parseAddress`'s `atoms`)            | `strings`                                              | every existing text, fixture and stored patch would read differently at once                                    |
| A quantity's unit, checked by the language's units hook (`units` of `checkLanguage` and validation) | no hook: a param's `unit` unchecked, any quantity fits | units are a language's table, not the core's                                                                    |
| `PrintOptions.remarks`                                                                              | `true`: all                                            | a hand-written spec keeps its comments through any save                                                         |
| `CborOptions.tagBase`                                                                               | 45504 (`DefaultCborTagBase`, `0xb1c0`)                 | IANA's first-come first-served block, unregistered until the shapes hold; below 65536, a node's tag three bytes |
| `CborOptions.selfDescribe`                                                                          | `true`                                                 | a reader tells CBOR, MessagePack and JSON apart by their first bytes                                            |
| `sexprCodec({ stored })`                                                                            | `false`: the people's printing                         | docs, tests and agents read it; a stored text asks for the stored printing                                      |
| The printing's width                                                                                | 80 columns, fixed, no option                           | equal trees print alike, so line diffs of stored texts stay small                                               |
| `KindSpec.ordered`                                                                                  | `false`                                                | children are a set by id, so a reorder is `order` and rebuilds nothing                                          |

## Tests

`_test/` per folder.

- **Quick**: the tree (pinned hashes, columns, the atom objects at every value position through every walker and codec),
  addresses and selection, the schema (every misuse by code, severity and address; normalization; the units hook), the
  builder (`@ts-expect-error` misuse included), every codec through the conformance suite and its own cases (malformed
  input, both dialects, the stored printing whole by revision, floats exact and shortest, canonical order), remarks at
  every place and anchor through both hashes, each codec, each op, `diff` and `merge3`, the issue catalog against the
  sources, and a short seeded fuzz of the readers. Patches: the conformance suite, net `Changes`, sharing, the patch
  tree's round trip, diff's three laws and merge's laws as seeded property tests, refs as atoms with and without a
  language, `set-rows` (copy once, the no-op, 10^4 rows), and change classes (the sequences that must land in one class;
  a few oracle seeds).
- **Medium**: the float sweeps whole and the change classes' oracle over 600 seeds. Why: coverage a PR checks, past a
  second.
- **Heavy**: wall-clock bounds and scale: MessagePack and CBOR decode throughput, `hashNode` and `diff` of 10^5-node
  trees, `set-rows` into a 10^7-row column (one copy and one hash counted), the ref index's and classes' bounds, the
  long fuzz.
