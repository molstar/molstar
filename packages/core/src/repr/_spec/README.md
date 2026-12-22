# repr: the tree core

`@molstar/core/repr` (`packages/core/src/repr/`): the codec-independent tree core languages are described and written
on: one node shape, values with identity, languages as data, validation with every issue, addresses with query segments,
a typed builder. Not `@molstar/graphics/repr` (visual representations): `repr` here is a representation of a spec. This
spec is what is built: rules and their reasons.

| Folder           | What                                                                                                                                                                                                              |
| ---------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `tree/`          | the node, values and typed columns, identity, the atoms' spelling, addresses, issues                                                                                                                              |
| `schema/`        | languages as data, `checkLanguage`, validation, normalization, defaults, docs; definitions and uses validated (the instance skeleton, `exposedResolver`, the override patch language); the ops' shapes, `Changes` |
| `builder/`       | the typed builder's engine                                                                                                                                                                                        |
| `codec/`         | the codec interface and its conformance suite; no codec                                                                                                                                                           |
| `codecs/json`    | the JSON codec, the default interchange                                                                                                                                                                           |
| `codecs/sexpr`   | the S-expression's reader and its two printings: for people and stored                                                                                                                                            |
| `codecs/msgpack` | the MessagePack codec, on `data/msgpack`; its column extensions as a decoder hook                                                                                                                                 |
| `codecs/cbor`    | the CBOR codec, on `data/cbor` (its typed-array tags are `data/cbor`'s hooks)                                                                                                                                     |
| `patch/`         | revisions, patches, diff and merge; the patch language; the conformance suite                                                                                                                                     |
| `def/`           | expansion of definitions: the derived tree, its bounds, shared instances, the cache; `usesOf`                                                                                                                     |

**Imports go one way**: `tree` ← `schema` ← `builder`; `tree` ← `schema` ← `patch` ← `def`; `codec` imports `tree` and
`schema` (the conformance trees are normalized); `codecs/*` import `tree`, `schema` (where a language's declared columns
sit) and `codec`; `codecs/msgpack` also `data/msgpack` (MessagePack's encoder and decoder), `codecs/cbor` also
`data/cbor` (CBOR's). Nothing here imports outside `@molstar/core` (`data/util/hash-functions`, `data/int`,
`util/array`, `util/number`, `util/utf8`, `util/base64`, `data/msgpack` and `data/cbor` are its dependencies). Each
folder is an entry of the package (`@molstar/core/repr/tree`, …, `@molstar/core/repr/codecs/sexpr`,
`@molstar/core/repr/def`), exported as `./state` is; `patch/`'s entry is `repr/patch.ts` (as `data/int.ts` is
`data/int/`'s), the `./repr/patch` export, its suite `@molstar/core/repr/patch/conformance`. Why: a codec needs no
language and the tree needs no codec. `@molstar/io` re-exports MessagePack's encoder and decoder
(`@molstar/core/data/msgpack`) and this codec: a reader of JSON's binary twin needs no io dependency.

| File                             | What                                                                                                                                                                             |
| -------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| README.md                        | the ground: the tree, values, identity, addresses, issues, the builder, configuration, tests                                                                                     |
| [codecs.md](codecs.md)           | the atoms' spelling (two dialects) and the codecs: their interface and suite, JSON, S-expressions, MessagePack, CBOR                                                             |
| [schema.md](schema.md)           | languages as data: the schema, definitions and their parameters, validation, normalization                                                                                       |
| [definitions.md](definitions.md) | what a use may name inside its instance (the surface, exposed names, refs through a use), and expansion                                                                          |
| [patches.md](patches.md)         | revisions and patches: the ops, the index place and `child`, `set-rows`, applying, refs, link integrity, `Changes`, classes, the inverse, `diff`, the patch as a tree, its suite |
| [merge.md](merge.md)             | `merge3`: the three-way merge by node identity                                                                                                                                   |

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
  are encoded tagged ([codecs.md](codecs.md) "Codecs"), so they come back typed with no language.
- **Kinds** are words, optionally namespaced (`KindPattern`): `kind = [namespace ":"] word`,
  `namespace = word ("." word)*`, `word = [a-z][a-z0-9_-]*` (`ext:track`, `org.project:track`); one `:`, the word after
  it one word. Namespaces compare whole (`kindNamespace`): a kind is the language's own when its namespace is absent or
  the language's id, any other is foreign (`a.b` and `a.b.c` alike); a language id outside the namespace grammar writes
  its kinds bare. One pattern for node kinds in every codec, address form heads, remark types, a language's kinds, the
  exposed step and `assertPrintable` (the builder through it). Why: extension kinds stay apart from the language's and
  from each other's; a dot in the word would make `a.b:c.d` read two ways; who may extend whom is the language's, the
  tree needs only "mine or not".
- **Operator kinds** (`OperatorKinds`, `isOperatorKind`), a closed list: `=`, `!=`, `<`, `<=`, `>`, `>=`, `+`, `-`, `*`,
  `/`, `->`, `?`. A node of one is a data form (args and params, empty args absent: Identity; no id, no children, no
  namespace), wherever a data form may sit (a param, a list, a record, args, custom data, a slot, a child, the root;
  inside an address too), nested to `MaxDepth`, read and printed by every codec with no language: a caller's data forms
  are joined with them, never replace them. One with an id or children is `repr.tree.node.shape` in JSON, MessagePack
  and CBOR whether `args` is there or not, and `assertPrintable` throws. An op's own node is never one but by index
  ([patches.md](patches.md) "Patches", The index place and `child`). What each means is the language's that reads it.
  Why: an expression is a value, and a closed list keeps every reader's lexical rules fixed; no language adds to it.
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
    letter, or `/` then a letter (a rate: `0.01/h` reads as `0.01` per `h`, how people write one), then letters, digits
    and `^ * . / -` (`uM`, `eV`, `kT/nm2`, `Å`, `/s`); `7.1uM` and `0.0071mM` are two quantities, converting is an edit,
    never a normalization;
  - an **address** `AddressAtom { text, pattern }` (`address(text)`, which throws on a malformed one): a parsed address
    carried as a value, `text` its canonical printing (also its `toString`, so a ref read by `String` or a template
    literal is its address); the addresses nested in its forms are part of it;
  - **bytes** `Bytes { data }` (`bytes(data)`): a byte string the tree owns as it owns a column, apart from a `uint8`
    column (a value a row).
- **Integer ids** (`tree/ids.ts`): an id is a name, compared, looked up, sorted with `<` and printed; never added,
  averaged or used as a size, and never `a - b` (a bigint minus a number throws). Its range is 0 to 2^64 − 1 and it has
  one form, `integerId`'s: a number to 2^53 − 1, a bigint past it, so 2^53 is a bigint and `5` and `5n` are never two
  ids. `integerId` refuses a number past 2^53 − 1. The tree itself keeps the atom it was given (`5` and `5n` differ by
  hash and equality): a slot that holds ids gives them their one form. Why: a double is exact to 2^53 − 1, and past it
  two neighbouring ids become one with no message, so such a number may be another id already.
- **Each atom object is a frozen object of a private class** (`isSym`, `isQuantity`, `isAddressAtom`, `isBytes`), one
  base class for the four, so every generic object walker checks them first with one `instanceof` (`isNode` and
  `isRecord`, the hash, `valuesEqual`, a patch's path write, a value's height, normalization, validation, the encoders):
  a record can never be mistaken for one, nor forge one, and no `$` key enters the tree in memory. Why: tagged records
  in memory would enter every walker's record branch. Trees cross a realm only through a codec: `structuredClone` and
  `postMessage` drop the classes (a clone is plain records, which no check can tell), and interning is per realm. The
  classes carry a registered brand (`Symbol.for('molstar.repr.atom')`): an object with it that is not of this copy's
  classes (a second copy of the module, another bundle) makes the walkers throw, never read as a record.
- **Typed columns** (`tree/column.ts`): `Int8Array` … `Float64Array` (not `Uint8ClampedArray`, whose writes clamp),
  `BigUint64Array` (`uint64`: ids) and `CategoryColumn` (`{ dict, codes: Int32Array }`, `-1` missing). Why: real data
  without a per-value cost.
- **A `uint64` column holds ids**, apart from `NumericColumn`: `columnItem` and `columnValues` give each in its one
  form, its range is an id's, and nothing in it is missing. A signed 64-bit array is no column. Why apart: code over
  numeric columns does arithmetic, and a bigint times a number throws.
- **An element type's place in `ColumnTypes` is part of its columns' hash**: a new type goes last.
- **A category is canonical**: made by `categoryColumn` / `categoryFromCodes` only, its dictionary in the order of first
  use with no unused entry. Why: its identity is then the sequence of its values, so an encoding that writes the values
  (JSON's plain array) gives the same bytes back. `categoryFromCodes` keeps codes already canonical (one scan; an
  `Int32Array` taken as it is, as any column the tree is given) and rebuilds any other: the column is the same either
  way.
- **The tree owns a column it is given** (`toColumn`, `normalize`, the builder, and `applyPatch` for the values and
  nodes a patch carries, hashed as the tree's): no copy is made, its NaNs are made the canonical NaN in place, its hash
  is cached per column object as a node's is per node, so it is never mutated after (a `set-rows` writes a copy,
  [patches.md](patches.md) "Patches"). Why: a large column costs no copy, and its hash is computed once.
- **One NaN**: every NaN of a float column is the canonical NaN (any payload or sign bit rewritten, `canonicalColumn`,
  once per column, also before hashing and comparing). A decoder's view into its input is made so by `canonicalView`:
  one scan, never written; a NaN gives a canonical copy, none marks the view canonical. Why: identity is by bytes, and
  NaN means missing, one value; the input is not the tree's to write, and a view is scanned once.

## Identity

- **`hashNode`**: MurmurHash3 x86 128-bit (core's) over a canonical text: record keys sorted, every atom kind told
  apart, children by their hashes (Merkle), cached per node. Absent `params`, `custom`, `children` hash as empty ones;
  absent or empty `args` hash alike and are absent in every codec, so `(?)` is `{ kind: '?' }`. The seed and the text
  are pinned (a pinned test). Why: equal across key order and encodings; an unchanged subtree costs nothing.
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
  hashes, each at its place in the walk; `''` for a subtree with none. It is cached per node as the meaning hash is, so
  a subtree's "no remarks" costs nothing past its meaning hash. A node in a remark's data counts by both its hashes, so
  a tree's revision never depends on what was hashed before it. Remarks are grouped by anchor: the order among one
  anchor's remarks is data, the order across anchors is not (a text spelling prints them by anchor). Why: a holder that
  computes reads the meaning hash, so a comment edited re-runs nothing; a holder that saves or diffs reads both.
- **A revision is named by both**: `revisionOf(root)` is the meaning hash when the remark hash is empty, else
  `<meaning>+<remarks>`; a tree without remarks is named by its meaning hash alone. `sameRevision(a, b)` (two nodes, or
  two values: their nodes' remarks by place) is equal meaning and equal remarks; `remarksEqual` compares two lists. What
  decides "no change" compares so ([patches.md](patches.md) "Patches", [merge.md](merge.md) "Merge"): otherwise a change
  only in remarks would be dropped as a no-op.

## Addresses

- **Grammar**: `address = "/" | ("/" step)+ ["/*"]`, `step = id | form`, `form = "(" head value* (":" key value)* ")"`,
  `head = kind | operator`, `value = atom | list | form | address`. Read by the tree's own small reader (no codec),
  printed canonically on one line, a form's keys sorted: `(range :from 94 :to 292)` whatever order it was written in, so
  equal addresses print alike. `parse(print(a)) = a` up to key order. Messages never quote the address: an offset says
  where.
- **Positional values** (a form's `args`) come before its keyword params, in order: an expression's operands,
  `(filter :test (> (prop b-factor) 60))`. Which forms take them is the language's that reads the form; the tree reads
  and prints them. A positional value after a keyword is `repr.tree.address.form`. **Operator heads**: every operator
  kind (The tree) heads a form beside a kind, as in a tree; its head token is read as in a tree ([codecs.md](codecs.md)
  "Atoms' spelling", The head token). Why: a predicate nests deep and reads as a query language's.
- **`isUnder(a, prefix)`**: whether an address is `prefix` or below it, by ids; the one prefix test of `repr` and of a
  language on it. Why: a move or a filter by subtree asks it, and two copies drift.
- **A numeric-looking key is a number**: `(chain :id 1)` compares the number 1 and never matches a string id `"1"`;
  quote it to match one, `(chain :id "1")`. The atoms' rule decides, not the param's type (a form is read without a
  language).
- **A lookup by id** (`resolveAddress`, and every lookup inside `repr`) costs O(1) a step on a wide parent after the
  first lookup in its children, and O(fan-out) after an edit copies them; the first of two siblings with one id wins.
  Why: an edit's path copy makes a new array, and a lookup costs no more than that copy; no persistent collection is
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
- **Relative addresses**: `relative = ("." ("/" step)* | ".." ("/" "..")* ("/" step)*) ["/*"]`, its pattern with `up`
  (the count of `..`), printed canonically (`printPattern`), its atom equal and hashed by that text. It names a node
  from its holder, the node whose value holds it (`resolveRelative`); in a patch op's content, the node the op writes in
  the dry run (a `set`'s target; an inserted or replacing node, and each of its descendants itself; an `unset` carries
  no value and a remark is never a ref). Why: a part names its neighbours by where it sits, so a subtree placed
  elsewhere keeps its links; `..` only at the head, so resolving is one cut of the holder's address. No holder (content
  with no address: a slot's node, a node in a value, a node with no id and what is under it, a data form's args), a step
  above the root or a form holding one is `repr.tree.address.relative`; a node of the record kind read as a record: its
  refs are its holder's ([schema.md](schema.md) "Definitions", Record kinds). Validation reports one with no holder in
  the params and args of content with no address (a typed ref, and anywhere in an untyped value there), a node a use's
  override writes in a value included; never in a stored patch's ops (a patch language's, known by its shape: their
  content has the node the op writes), nor in custom data or in an untyped value held at an address (a node in it too):
  those are link integrity's ([patches.md](patches.md) "Patches", Relative refs), as what any ref names is. One leaving
  a body is [schema.md](schema.md) "Parameters inside a body"'s. A value validated alone (`validateValue`) has no place,
  so no holder is judged. Why: content with no address has no place to name from, the same wherever it sits; untyped
  values are read where they are, at their cost. Unresolved, it names nothing: no exact address, no match, no selection.
  It is read only where asked (`parseAddress`'s `relative`: `address()`, the codecs, normalization): a reader rebuilding
  an address from `segments` would read it from the root.

## Issues

- **One shape**: `{ code, severity, message, hint?, offset?, path?, address?, count?, places? }`; `count` and `places`
  (the first ten) are for deduplicated issues. `code` is stable and namespaced (`repr.tree.*`, `repr.schema.*`,
  `repr.schema.language.*`, `repr.schema.def.*` (definitions and uses validated), `repr.def.*` (expansion),
  `repr.codec.*`); `severity` is the code's, from its catalog: `error` the input is invalid, `warning` something is lost
  (kept, skipped, not reported), `info` never changes what is drawn. `path` is the step path
  (`['children', 3, 'params', 'x']`); `address` is beside it where the place has one.
- **Catalogs** (`defineIssues`): each code with its severity, description and hint; a test fails on a code used in a
  source and not cataloged. Messages name only the language's vocabulary, never what the input wrote.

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

## Configuration

| Item                                                                                                                                                | Default                                                            | Why                                                                                                                                                                                 |
| --------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| The atoms' dialect (`ReadOptions.atoms`, `PrintOptions.atoms`, `parseAddress`'s `atoms`)                                                            | `strings`                                                          | [codecs.md](codecs.md) "Atoms' spelling"                                                                                                                                            |
| A quantity's unit, checked by the language's units hook (`units` of `checkLanguage` and validation)                                                 | no hook: a param's `unit` unchecked, any quantity fits             | units are a language's table, not the core's                                                                                                                                        |
| `PrintOptions.remarks`                                                                                                                              | `true`: all                                                        | a hand-written spec keeps its comments through any save                                                                                                                             |
| `CborOptions.tagBase`                                                                                                                               | 45504 (`DefaultCborTagBase`, `0xb1c0`)                             | IANA's first-come first-served block, unregistered until the shapes hold; below 65536, a node's tag three bytes                                                                     |
| `CborOptions.selfDescribe`                                                                                                                          | `true`                                                             | a reader tells CBOR, MessagePack and JSON apart by their first bytes                                                                                                                |
| `sexprCodec({ stored })`                                                                                                                            | `false`: the people's printing                                     | docs, tests and agents read it; a stored text asks for the stored printing                                                                                                          |
| The people's printing's column head (`PrintOptions.head`)                                                                                           | 8 values, then the column elided                                   | docs, tests and agents read a column's start, never its bulk; the stored printing ignores it ([codecs.md](codecs.md) "Codecs", S-expressions)                                       |
| The printing's width                                                                                                                                | 80 columns, fixed, no option                                       | equal trees print alike, so line diffs of stored texts stay small                                                                                                                   |
| `ApplyOptions.maxOps`                                                                                                                               | 10,000 (`MaxOps`)                                                  | bounds the work a patch from another source can ask for, refused before any op is checked; a diff's is applied with `Infinity` ([patches.md](patches.md) "Patches", All or nothing) |
| `ValidateOptions.maxIssues`                                                                                                                         | 100                                                                | a broken input's report stays readable, and a warning says it was cut ([schema.md](schema.md) "Validation")                                                                         |
| `diff`'s bound on the walk under one parent (diagonals visited and steps along them)                                                                | 10^6 steps, internal, no option                                    | past it the parent is replaced, so `diff` stays near-linear and correct                                                                                                             |
| `KindSpec.idIsHead`                                                                                                                                 | `false`: every id printed                                          | [codecs.md](codecs.md) "Codecs", An implied id                                                                                                                                      |
| `ReadOptions.idIsHead`                                                                                                                              | none: a written id only                                            | a reader is told a language's kinds as its data forms; the codec tells its own language's                                                                                           |
| `KindSpec.ordered`                                                                                                                                  | `false`                                                            | [schema.md](schema.md) "Schema", Kinds                                                                                                                                              |
| `Language.definitions`                                                                                                                              | absent: no definitions                                             | a language opts in, naming its kinds, forms and keys; fixed words in core would be words in its tree                                                                                |
| `DefinitionsSpec.maxNesting` (the bound on nested uses; `ExpandOptions.maxNesting` a call's)                                                        | 32                                                                 | nested templates are shallow; `MaxDepth` (512) would find a cycle late                                                                                                              |
| `DefinitionsSpec.maxNodes` (the bound on placed values: nodes, list items, record fields; `ExpandOptions.maxNodes` a call's, over the derived tree) | 10^7                                                               | a hundred times a large written document; per-copy data is columns, never uses                                                                                                      |
| `DefinitionsSpec.recordKind`                                                                                                                        | absent: none; `parameters`, `with` and `exposes` hold records only | a language with no bare record names one ([schema.md](schema.md) "Definitions", Record kinds)                                                                                       |
| The def resolver (`ValidateOptions.resolve`, applying's through `ApplyOptions.validate`, `ExpandOptions.resolve`)                                   | absent: the tree's defs only                                       | a library is the host's; a global registry would be state outside the call                                                                                                          |
| `ExpandOptions.cache` (`expandCache()`)                                                                                                             | absent: instances shared within the call                           | the caller holds what outlives a call; a module cache would leak                                                                                                                    |
| `exposes`                                                                                                                                           | absent: the surface is the instance root's                         | a def's inner body can change; exposing the whole body would make every use brittle                                                                                                 |

## Tests

`_test/` per folder.

- **Quick**: the tree (pinned hashes, columns, the atom objects at every value position through every walker and codec),
  addresses and selection, the schema (every misuse by code, severity and address; normalization; the units hook;
  operator kinds declared, refused and validated as data forms), the builder (`@ts-expect-error` misuse included), every
  codec through the conformance suite and its own cases (malformed input, both dialects, the stored printing whole by
  revision, floats exact and shortest, canonical order), the CBOR writer's padding at every starting residue and element
  size and nested self-describe tags dropped at the depth bound (`data/cbor`), and `checkCodec`'s `views` on CBOR (every
  typed column and a category's codes a view of an aligned input), the S-expression reader against its fixture's corpus
  (hand-written and random texts, every conformance tree's printings, seeded mutations) in four readings (both dialects,
  remarks skipped and read, a language's data forms), remarks at every place and anchor through both hashes, each codec,
  each op, `diff` and `merge3`, the issue catalog against the sources, and a short seeded fuzz of the readers. Patches:
  the conformance suite (index places and `child`, their inverses and refusals among its cases), net `Changes`, sharing,
  the patch tree's round trip, diff's three laws ([patches.md](patches.md) "Patches", The laws of `diff`) and merge's
  laws as seeded property tests (children without ids in both generators), index ops against an oracle that edits the
  lists by hand, refs as atoms with and without a language, `set-rows` (copy once, the no-op, 10^4 rows), no empty list
  left (`empty-lists.test.ts`), and change classes (the sequences that must land in one class; a few oracle seeds).
  Definitions: every misuse of a def, a use, a hole and an override by code and address; the surface, exposed names and
  refs through uses; the placed-value bound at its exact edge; the instance skeleton's id dry run against `applyPatch`
  as a seeded property; overrides applied with exposed steps; link integrity through uses by the patch conformance suite
  (every case with its inverse) and a seeded property against an oracle that expands by uid; re-validation reading the
  uses only; a use's `def` by a plain address only, an unresolved use's override addresses by form, and an exposed step
  ending an address. Expansion: holes, defaults, chains, overrides inner to outer, a use's params and custom data over
  the root's, sharing, the cache's hits and rebuilds, the exposed table, every issue by code; each value bound at its
  exact edge (a wide list or record alone); and `expand` against an oracle that copies every use, as a seeded property;
  validation's and expansion's counts equal at the bound in every shape; each value read once an object (a call count or
  object identity per memo, a 40-times doubling refused at once); issues at the nearest addressed node; and the module
  layers' one-way imports. The last read: every def bounded, used or not, at the def; a def counted before it is keyed,
  at the same edge as validation; a language with no definitions bounded alike; relative refs with no holder by content
  kind (a slot's node, an id-less node, a data form's args, a node an override writes), never in a stored patch's ops (a
  copied patch language too), and a patch writing one, with and without a language; untyped values validated once an
  object (a read count, a 2^40 doubling at once). Record kinds: `checkLanguage`'s refusals; both spellings at every key
  through validation, expansion, link integrity and the placed bound (`conformance-records.ts`); a record-kind node held
  at many places read once an object. The S-expression printer against the string-building layout and `float32Text`
  against its string search, byte for byte (`print-identity.test.ts`: trees around the break in every printing, the
  float32 edges, every power of two and seeded bit patterns); implied ids printed and read back with and without a
  language, through the codec and a slot, and `checkLanguage`'s refusals (`implied-id.test.ts`); `isUnder`.
- **Medium**: the float sweeps whole, the change classes' oracle over 600 seeds and the skeleton's dry run over 30000,
  integrity through uses over 6000, expansion against its oracle at 100× its quick seeds, and the child places' sweeps
  at 100× their quick seeds (`places-diff`, `places-merge`, `places-property`), relative refs following moves at 100×
  theirs (`relative-property.test.ts`), the S-expression fixture's seeded sweep by a hash of each text's record, and a
  10^6-row `float32` CBOR column decoded as a view after odd-length content, and the printer's identity sweeps whole
  (more trees, 10^6 float32 bit patterns). Why: coverage a PR checks, past a second.
- **Heavy**: wall-clock bounds and scale: MessagePack and CBOR decode throughput, the S-expression reader's rate
  (`readForms` and `parseSexpr` in both dialects, on one seeded text: a bound in milliseconds, best of three, and a
  ratio to the JSON codec's decode of the same tree, which holds on any machine), the S-expression printer's
  (`print-rate.test.ts`: a column of 10^6 float32 triples and 10^5 small nodes of float32 columns, printed whole),
  `hashNode` and `diff` of 10^5-node trees, `set-rows` into a 10^7-row column (one copy and one hash counted), index ops
  under a wide parent of children without ids (`places-scale.test.ts`: a diff of 10^4 and of 10^5 such children, an
  insert by index and its inverse at 10^4), the ref index's and classes' bounds, the long fuzz; expansion: a doubling of
  uses and of an argument to 2^24 places, and of a node argument in node slots to 2^20, costing their distinct objects,
  1000 uses linear in the distinct instances, and an edit rebuilding only the instances it reaches.
- **The S-expression reader's fixture** (`codec/_test/sexpr-fixture.*`) records what the reader makes of every text (the
  tree, the issues whole, a hash of the forms), the corpus compared by text, the sweep by place (its seed fixes its
  texts): a changed record is a change of the reader's rules, reviewed as one (`--update --rules`); a new text appends
  its records (`--update`, which refuses to change or drop one), so a tree added to the conformance suite moves none.
  Why: a stored spelling's reader is its meaning.
