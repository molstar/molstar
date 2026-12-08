# Atoms: a symbol, a quantity, an address and bytes join the closed list, each kept apart from a string with no language

## Intent

A language on the tree writes names, measured values, links and opaque payloads in its specs. A reader with no
language that sees each of them as a string (`cytoplasm`, `7.1uM`, `/cell/a`) or a column (`Uint8Array`) leaves only
a language-aware pass to tell them apart, and a tool that carries a spec it cannot read (a converter, a diff, a merge, a
store) loses the difference. Four atoms make the difference part of the tree: a **symbol**, a **quantity** as written,
an **address** and **bytes**. Every spelling keeps them, the hash tells them apart, and a language's slots read them
by type (R1–R4).

## Precedents

- Clojure and EDN: taken, symbols and keywords apart from strings, a tagged literal for a value text lacks; not taken,
  reader macros and namespaced symbols with their resolution (a namespace is a language's).
- Common Lisp's reader: taken, a bare word is a symbol and a string is quoted; not taken, case folding.
- Units in spreadsheets and in UCUM: taken, a quantity holds its unit as written and converting is an edit; not taken,
  a units table in the core (the units hook stays the table's).
- CBOR's byte string and JSON Schema's `contentEncoding: base64`: taken, bytes as their own atom, base-64 in text.
- `repr`'s address grammar and `ref` slots: taken whole; the address atom is a parsed address carried as a value.

## Decision

### A1 The symbol

- **A name, not text**: `Sym { name }`, frozen, made by `sym(name)` and interned (one object a name), so equality is
  identity and a column of symbols costs nothing per repeat. Its name is a word (`atoms.ts`'s `WordPattern`) or any
  string the codecs quote.
- **Apart from a string everywhere**: `valuesEqual(sym('a'), 'a')` is false; the hash tells them apart; JSON writes
  `{ "$sym": "a" }`.
- **A slot reads it by type**: a `symbol` param type (`{ type: 'symbol', enum?, pattern? }`) takes a symbol; a
  `string` slot takes a string. Normalization with a language turns a string in a `symbol` slot into a symbol, and a
  symbol in a `string` slot into its name, so a spec read in either text dialect (A5) normalizes to one tree with one
  hash.

### A2 The quantity

- **A number and a unit as written**: `Quantity { value: number, unit: string }`, frozen. `7.1uM` and `0.0071mM` are
  two quantities: converting is an edit, never a normalization. The unit is a word (`um3`, `kT/nm2`, `1/s`), checked by
  the units hook when one is given (`UnitsHook.isUnit`), else kept as written.
- **Hashed as written**: value by its float64 (one NaN, -0 apart), unit by its text.
- **Slots**: a `number` slot with a `unit` takes a quantity whose unit's dimension the hook accepts, and normalization
  keeps the quantity (the hook converts only when a caller asks, `UnitsHook.read`). A string that reads as a quantity
  in such a slot (the `strings` dialect's input) normalizes to the quantity. A `quantity` param type
  (`{ type: 'quantity', dimension? }`) takes only quantities.

### A3 The address

- **A parsed address carried as a value**: `AddressAtom { text, pattern }`, frozen, `text` its canonical printing
  (`printAddress`), made by `address(text)` (throws on a malformed one: a programmer's error) or read by a codec
  (malformed: `repr.tree.address.*` with the offset). Equal when their canonical texts are equal; hashed by it.
- **`ref` slots hold address atoms**: normalization turns an address string in a `ref` slot into an atom; the patch's
  ref rewriting and link integrity read atoms. **An address atom anywhere is a ref**: in `any`, in `custom`, in a
  list, in a data form's args, with no language. A string is never a ref, whatever it looks like.
- **Relative addresses** are atoms too, resolved against their holder ([definitions](definitions.md), D2).

### A4 Bytes

- **A byte string**: `Bytes { data: Uint8Array }`, frozen, the tree owning `data` as it owns a column. Apart from a
  `uint8` column: a column is a typed array, bytes are a wrapper; `valuesEqual` and the hash keep them apart.
- **Spelled**: JSON `{ "$bytes": "<base-64>" }`; S-expression `#b64"…"`; MessagePack `bin` (otherwise
  "no column", an issue); CBOR a byte string. A `bytes` param type (`{ type: 'bytes', 'max-length'? }`).

### A5 The text dialects

The S-expression and the address grammar read words by one rule (`atoms.ts`); two dialects of that rule, chosen by
the reader and the printer (`ReadOptions.atoms`, `PrintOptions.atoms`, `parseAddress`'s options), never by the text:

| Word | `strings` (the default) | `typed` |
|---|---|---|
| `true false nil nan +inf -inf`, `123n`, a decimal word | as their atoms | as their atoms |
| `cytoplasm`, `GO:0005737` | a string | a symbol |
| `7.1uM`, `0.05um3` (a decimal number, then a unit word) | a string | a quantity |
| `"text"` | a string | a string |
| `/a/b`, `./a` (outside an address) | an address string in a `ref`, else a string | an address atom |
| `#b64"…"` | bytes | bytes |
| `94A` (a residue label) | a string | a quantity (`94` `A`): write `"94A"` |

- **The default stays `strings`**, so a text written before `typed` existed reads as it was written. A language that wants `typed` says
  so to its reader; a document's spelling header (the language's) names it.
- **The tagged JSON and the binary spellings carry no dialect**: their atoms are tagged.

### A6 What changes in `repr`

```ts
// tree/node.ts: the closed list grows by four; Uint8Array stays a column.
export type Atom = string | number | bigint | boolean | null | Sym | Quantity | AddressAtom | Bytes;
export interface Sym { readonly name: string }                          // interned: sym('a') === sym('a')
export interface Quantity { readonly value: number; readonly unit: string }
export interface AddressAtom { readonly text: string; readonly pattern: AddressPattern; readonly relative?: boolean }
export interface Bytes { readonly data: Uint8Array }
export function sym(name: string): Sym;
export function quantity(value: number, unit: string): Quantity;
export function address(text: string): AddressAtom;
export function bytes(data: Uint8Array): Bytes;
export function isSym(v: unknown): v is Sym; // and isQuantity, isAddressAtom, isBytes: one brand a class
```

- Each is a frozen object of a private class (`instanceof`, one branch per value in the walkers), so a record can
  never be mistaken for one and no `$` key enters the in-memory tree.
- `isNode`, `isColumn` and the record walk check the four classes first.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| The text dialect (`atoms`) | `strings` | a text read as it was written, with no option | `typed` as default: breaks every composer's texts at once |
| A quantity's unit checked | by the units hook when given | units stay outside the core | a core table: a language's meaning in core |

## Rejected alternatives

- **Tagged records in memory** (`{ $sym: 'a' }`): the `$` keys would enter every walker's record branch, a record
  could forge an atom, and `isReservedKey` would have to be lifted for them.
- **Symbols as JavaScript `Symbol`s**: not serializable, not orderable, and `Symbol.for` is a global registry.
- **Bytes as a `Uint8Array`**: collides with the `uint8` column, whose meaning (a value a row) differs.
- **Addresses as strings with a flag on the slot**: a tool with no language would lose them, and a string that
  happens to look like an address would be rewritten by a move.
- **Changing the default dialect**: every Seq\* text, fixture and stored patch would read differently at once.

## Consequences

**Fits**: the closed atom list, lossless values, identity by canonical text (one prefix a kind), the codecs' tag style
(`$number`, `$bigint`), MessagePack's extension types (`0x1b`–`0x1e` for symbol, quantity, address, bytes would follow
`0x1a`), the units hook, `ref` slots and their rewriting.

**Changes a public API** (`@molstar/core/repr/tree`, `schema`, `codecs/*`, `patch`):

- `Atom` and `Value` widen: every exhaustive `switch` on a value's `typeof` in a composer gains branches (Seq\*'s
  core reads values in its resolve passes; Struct\*'s plugin reads its params).
- `ParamType` gains `symbol`, `quantity`, `bytes`; `ParamValue`'s typing gains them; a `ref` value is an
  `AddressAtom` after normalization (a composer reading a ref as a string reads `.text`).
- `ReadOptions`, `PrintOptions` and `parseAddress` gain `atoms`.
- The spec's "a word … is a symbol, a string" (Atoms' spelling) and "Refs: their spelling only" are rewritten; "not
  `any`, `custom`, or addresses in strings" (Patches, refs follow) becomes "address atoms anywhere, never strings".

**Order**: first of the slice; remarks, the spellings and the definitions build on it.

**Risks**:

- *Hashing and identity*: a tree with none of the four atoms keeps its hash (the canonical text adds a prefix only
  for them: `y"a"`, `q<float>"<unit>"`, `@"<text>"`, `b<hash>`); the pinned test stands, plus one pinned hash a new
  atom. Normalizing a `ref` string to an atom changes the hash of every normalized tree that holds a ref: Seq\*'s
  stored hashes, if any are kept, move once; agreed (the authors, 2026-12-08: "agree the rest as recommended").
- *Codec round trips*: four atoms in the conformance suite, every codec; the S-expression in both dialects; a quantity
  whose number is NaN or -0 (`nanuM` is not a word: the printing is `(quantity nan uM)`'s tagged form in text).
- *Refs everywhere*: the ref index walks `custom` and `any` for address atoms: its build cost on a spec with large
  `custom` records grows; measured on `scale.test.ts`'s spec with refs moved into `custom`.
- *Interning*: a symbol table that only grows; a `WeakRef` table if a long-lived process reads many names.

**Performance representatives**: `hashNode` of a 10^5-node tree with no new atoms within 2 % of today
(heavy); the ref index build on `scale.test.ts`'s spec, within 10 % of today when no atom is in `custom`.

## Tensions

- **Schema-free distinctions against texts as written**: the `typed` dialect reads `94A` as a quantity. Settled: the
  dialect is the reader's, the default unchanged, and a language that reads residue labels keeps `strings` or quotes.
- **An address atom anywhere is a ref**: a tool data's address in `custom` now dangles and rebinds like a param's.
  Settled for the tree (one rule, no language needed); a language that wants a non-following address writes a string.

## Self-check

- **The claim**: four atoms let any reader keep names, measured values, links and payloads apart from text, with no
  language and no change to a tree that uses none of them.
- **Negated**: if the distinctions were the language's alone, a merge, a converter and a store with no language would
  be enough; they are not, because a move's ref rewriting already needs to know what is an address, and today it
  needs the language for that.
- **What the negated world explains**: why refs today follow only in typed slots, and why a tool data's link breaks on
  a move. Built by this draft; the dialect default is the carried part.

## In the specs

| Decision | Where |
|---|---|
| The four atoms, their classes and constructors | repr › Values |
| Their hash prefixes; a tree without them keeps its hash | repr › Identity |
| The two text dialects and their words | repr › Atoms' spelling |
| `symbol`, `quantity`, `bytes` param types; a `ref` normalized to an address atom | repr › Schema |
| Address atoms anywhere are refs; strings never | repr › Patches |
| JSON's `$sym`, `$q`, `$addr`, `$bytes`; MessagePack's `0x1b`–`0x1e` | repr › Codecs |
