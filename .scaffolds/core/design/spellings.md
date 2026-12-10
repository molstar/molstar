# Spellings: a CBOR codec beside MessagePack, the S-expression stored whole with its comments, a section's id implied by its head

## Intent

A language on the tree stores its documents in more than one spelling, all of one tree with equal hashes: a binary one
that keeps typed columns as their bytes and lets a reader pass over what it does not know, and a text one people
write, read and diff, comments included. `repr` has MessagePack, whose 128 application extension types leave no registry, so an extension's value cannot
be told apart from another's by a reader that knows neither; and an S-expression printing that elides columns and
drops comments. It gains a **CBOR codec** (R6), whose tag space is open and registered and whose typed arrays are
standard, and a **stored S-expression** (R7). A language whose sections are named by their head prints them as its people
write them, `(cell …)` for the node of kind `cell` and id `cell`, and reads them back to the same tree (R22); a rate
reads as the quantity it is written as, `0.01/h` (R21); and a language tests addresses with `repr`'s own test (R23).

## Precedents

- CBOR (RFC 8949) and its typed arrays (RFC 8746): taken, major types for atoms, byte strings, bignums (tags 2 and 3),
  half-precision NaN and infinities, typed arrays as tags over their bytes, a self-describe prefix (tag 55799); not
  taken, deterministic encoding as identity (the hash is of the tree), indefinite lengths on write.
- `repr`'s MessagePack codec: taken whole as the model: the node as a map of fixed keys, columns zero-copy where
  aligned, a decoder that never throws, issues with offsets and paths, an extension hook for plain values.
- Lisp source files and EDN: taken, a stored text spelling that is the document; not taken, evaluation on read.
- UCUM's unit grammar (`/h`, `1/s`): taken, a unit may open with `/` after a number; not taken, a leading `1` before
  the slash (a number then `/` then a letter reads as nothing else).

## Decision

### S1 The CBOR codec

- **Where**: CBOR's encoder and decoder in `@molstar/core/data/cbor` (no dependency, as `data/msgpack`), the codec in
  `@molstar/core/repr/codecs/cbor` (`CborCodec`, a `Codec<Uint8Array>`), its column tags as a decoder hook for plain
  values (`cborColumnDecoder`, `cborColumnEncoder`), as MessagePack's.
- **The shape**: a node is a map with text keys in the fixed order `kind, id?, params?, custom?, children?, args?,
  remarks?` wrapped in the node tag; a record a map without the tag; a list an array. So a reader with no tag table
  still sees a map, and `json(cbor(x))` is `json(x)`.
- **Atoms**: `null`, booleans; a number a CBOR integer when it is a safe integer and not -0 (`Number.isSafeInteger(-0)`
  is true: -0 is tested first), else a float64, with NaN, ±Infinity and -0 as half-precision (one NaN: `f97e00`, -0
  `f98000`); a bigint a bignum (tags 2, 3), and an integer a foreign encoder wrote
  past ±2^53 decoded as a bigint; a string a text string (UTF-8 strict, a lone surrogate refused on write); bytes a
  byte string; a symbol, a quantity (`[value, unit]`) and an address (its canonical text) under their tags.
- **Columns**: RFC 8746's little-endian typed-array tags over a byte string (uint8 64, int8 72, uint16 69, int16 77,
  uint32 70, int32 78, float32 85, float64 86), written where the bytes lie and decoded as a view where aligned (else
  one copy; a big-endian host swaps); a category column under its tag as `[dict, codes]`, codes an int32 typed array.
  Read from a foreign encoder: the big-endian tags of the same types (uint16 65, uint32 66, int16 73, int32 74,
  float32 81, float64 82) with a swap; uint8-clamped (68) as uint8; the 64-bit integer tags (67, 71, 75, 79), float16
  (80, 84) and float128 (83, 87) are `repr.codec.cbor.tag` (the tree has no such column).
- **The tag range**: the tags CBOR lacks (node, symbol, quantity, address, category column; three spare) are a block of
  eight, `base + 0 … base + 7`, given by `CborOptions.tagBase`. The default base is a block in the first-come
  first-served range (from 32768: a node's tag costs three bytes while the block is below 65536), checked free in the IANA registry by the lane and registered once the shapes have held through
  a language's corpus; a holder that writes documents names the base it used beside them (its header's).
- **Unknown tags**: `repr.codec.cbor.tag`, an error with the tag and the offset, in this slice. Passing one through
  as a value is its own need, designed when a language needs it (the authors, 2026-12-08: "agree the rest as recommended").
- **Reading**: never throws; `repr.codec.cbor.syntax` (offset), `.duplicate_key`, `.key_type`, `.tag`; the parser's
  stack overflow `repr.tree.depth_exceeded`; indefinite-length items read, never written; the self-describe prefix
  written by default (`selfDescribe: true`) and skipped on read, so a reader tells CBOR, MessagePack and JSON apart by
  their first bytes. Without the prefix (`selfDescribe: false`) a tag's head (`0xd8`–`0xdb`) is also a MessagePack
  head (fixext 16, str 8/16/32), so sniffing holds only for a tree (MessagePack's tree starts with a map).

```ts
// @molstar/core/repr/codecs/cbor
export interface CborOptions { readonly tagBase?: number; readonly selfDescribe?: boolean }
export function cborCodec(options?: CborOptions): Codec<Uint8Array>;
export const CborCodec: Codec<Uint8Array>;   // typedColumns: true, elides: false
```

### S2 The stored S-expression

- **Two printings of one codec**: the people's printing (columns elided past their head, width 80) and the
  **stored** one (`sexprCodec({ stored: true })`, `elides: false`): every column whole, so `decode(encode(x))` is `x` by
  both hashes. A stored text is a document; the people's printing is never stored (the reader refuses its brace form).
- **Canonical printing**: one node a line past the width, its params in the order of its kind's declaration when
  asked (`PrintOptions.order: 'declared'`, with the language `PrintOptions.language` already names for plain columns;
  undeclared keys sorted), else as the record holds them (`'held'`, the default); one argument a line past the width.
  Equal trees from one language print alike, so line diffs stay small. Key order is not a tree's identity (the hash
  sorts keys): a language that needs an order of columns states it as data, a list.
- **Columns in text**: the tagged literal `(:$column float32 :values [...])`, each float printed by the shortest text
  that reads back to the same float32 or float64 bits (the canonical NaN as `nan`), in both printings. A bound on inline size is the
  language's (a language that keeps bulk outside writes references), not the codec's.
- **Comments are remarks**: a `;` run reads as a `comment` remark at the anchor the next item gives, and prints back
  there ([remarks](remarks.md), M4); a `(@type …)` form reads as a tool's remark.
- **Atoms**: by the reader's dialect ([atoms](atoms.md), A5), the tagged forms where a bare word would not read back;
  bytes `(:$bytes "…")`.

### S3 An implied id

- **The rule**: a language declares a kind's id implied by its head (`KindSpec.idIsHead?: true`). Its printer writes
  `(cell …)` for a node of kind `cell` whose id is `cell`; the reader gives a node of such a kind its head as its id
  when none is written; a node of that kind with another id prints it. Both on the tree's own nodes only, the root and
  its children down: a node held as a value (a param's or a slot's, custom data's, an arg's, a remark's data) writes
  its id and is read as written, since its place may be another language's or untyped, which the reader cannot tell.
  Without a language the printer writes every id. Why the language's: the tree has one id field; whether its text may
  leave it out is the spelling's rule, and a reader with no language reads a written id the same.
- **What the language declares with it**: the kind is a word that is an id (no namespace: `a:b` is no id), carries ids
  (`ids: 'required'`: a node of the kind with no id would print as one whose id is its head) and is no data form;
  `checkLanguage` refuses any other (`repr.schema.language.name`). The printer throws on a node of such a kind with no
  id, as on any tree no reader would give back.
- **The reader is told the kinds**, as it is told the data forms: `ReadOptions.idIsHead`, a set of kinds, from
  `idIsHeadOf(languages)`; the codec's reader takes its language's (`sexprCodec({ language })`), so
  `decode(encode(x))` is `x`: the tree's own nodes are the printer's language's.

### S4 A unit after a slash

- **The unit's first character**: a unit opens with a letter, or with `/` then a letter (`0.01/h`, `5/s`), so the
  word is a quantity in the `typed` dialect and a string in `strings`; `1/2` and `94/` stay symbols. Why: `/h` is how
  people write a rate, and a number then `/` then a letter reads as nothing else.

### S5 The address test

- **`isUnder` from `repr/tree`**: whether an address is at or below another, by ids, exported as the tree's one copy;
  the patch's and the tests' prefix tests are it. Why: a language that moves and filters by subtree tests addresses
  as `repr` does.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `CborOptions.tagBase` | a first-come first-served block, unregistered until the shapes hold | a document reads before the tags are registered | registered now; a private-use convention |
| `CborOptions.selfDescribe` | `true` | three bytes buy sniffing | `false` for embedded payloads |
| `sexprCodec({ stored })` | `false` (the people's printing) | a caller who prints for people asks nothing | stored by default |
| the printing's width | 80, fixed (no option) | a terminal's line; no language has asked for another | `PrintOptions.width` when one does |
| `KindSpec.idIsHead` | absent (false) | every id printed | |
| `ReadOptions.idIsHead` | none | a reader with no language reads written ids only | |

## Rejected alternatives

- **A CBOR library dependency**: core has none; a decoder with typed-array views, never-throw issues and the tree's
  bounds is the same work as MessagePack's, which core already owns.
- **More MessagePack extension types** as the binary spelling: taken for MessagePack's own round trip of the atoms
  (`0x1b`–`0x1d`, bytes as `bin`, [atoms](atoms.md)); not the binary spelling, whose 128 application types have no
  registry, so they cannot give extensions a space.
- **A node as a tagged array** (`[kind, id, params, …]`): shorter, but a reader with no tag table would see a
  positional array, and JSON's and MessagePack's shape would no longer be CBOR's.
- **Deterministic CBOR as the identity**: identity is the tree's hash in every spelling.
- **The stored S-expression as a separate codec**: two readers of one grammar would drift; one reader, two printings.
- **An implied id by a rule of the tree** (a node's id defaulting to its kind everywhere): every spelling and every
  hash would read it; the id is the tree's, its leaving out the text's.
- **A rate spelled `0.01h^-1` only**: valid, and kept; not how people write a rate.

## Consequences

**Fits**: the `Codec` interface, the conformance suite (both codecs run it whole; the stored printing with no case
skipped as elided), `data/msgpack`'s structure as the model for `data/cbor`, the issue catalogs.

**Changes a public API**: new entries `@molstar/core/data/cbor` and `@molstar/core/repr/codecs/cbor` (the package's
`exports` and the workspace inventory's entry list); `sexprCodec`'s options gain `stored`, `order`, `remarks` and
`atoms` (`PrintOptions.language` exists, for plain columns); the
spec's "S-expressions: a printing for people, never stored" is rewritten. Nothing a composer calls changes behaviour.

**Changes a public API, additively**: `KindSpec.idIsHead`, `ReadOptions.idIsHead`, `idIsHeadOf` (`repr/schema`),
`isUnder` (`repr/tree`); the unit pattern takes more words (a text that read as a symbol `0.01/h` reads as a quantity
under `typed`).

**Order**: after [atoms](atoms.md) and [remarks](remarks.md), which both codecs carry; the CBOR codec and the stored
printing are independent lanes.

**Risks**:

- *Codec round trips*: every atom, every column type with its edge values, NaN payloads, alignment at every offset,
  remarks at every anchor; the conformance suite plus a seeded fuzz of the CBOR reader (never a throw), as the other
  readers have. A float printed in text: the shortest round-trip printing for float32 is checked over a seeded sweep of
  bit patterns.
- *Interop*: a foreign CBOR encoder's choices (indefinite lengths, a float32 where a float64 was meant, the
  big-endian and 64-bit typed-array tags) are read or reported, never misread (S1). A re-encoder with preferred
  serialization may write a small bignum (`5n`) as the integer 5: a bigint is then read back as a number, stated as
  the codec's limit, never repaired.
- *Tag numbers*: a base chosen now and registered later may differ; the holder's header names the base, so a later
  base reads old documents.
- *Performance*: decode throughput guarded as MessagePack's (heavy lane): columns at least 200 MB/s, a node-heavy
  document at least 20 MB/s; encode zero-copy for aligned columns.

## Tensions

- **Unknown tags passed through against a closed value list**: an extension's tagged value is lost to a reader that
  refuses it. Carried: refused in this slice; a pass-through value is its own design when a language needs it.
- **An implied id against "every tree prints back to the same tree"**: held, since the reader gives the head back as
  the id, and a node of the kind with no id is refused by the language and the printer.
- **Kinds by name across languages**: a caller of the reader that passes several languages' implied kinds reads them
  by kind word, so a kind of one language printed id-less on the tree's own nodes in another reads with an id. Carried,
  as data forms are; the codec tells its own language's only.
- **The tree's own nodes against every node**: a section held in a slot or custom data prints its id, as no reader
  can tell its place's language. Settled: the sections a language names by head are its tree's own.
- **Bulk in text**: a stored S-expression with a 10^7-row column inline is valid and huge. Settled: the codec writes
  what the tree holds; keeping bulk outside is the language's.

## Self-check

- **The claim**: one tree reads and writes in JSON, MessagePack, CBOR and the stored S-expression with equal meaning
  and remark hashes, and no spelling is the reference.
- **Negated**: if one spelling were the reference (its bytes the identity), the others would need a canonical
  conversion and every float and key order rule of that spelling would be identity's.
- **What the negated world explains**: why the hash is over the tree and the conformance suite is the contract. Built
  here; the unknown-tag pass-through carried.

## In the specs

| Decision | Where |
|---|---|
| The CBOR codec: shape, atoms, columns, the tag block, unknown tags, reading | repr-codecs › Codecs |
| `data/cbor`'s encoder and decoder | repr-codecs › Codecs |
| Two printings of the S-expression; the stored one whole and canonical; comments as remarks | repr-codecs › Codecs |
| S3 an implied id printed and read back; the reader told the kinds | repr-codecs › Codecs |
| S3 `KindSpec.idIsHead` and what the language declares with it | repr-schema › Schema |
| S4 a unit opening with `/` | repr › Values |
| S5 `isUnder` | repr › Addresses |
