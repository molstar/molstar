# repr: spellings and codecs

Part of the [`repr` spec](README.md): how a tree is written: the atoms' spelling and the codecs.

## Atoms' spelling

One spelling for addresses and the S-expression printing (`tree/atoms.ts`), so an address reads the same alone and in a
spec, in two **dialects** chosen by the reader and the printer (`ReadOptions.atoms`, `PrintOptions.atoms`,
`parseAddress`'s `atoms`), never by the text:

| Word                                                               | `strings` (the default) | `typed`                        |
| ------------------------------------------------------------------ | ----------------------- | ------------------------------ |
| `true false nil nan +inf -inf`, `123n`, a decimal number           | its atom                | its atom                       |
| `720575940623626001` (digits past 2^53 − 1)                        | a bigint                | a bigint                       |
| `cytoplasm`, `GO:0005737`, `0x10`                                  | a string                | a symbol                       |
| `7.1uM`, `2eV`, `0.05um3` (the longest decimal, then a unit)       | a string                | a quantity                     |
| `0.01/h`, `2/nm2` (a unit opening with `/` then a letter: a rate)  | a string                | a quantity                     |
| `1/2`, `94/` (what follows the number is no unit)                  | a string                | a symbol                       |
| `"text"`                                                           | a string                | a string                       |
| `/a/b` (outside an address)                                        | a string                | an address atom                |
| `.`, `..`, `./a`, `../c` (a relative address)                      | a string                | an address atom                |
| `94A`                                                              | a string                | a quantity (`94` `A`): `"94A"` |
| `(:$sym a)`, `(:$q nan uM)`, `(:$addr "/a/b")`, `(:$bytes "AQI=")` | the atom                | the atom                       |

- **The word rule**: a word `.`, `..`, `./…` or `../…` reads as `/a/b` does: a string under `strings`, an address atom
  under `typed` (a symbol named `.` or `..` prints tagged) and in a plain `ref` slot (in a `string` or `symbol` slot:
  [schema.md](schema.md) "Schema", Slots read atoms by type). `.5` stays a number, `.x` a word, and a bare `.` or `..`
  in a form a word. Why: a relative ref is written as an absolute one is.
- **A decimal number** is a word JavaScript reads as one (`-1`, `1e5`, `.5`); a zero then a radix letter (`0x10`, `0b1`,
  `0o7`, the prefix in either case) is never a quantity. Why: residue labels and quantities need no quotes under
  `strings`, and no units table is needed to read them under either.
- **Digits past 2^53 − 1 are a bigint**, with a sign or none; a point or an exponent means a number. So a bigint prints
  as its digits past the exact range and with `n` inside it, and a whole number past it with an exponent
  (`1.152921504606847e+18`), in a column and a quantity too. A quantity's number is always a number. Why: an id written
  by a tool that knows no `n` is read whole, and the digits of one value never read as another.
- **The printer writes a bare word only where its dialect reads the atom back**, else a quoted string or the tagged
  form: a string prints bare under `strings` when it reads back as itself and holds no `/` (else quoted:
  `"HBA_HUMAN/1-141"`), except a canonical address; under `typed` every string is quoted. A symbol is tagged under
  `strings`, and under `typed` where its name is no plain word (`(:$sym true)`, `(:$sym "1/2")`); a quantity whose
  number is NaN, infinite or -0, or whose unit holds `/` inside an address, is tagged (`(:$q nan uM)`,
  `(:$q 2 "kT/nm2")`); bytes always.
- **The head token**: at a form's head the token's canonical text is the kind, in both dialects; an operator head ends
  at a delimiter (`Delimiter`, as every word does), `/` there being the reader's address token. So `(/ a b)` divides,
  `(/ /a /b)` divides two addresses, and `(/(x) 1)` (an address) and `(->a b)` (a longer word) are no kinds. Elsewhere
  `+ - * -> ?` are words, `/` and `/a` addresses, `-1` and `-0.5` numbers. Why: no table of operators enters the word
  rule, and a head reads alike in a tree and in an address.
- **A key that is no bare keyword** prints quoted, a namespaced one included (`:"org.tool:key"`); which keys are an
  extension's is [schema.md](schema.md) "Validation", Extension params. Why: a key is no kind; reading it by the kind
  grammar would make a foreign key an unknown param.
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
  reader. Why: a bare word is then a string, as JSON's plain string is, so a text read with no language and no option
  means what its JSON does; the atom objects are a language's choice.

## Codecs

- **The interface** (`codec/codec.ts`): `encode`, `decode` (never throws: issues), `typedColumns`, `elides`. The
  guarantees: `decode(encode(x))` normalized is `x` (by revision: remarks too) unless the codec elides; `encode` is
  deterministic. `checkCodec(codec, { remarks: false })` holds a reader that skips remarks (the S-expression's people's
  printing) to the meaning hash only.
- **The conformance suite** (`codec/conformance.ts`) is data and a function (`checkCodec`), no test framework, so a
  codec elsewhere runs the same suite from its own test. Its trees cover every atom, odd keys, slots, data forms, custom
  data, extension kinds (a dotted namespace too, with its param keys and remark types), operator forms no language
  declares (each operator, nested, at every value position, with params and a node arg, empty args), columns of every
  element type with their edge values, NaNs with a payload and a sign bit, columns in custom data and in an `any` param,
  a table, the atom objects at every value position (a param, a list, a record, custom data, a data form's args, a
  table's extra column) with the names, numbers and units a spelling might get wrong, remarks at every anchor and place
  (two at one anchor, a comment without text or with data, a tool's data with atom objects and a column, anchors gone,
  an arg anchor before an arg that is a form, texts with lines, blank lines, brackets and `;`), a deep tree, and a
  column of every element type after content of an odd number of bytes; its columns are short (at most 8 values), so the
  people's printing, eliding past its default head, keeps them whole.
- **Where a column is plain and where tagged**: given the language (`language`, `languages` options), an encoder writes
  a column in a declared column param (a table's declared columns included) as a plain list, which normalization types
  on read. Every other column (in `custom`, an `any` param, an undeclared table column, or all of them without a
  language) is tagged, and decodes typed with no language. Why: JSON stays plain where a reader knows the language, and
  no column is ever lost to a plain array nothing types.
- **Where an atom is plain**: an address atom in a declared plain `ref` slot (a list's, record's, map's, union's or
  table's included): JSON writes its text as a plain string, the S-expression printer a word (Atoms' spelling), and
  normalization makes it the atom again. Everywhere else, and without a language, it is tagged: in a union whose member
  for its text is not a plain ref (a `string` first), in custom data, an `any`, an undeclared param or arg. MessagePack
  and CBOR take no language and always tag it (`0x1d`, the block's address tag); so do archives (read back with no
  language). The tagged JSON and the binary spellings carry no dialect: the dialects are the text's.
- **Plain by place, never by object**: JSON's encoder and the S-expression printer decide on their own walk, by the type
  declared where a value stands (a union read by its member for the value), so one object held at a declared place and
  at an untyped one is written plain at the first and tagged at the second, as two copies would be. The conformance
  suite holds every tree's printing equal to its copy with no object held twice. Why: expansion shares one instance
  among the uses with equal keys, and a printing by object identity would depend on how a tree was built, never on what
  it is. A stored text holding a shared object prints as its copy does; its hashes read the tree, never the bytes.
- **JSON** (`codecs/json`): `{ kind, id?, params?, custom?, children?, args?, remarks? }`; atoms JSON lacks as
  `{ "$number": "NaN" | "Infinity" | "-Infinity" | "-0" }` and `{ "$bigint": "…" }`, and a whole number past 2^53 − 1 as
  `{ "$number": "1e+20" }` (one spelling, `toExponential`); the atom objects `{ "$sym": "a" }`, `{ "$q": [7.1, "uM"] }`
  (the number by the `$number` rule), `{ "$addr": "/a/b" }` (relative text too: `"../a"`), `{ "$bytes": "<base-64>" }`
  (malformed: `repr.tree.value.tag`; an address that does not parse, its own `repr.tree.address.*` issue with the offset
  into it); a plain column a plain array, a float column's NaN `null` (its infinities and -0 tagged), a category's
  values strings and `null`; a tagged column `{ "$column": "int32", "values": […] }` or
  `{ "$column": "category", "dict": […], "codes": […] }` (malformed: `repr.tree.value.tag`). Strict: a key given twice
  in an object is `repr.codec.json.duplicate_key` (JSON.parse would keep the last silently), every issue with its path;
  a byte order mark skipped.
- **Long integers in JSON** (`codecs/json/integers.ts`, `parseJsonExact`): bare digits past 2^53 − 1 are read as a
  bigint, from the number's own text (a reviver's `context.source`), so a whole number past it is written tagged; digits
  past a double's range too, as text reads them. Only a text with a run of 16 or more digits pays for the reviver (tens
  of times `JSON.parse`'s time). An engine that gives no source is `repr.codec.json.long_integer`, never a rounded
  value; a text nested past the reviver's stack is `repr.tree.depth_exceeded`. `fromJson` takes a bigint as one. A
  `uint64` column's values are numbers while exact, else `$bigint`. Why: any tool may write an id as digits, and
  `JSON.parse` would round it with no message.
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
  `(:$column category :dict [a b] :codes [0 1 -1])`, in the people's printing up to the head (`PrintOptions.head`,
  [README.md](README.md) "Configuration"); past it a column is elided in a brace form,
  `{float32 × 3,000,000: 0.5 0.5 … …}`, which no value reads as (braces are reserved) and the reader refuses
  (`repr.codec.sexpr.elided`). Data forms are read as such when the reader is told their kinds (`dataForms`), and the
  operator kinds always: one predicate decides a data form at every reader site (an id's and a remark's place,
  `formToValue`).
  - **An implied id**: a kind its language declares `idIsHead` ([schema.md](schema.md) "Schema", Kinds) prints with no
    id where its id is its head, `(cell …)` for the node of kind `cell` and id `cell`; any other id prints. Only the
    tree's own nodes (the root and its children down, in the printer's language, `PrintOptions.language`) leave ids
    implied; a node held as a value (a param's or a slot's, custom data's, an arg's, a remark's data) writes its id, and
    without a language every id prints. The reader gives the head as the id where no id is written on the tree's own
    nodes when it is told the kind (`ReadOptions.idIsHead`, from `idIsHeadOf`), never in a value or a data form; the
    codec's reader is told its language's (`sexprCodec({ language })`), so `decode(encode(x))` is `x`. A node of such a
    kind with no id has no spelling there: the printer throws. Why: a language whose sections are named by their head
    prints them as its people write them; the tree keeps one id field, and whether the text may leave it out is the
    spelling's rule; a value's node may be of another language, or an untyped place's, which the reader cannot tell.
  - **The printer's cost is linear in its output**: each layout spec's one-line width is measured once (memoized by the
    spec, never by building its text) and compared with the room left before any text is built; a spec that fits is
    appended in one walk. Why: re-flattening a subtree at each enclosing level made a deep or long tree quadratic (a
    heavy guard, `print-rate.test.ts`, holds the rate; `print-identity.test.ts` holds the text byte for byte against the
    earlier printer).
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
  relative or not), `0x1e` a column of 64-bit ids (`uint64`, little-endian); bytes are MessagePack's `bin`. Why:
  `encodeMsgPack` writes a non-finite number as nil and -0 as 0, and has no bigint; the specials are one byte, being
  rare. A column is always tagged (`typedColumns: true`).
  - **Zero copy**: the encoder writes a column's bytes where they are; the wire is little-endian, a big-endian host
    byte-swaps a copy on both sides (`swapBytes`). The decoder gives columns as views into its input by CBOR's rule
    (Aligned columns); its writer does not pad, so a column is a view where it happens to lie aligned. A tree decoded in
    place shares its input's memory: the caller does not change the input afterwards.
  - **Reading what is not a tree**: `decode` never throws. Bytes that are not one MessagePack value are
    `repr.codec.msgpack.syntax` with the offset reached; only the parser's stack overflow is `repr.tree.depth_exceeded`;
    a key given twice is `repr.codec.msgpack.duplicate_key`, a key not a string `repr.codec.msgpack.key_type` (a second
    pass finds them, the decoder keeping the last and stringifying), each with offset and path. A decoded value that is
    no tree has the JSON codec's issues (a `bin` is bytes, never a column: only an extension the decoder made is; a
    malformed extension is `repr.tree.value.tag`). Strings are read as values (a leading U+FEFF kept), the extensions'
    UTF-8 strict; encoding refuses a lone surrogate (it throws): UTF-8 cannot hold it.
  - **The column extensions for a plain value** (`msgPackColumnDecoder`, a `MsgPackExtDecoder`): `0x10` and
    `0x11`–`0x19` and `0x1e` read as above, a payload that does not read throws, any other type (the bigint and the atom
    objects' `0x1a`–`0x1d` among them) is the decoder's `{ type, data }`; maps stay maps, never nodes. Why: a reader of
    records (a table as MessagePack) keeps typed columns without the tree's meaning of `kind`.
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
    uint32 70, int32 78, float32 85, float64 86), written where the bytes lie and read as views (Aligned columns). From
    a foreign encoder: the big-endian tags (65, 66, 73, 74, 81, 82) with a swap, uint8-clamped (68) as uint8; the 64-bit
    integer, float16 and float128 tags are `repr.codec.cbor.tag` (no column holds them). A byte string under no tag is
    bytes, never a column. A column is always tagged (`typedColumns: true`).
  - **Aligned columns**: a decoder (CBOR's and MessagePack's) gives a typed column, and a category's codes when
    canonical (others are rebuilt, `categoryFromCodes`), as a view into its input where the payload's offset in its
    buffer is a multiple of the element size, else one copy; it never writes its input, so a float column holding a NaN
    is copied ([README.md](README.md) "Values", One NaN), and a big-endian host swaps a copy. The writer places every
    typed column's payload, and a category's codes inside their tag, at an offset from the document's start (the prefix
    included) that is a multiple of its element size, by nesting the fewest self-describe tags (0–7, three bytes each)
    over the typed-array tag; an aligned payload gets none (`data/cbor`'s `CborAligned`, placed by one function of the
    running offset in the size and the write pass, so one column at two places is padded for each). So a document read
    from a buffer at an offset aligned to 8 (a file read whole, a fetched `ArrayBuffer`) gives every column as a view by
    that rule, a category's codes too (canonical as the writer writes them); one at another offset gives views where the
    residues agree, else copies. Why this padding: three bytes a tag, and 3 and 8 share no factor, so 3k reaches every
    residue modulo 8; every CBOR reader drops the self-describe tag, so a reader with no tag table still reads the
    column and no tag of the block is spent. The padding is no value: the same tree gives the same bytes,
    `json(cbor(x))` is `json(x)`, and the hash is of the tree, never of its bytes. `checkCodec(codec, { views: true })`
    holds a binary codec to the views on every case (its odd-offset case: "Codecs", The conformance suite); CBOR's runs
    ask for it.
  - **The self-describe prefix** (tag 55799, `d9d9f7`) is written by default (`selfDescribe: true`) and dropped on read
    wherever it stands, nested too, taking no level of the depth bound (RFC 8949 §3.4.6 allows it on any item, not only
    the first; a column's padding nests up to seven), so a reader tells CBOR, MessagePack and JSON apart by their first
    bytes. Without it a tag's head (`0xd8`–`0xdb`) is also a MessagePack head (fixext 16, str 8/16/32): sniffing then
    holds only for a tree, whose MessagePack starts with a map.
  - **Reading what is not a tree**: `decode` never throws. Bytes that are not one CBOR item (truncated, bad UTF-8,
    reserved additional information, a break outside an indefinite item, bytes after it) are `repr.codec.cbor.syntax`; a
    key given twice `repr.codec.cbor.duplicate_key`; a key not a text string `repr.codec.cbor.key_type`; a tag the tree
    has no value for (an unknown one, a spare of the block, a refused typed array, a document of another base)
    `repr.codec.cbor.tag`, each with its offset (the decoder stops at the first: no path); nesting past the decoder's
    bound `repr.tree.depth_exceeded`. A known tag over content that does not read is `repr.tree.value.tag` at its path;
    `undefined` and the other simple values `repr.tree.value.shape`. Indefinite lengths are read, never written.
  - **For a plain value**: `data/cbor`'s `cborColumnDecoder` and `cborColumnEncoder` read and write the typed-array
    tags, the encoder aligned as the codec writes them (Aligned columns); the block's tags are the codec's.
