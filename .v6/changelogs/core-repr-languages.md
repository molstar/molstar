## Core: `repr` for languages on the tree

- `@molstar/core/data/cbor`: a CBOR encoder and decoder (RFC 8949) with no dependency: definite lengths written,
  indefinite read, bignums as bigints, strict UTF-8, bounded depth, errors with offsets; RFC 8746 typed arrays as
  columns, zero-copy where aligned (`cborColumnEncoder`, `cborColumnDecoder`).
- `@molstar/core/repr`: four atoms a reader keeps apart from strings with no language: a symbol (`sym`, interned), a
  quantity as written (`quantity(7.1, 'uM')`), an address (`address('/a/b')`) and bytes (`bytes(data)`); hashed apart
  (trees without them keep their hashes), spelled in JSON (`$sym`, `$q`, `$addr`, `$bytes`), MessagePack (`0x1b`–`0x1d`,
  bytes as `bin`) and the S-expression (tagged forms `(:$sym …)`, …); `symbol`, `quantity` and `bytes` param types.
- The S-expression and address readers take a dialect: `strings` (the default, as before) or `typed` (bare words are
  symbols, `7.1uM` a quantity).
- `@molstar/core/util/base64`: strict base-64.
- `@molstar/core/repr`: refs are address atoms. A `ref` slot normalizes an address string to an atom (a `ref` with `in`
  stays an id string); an address atom anywhere (params, custom data, `any`, lists, data forms) is followed by moves
  and judged by link integrity, with or without a language. A printer or JSON encoder given the language writes
  declared refs plain, as before.
- `@molstar/core/repr`: remarks: comments and a tool's data on any node (`Node.remarks`, anchored at its head, tail, a
  key or an argument), kept by every codec and patch, never validated; outside the meaning hash (`hashNode` unchanged)
  and inside a second one (`hashRemarks`); a revision is named by both (`revisionOf`), equal to `hashNode` for a tree
  with none; the `remark` op. The S-expression reads comments as remarks when asked (`ReadOptions.remarks`).
- `@molstar/core/repr/codecs/cbor`: a CBOR codec for repr trees (`cborCodec`): a node is a map under a tag of a block
  of eight (default 45504–45511, IANA's first-come-first-served range; `tagBase` moves it), the atoms and the category
  column under the same block, columns as RFC 8746 typed arrays read in place where aligned, remarks kept; untrusted
  input reported as issues (`repr.codec.cbor.*`). A remark's `data` must be a plain record in every codec: a tag or
  extension there is an issue, not a record.
- `@molstar/core/repr`: `set-rows`, a patch op writing some rows of a typed column (a range or sorted rows, dense or
  sparse, through a path into a table or record), with its inverse; a column is copied once a patch and its hash
  computed once; `Changes` gives the rows written (`ParamChange.rows`); refusals `repr.patch.rows`.
- `@molstar/core/repr/codecs/sexpr`: the stored printing, `sexprCodec({ stored: true })` (`SexprCodecOptions`): every
  column whole and comments and `(@…)` forms read back as remarks, so a stored text round-trips by both hashes;
  `PrintOptions.order: 'held' | 'declared'` (params and declared records in their kind's declared order, undeclared
  keys sorted). Both printings write a float32 value by its shortest text that reads back to the same bits (`0.6`, not
  `0.6000000238418579`).
- `@molstar/core/repr/patch`: `classifyChanges(changes, { language? })` sorts a patch's net changes into seven classes
  (structural, value, relink, rename, reparent, order, remark) for a holder of derived state; `Changes.reordered` and
  `ParamChange.rewritten` and `relinked` record reorders and ref-only rewrites, a removed node's entry is marked
  (`ClassedChange.removed`); `KindSpec.ordered` marks kinds whose children's order is meaning.
- `@molstar/core/util/number`: `float32Text(v)`, a float32 value's shortest decimal text that reads back to the same
  bits (`0.6` for `Math.fround(0.6)`, not `0.6000000238418579`).
- `@molstar/core/repr`: relative addresses (`.`, `./a`, `../c`), resolved against the node that holds them and followed
  by moves and renames, kept relative (`AddressPattern.up`, `resolveRelative`, `printPattern`); `parseAddress` reads
  relative text only when asked (`relative`), so a reader of absolute patterns never sees one; relative address atoms
  in every codec, under `typed` and in `ref` slots; a stored patch's `at` and `parent` stay absolute. Under `typed`,
  the words `.` and `..` read as address atoms (a `string` slot still takes them as strings).
- `@molstar/core/repr/schema`: definitions in a language (`Language.definitions`, `DefinitionsSpec`): a def holding one
  body root with typed parameters, a use naming it by address with arguments by name and overrides (`set`), holes
  `(<param> <name>)` inside a body; validation reads a use as its def root's kind, checks arguments, holes, cycles, the
  nesting and placed-value bounds (nodes, list items, record fields), and an override's reach (the instance root's params and children, and the names its
  def `exposes`); defs outside the tree through a resolver (`ValidateOptions.resolve`); `exposedResolver` for the
  `(<exposed> <name>)` address step.
- `@molstar/core/repr/patch`: definitions in patches: `patchLanguage(language, { override: true })` (a use's overrides
  as a patch language, its addresses relative to the instance); link integrity through uses (removing a def in use, an
  exposed name an override or a ref reaches, or a body node one names is refused as dangling; renaming or moving one
  rewrites every use's `def`, override and ref through a use in the same patch); an edit of a def re-validates its
  uses, transitively.
- `@molstar/core/repr/def`: the derived tree of a tree with definitions: `expand(language, root, options?)` replaces
  every use by its instance (holes filled, overrides applied inner to outer, a use's own params and custom data over
  the root's), shares equal instances, bounds nesting (`maxNesting`, 32) and placed values (`maxNodes`, 10^7) and maps
  refs through exposed steps (`Expansion.exposed`); `expandCache()` keeps instances across calls, so an edit rebuilds
  only what it changed; `usesOf` lists the uses a def's edit reaches. Encoders write a declared ref plain at its place
  only. `@molstar/core/repr/schema`: `declaredColumnPlaces` and `ColumnPlaces` removed.
- `@molstar/core/repr/schema`: a relative ref with no holder (in the params or args of a node in a slot, a node with no
  id and what is under it, a data form, a node an override writes) is `repr.tree.address.relative`, so a patch writing
  one with a language is refused even with `allowDangling`; every def is bounded by `maxNodes`, used or not. Validation
  and expansion read a value shared at many places once an object.
