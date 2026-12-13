## Core: `repr` for languages on the tree

- `@molstar/core/repr`: a kind's namespace may be dotted (`a.b:c`), compared whole; a language id outside the grammar
  writes its kinds bare.
- `@molstar/core/repr`: twelve operator kinds (`OperatorKinds`, `isOperatorKind`) are kinds of data forms, wherever a
  data form may sit (a child or the root); a form's head token is its kind (`(/ a b)`), and a language declares them as
  `data` kinds with no ids.
- `@molstar/core/repr`: record kinds (`DefinitionsSpec.recordKind`): a definition's `parameters`, `with` and `exposes`
  read from a headed node as from a record, in validation, expansion, link integrity and the cache key.
- `@molstar/core/repr`: patches insert, remove and move children without ids by index (`{ index }` places, `child` on
  `remove`/`move`) with exact inverses; `diff` writes those ops for such lists (a bounded longest common subsequence)
  instead of replacing the parent; `Changes.madeChildren`/`removedChildren`, `ClassedChange.child`; `merge3` reads
  such a list as one key; a patch leaves no empty `children` or `remarks` list.
- `@molstar/core/repr`: the S-expression reader is 30 to 46 % faster (10^5 nodes: `readForms` 53/94 MB/s typed and
  strings, `parseSexpr` 39/62), what it reads unchanged (a recorded differential fixture); a heavy guard holds its rate.
- CBOR: typed columns (and a category's codes) are written aligned to their element size, padded by nested
  self-describe tags, so a document read from an aligned buffer decodes every column as a view; the reader drops
  nested self-describe tags without a depth level. Decoding 10^6 rows: int32 −95 %, a category −86 % (MessagePack
  −83 %); decode then hash of floats −15 to −50 %; a 10^5-node tree with columns at every node −39 %.
- `@molstar/core/util/assets`: `AssetRangeReader.validators` gives the `ETag` and `Last-Modified` of the revision a
  range reader reads (a file's modification time as an HTTP date), for a consumer to compare across opens.
