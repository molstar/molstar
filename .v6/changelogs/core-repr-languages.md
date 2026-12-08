## Core: `repr` for languages on the tree

- `@molstar/core/data/cbor`: a CBOR encoder and decoder (RFC 8949) with no dependency: definite lengths written,
  indefinite read, bignums as bigints, strict UTF-8, bounded depth, errors with offsets; RFC 8746 typed arrays as
  columns, zero-copy where aligned (`cborColumnEncoder`, `cborColumnDecoder`).
