# Column alignment: the CBOR writer pads before a typed column so every column decodes as a view

## Intent

The CBOR codec writes a typed column as an RFC 8746 typed-array tag over its bytes, and the reader gives a typed-array
view into its input when the payload's offset is a multiple of the element size, else one copy. The writer adds
nothing to make the offset so: a column of a million `float32` rows decodes as a view by the chance of where it
falls. Once built, the writer places every typed column's payload at an offset aligned for its element type, so a
document read from an aligned buffer gives every column as a view: no copy, whatever the tree before it (R17).

## Precedents

- Apache Arrow's IPC format and FlatBuffers: taken, buffers padded to an alignment so a reader maps them in place;
  not taken, a separate body region (CBOR is one item).
- RFC 8746 typed arrays: taken as they stand; the alignment is the writer's, the tag unchanged.
- CBOR's non-preferred heads (a length or tag argument written wider than needed, RFC 8949 §3): considered; their
  sizes (1, 2, 3, 5, 9 bytes) cannot reach every residue modulo 4 or 8 for a long column, so they do not guarantee it.

## Decision

### L1 The padding wrapper

- **A tag of the block, `aligned`** (base + 5, the first spare): its content a two-item array, a byte string of
  padding (zero bytes, 0 to 7 of them) and the typed-array tag. The writer wraps a typed column only when its payload
  would otherwise fall unaligned, choosing the padding's length so the payload's offset from the document's start is a
  multiple of its element size (1, 2, 4 or 8). A category column's codes (`int32`) are padded the same way inside
  their tag. Why a tag: an array item cannot be added beside a value in a map, and a padding that is its own item,
  tagged, is read by any CBOR reader as data it can skip.
- **The reader** reads `aligned` as the column it wraps, the padding dropped. It holds a byte string of at most 7
  bytes and a typed-array tag (64 to 87), as a column value or as a category's codes; anything else is malformed,
  `repr.tree.value.tag` at its path, as any known tag over content that does not read. A column decodes as a view when its
  payload is aligned in the input's buffer (the document's offset in it included), else one copy, as before.
- **Deterministic**: the same tree written with the same options gives the same bytes; the hash is of the tree, never
  of bytes, so no hash moves. `json(cbor(x))` stays `json(x)`: the wrapper is no value.
- **Where it holds**: a document whose bytes start at an offset aligned to 8 in their buffer (a file read whole, a
  fetched `ArrayBuffer`) gives every column as a view; one embedded at another offset gives views where the residues
  happen to agree, else copies, as today.

## Rejected alternatives

- **Non-preferred heads**: no new tag, but they cannot reach every residue (Precedents). Rejected.
- **Always eight bytes of alignment**: a `uint8` or `int16` column pays for nothing. Rejected: the element size.
- **Padding every column, aligned or not**: two bytes a column for nothing. Rejected: only where needed.

## Consequences

- `data/cbor/encode.ts` holds the mechanism: an aligned-content value (the wrapping tag, the typed-array tag, its
  bytes, the alignment) that the size pass and the write pass both place by one function of a running offset (the
  self-describe prefix included); never a tag hook's answer, which is cached per object and so cannot depend on
  where it lands. `repr/codecs/cbor/cbor.ts` asks for it and reads the wrapper; `data/cbor/typed-arrays.ts` keeps the
  view rule.
- A reader built before this refuses a document holding the wrapper (an unknown tag of the block): no reader of the
  codec has been released.
- The wrapper adds two decoding levels a column, inside `MaxCborDepth`'s slack (the spec says so).
- The codec conformance suite: CBOR's runs gain a check that every typed column of every case decodes as a view
  (`buffer === input.buffer`) when the input starts aligned, except a float column holding a NaN (copied to make it
  canonical) and on a big-endian host (swapped); a case of a column after an odd number of bytes for every
  element type; the wrapper malformed refused.
- The spec's codecs.md › Codecs: the CBOR bullet's block (a spare given to `aligned`) and the view rule.
- A medium test: a 10^6-row `float32` column decoded as a view (no copy) after odd-length content.

## Self-check

- Claim: every typed column a writer writes decodes as a view from an aligned buffer, and no hash moves.
- Negated: a column the writer could not align. The wrapper adds its fixed heads (the tag's, the array's, the byte
  string's) and p padding bytes, p from 0 to 7: eight consecutive sizes, so every residue modulo 8 is reached for any
  tag base, element size and depth; the conformance check runs every element type at every starting residue.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| L1 the `aligned` tag, the padding, the view rule | repr-codecs › Codecs | ALIGN |
