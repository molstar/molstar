# Column alignment: the CBOR writer pads a typed column with self-describe tags so every column decodes as a view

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
- CBOR's non-preferred heads (a length or tag argument written wider than needed, RFC 8949, section 3): considered;
  their
  sizes (1, 2, 3, 5, 9 bytes) cannot reach every residue modulo 4 or 8 for a long column, so they do not guarantee it.

## Decision

### L1 Padding by self-describe tags

- **The padding is CBOR's self-describe tag (55799), nested 0 to 7 times over the typed-array tag**: each costs three
  bytes, and since 3 and 8 share no factor, k from 0 to 7 reaches every residue modulo 8. The writer nests the fewest
  that place the payload at an offset from the document's start that is a multiple of its element size (1, 2, 4 or
  8); a column already aligned gets none. A category column's codes (`int32`) are padded the same way inside their
  tag. The same holds for the plain-value encoder of `data/cbor`, which has no tag block. Why this tag: every CBOR
  reader drops it wherever it stands (RFC 8949 gives it no meaning but "this is CBOR"; the codec's spec skips it on
  read anywhere), so a reader with no tag table still reads the column as it is; no tag of
  the block is spent.
- **The reader** drops the nested tags as it drops any self-describe tag, and never counts them against its depth
  bound. A column decodes as a view when its payload is aligned in the input's buffer (the document's offset in it
  included), else one copy.
- **Deterministic**: the same tree written with the same options gives the same bytes; the hash is of the tree, never
  of bytes, so no hash moves. `json(cbor(x))` stays `json(x)`: the padding is no value.
- **Where it holds**: a document whose bytes start at an offset aligned to 8 in their buffer (a file read whole, a
  fetched `ArrayBuffer`) gives every column as a view; one embedded at another offset gives views where the residues
  happen to agree, else copies.

## Rejected alternatives

- **Non-preferred heads**: no new tag, but they cannot reach every residue (Precedents). Rejected.
- **A padding tag of the block** (`[padding bytes, column]` under a spare tag, at most 12 bytes): fewer bytes than
  up to 21, but a reader without the tag refuses the document and a reader with no tag table sees an array, not a
  column. Rejected (the authors, 2026-12-09: "Nested 55799 tags").
- **Always eight bytes of alignment**: a `uint8` or `int16` column pays for nothing. Rejected: the element size.
- **Padding every column, aligned or not**: two bytes a column for nothing. Rejected: only where needed.

## Consequences

- `data/cbor/encode.ts` holds the mechanism: an aligned-content value (the typed-array tag, its bytes, the
  alignment) that the size pass and the write pass both place by one function of a running offset (the self-describe
  prefix included); a tag hook may answer with one: what it answers is cached per object, its padding placed anew at
  each place it is written. `repr/codecs/cbor/cbor.ts` asks for it for every column; a category's codes, already
  canonical (first-use order, no unused value) as this writer writes them, are taken in place, else rebuilt;
  `data/cbor/decode.ts` drops nested self-describe tags without a depth level; `data/cbor/typed-arrays.ts` keeps the
  view rule.
- The codec conformance suite: CBOR's runs gain a check that every typed column of every case decodes as a view
  (`buffer === input.buffer`) when the input starts aligned, except a float column holding a NaN (copied to make it
  canonical) and on a big-endian host (swapped); a case of a column after an odd number of bytes for every
  element type.
- The spec's codecs.md › Codecs: the CBOR bullet's padding by self-describe tags and the view rule.
- A medium test: a 10^6-row `float32` column decoded as a view (no copy) after odd-length content.

## Self-check

- Claim: every typed column a writer writes decodes as a view from an aligned buffer, and no hash moves.
- Negated: a column the writer could not align. The padding adds 3k bytes, k from 0 to 7: 0, 3, 6, 9, 12, 15, 18, 21,
  which are 0, 3, 6, 1, 4, 7, 2, 5 modulo 8,
  so every residue is reached for any element size and depth; the encoder's tests place every element size at every
  starting residue, and the conformance case puts a column of every element type after odd-length content.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| L1 padding by nested self-describe tags, the view rule | repr-codecs › Codecs | ALIGN, GATE3 |
