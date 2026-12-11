# Lane CBOR: CBOR's encoder and decoder (`data/cbor`), then the codec (`repr/codecs/cbor`)

**Model**: strong (a reader of untrusted bytes). **Base**: `core/scaffold` at the orchestrator's head. Branch
`core/cbor` in `.claude/worktrees/core-cbor`. Runs in two parts: **part 1** (items 1–3, new files in
`packages/core/src/data/cbor/` only) beside ATOMS; **part 2** (items 4–7) after ATOMS, REFS and REMARKS merge, from
`core/scaffold` merged into your branch by the orchestrator.

**Why**: slice-1, stage 2 (part 1 early: new files only); the design [spellings](../../../design/spellings.md), S1
(the authors, 2026-12-08: Gate 0 Q8 as recommended, and the review's corrections).

**Read first**: S1 whole; the spec's Codecs (MessagePack, the model to follow); `packages/core/src/data/msgpack/`
(`encode.ts`, `decode.ts`, its extension hooks and its tests), `packages/core/src/repr/codecs/msgpack/`.

**Items**, a commit at each:

1. **The encoder** (`data/cbor/encode.ts`): major types 0–7 for JS values (`null`, booleans, numbers: an integer when
   a safe integer and not -0, else float64; NaN `f97e00`, ±Infinity and -0 half-precision; bigints as tags 2/3;
   strings UTF-8, a lone surrogate throws; `Uint8Array` a byte string; arrays; maps with string keys in insertion
   order), definite lengths only, an extension hook for other values (as MessagePack's), the self-describe prefix
   optional. Proof: byte-exact tests against RFC 8949 Appendix A's examples that it covers.
2. **The decoder** (`data/cbor/decode.ts`): every major type, indefinite lengths read, half and single floats read
   as numbers, tags 2/3 as bigints, an integer past ±2^53 as a bigint, tag 55799 skipped, a tag hook for other tags
   (unknown: the hook's to refuse), typed-array views where aligned, never writing its input; depth bounded; errors
   with offsets (the caller turns them into issues). Proof: Appendix A's decode examples; malformed inputs (truncated,
   bad UTF-8, reserved additional info 28–30, break outside an indefinite item) each an error with its offset; a
   seeded fuzz (never an uncaught throw past the documented error type).
3. **The typed-array tags** as a decoder and encoder hook for plain values (`cborColumnDecoder`): RFC 8746
   little-endian 64, 69, 70, 72, 77, 78, 85, 86 written and read; big-endian 65, 66, 73, 74, 81, 82 read with a
   swap; 68 as uint8; 67, 71, 75, 79, 80, 83, 84, 87 refused. Proof: a test per tag, alignment at every offset 0–7.
4. **The codec** (`repr/codecs/cbor`, `cborCodec(options)`, `CborCodec`): S1's shape (a node a tagged map, keys in
   order, `remarks` included), the atoms (ATOMS's four under the tag block, bytes a byte string), columns, the
   category column, `tagBase` and `selfDescribe`, issues `repr.codec.cbor.*` cataloged. Proof: the codec conformance
   suite whole; `json(cbor(x))` equals `json(x)` on its trees.
5. **The tag block's default**: a block of eight in the first-come first-served range; the orchestrator checks it
   free in the IANA registry before the merge (you choose a candidate and say so).
6. **The heavy test** `cbor.heavy.test.ts`: decode throughput, columns at least 200 MB/s, a node-heavy document at
   least 20 MB/s, as `msgpack.heavy.test.ts`.
7. **The spec**: Codecs gains CBOR (S1). Proof: the diff.

**How**: follow `data/msgpack`'s structure and naming; reuse `util/utf8.ts`; no dependency; a file past 800 lines is a
question.

**Where, Checks, Commit, Stop, Report**: as [atoms.md](atoms.md)'s, touching only `packages/core/src/data/cbor/**`
(part 1) and `packages/core/src/repr/codecs/cbor/**` plus the spec (part 2). The package's `exports` for the new entries
are the orchestrator's: name them in the report. Part 1's report ends the agent's first run; part 2 is a message.
