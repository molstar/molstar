# @molstar/core: status

`@molstar/core` is Mol\*'s base layer, under every package; its `repr` folder is the tree core languages are written
on, specified in `packages/core/src/repr/_spec/README.md`. This scaffold's first work, `slice-1`, built what `repr`
gives languages that need richer values: four atoms, remarks and a second hash, a CBOR codec, a stored text spelling,
`set-rows` and change classes. Its second, `slice-2`, plans definitions.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | three sources and three precedents, 11 needs restated and placed | [sources/README.md](sources/README.md) |
| designs | atoms, remarks, spellings, change classes, column ranges (built in slice-1); definitions (Provisional, slice-2) | [design/README.md](design/README.md) |
| atoms | symbols, quantities, address atoms (refs), bytes; the `strings` and `typed` text dialects | `repr`'s spec, Values and Atoms |
| remarks | comments and a tool's data on any node, the remark hash, revisions by both hashes, the `remark` op | `repr`'s spec, Remarks |
| spellings | the CBOR codec (tag block 45504–45511); the stored S-expression, shortest floats, declared order | `repr`'s spec, Codecs |
| patches | `set-rows` (copy once, hash once); change classes (`classifyChanges`, seven classes) | `repr`'s spec, Patches |

Needs R1–R9 are built; R10 and R11 (relative addresses, definitions) are slice-2's.

## Open

- `slice-2`: drafted at slice-1's close (2026-12-08); its Gate 0 waits for a language on the tree that writes
  definitions.
- `packages/core/TODO.md`, Repr: the open items slice-1's spec read filed (the CBOR tag block's IANA registration, a
  chunked column hash, move and rename inference in `diff`, and more).

## Next

slice-2's Gate 0, when a language on the tree starts writing definitions: its six questions, read against that
language's cases.
