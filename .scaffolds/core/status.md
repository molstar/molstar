# @molstar/core: status

`@molstar/core` is Mol\*'s base layer, under every package; its `repr` folder is the tree core languages are written
on, specified in `packages/core/src/repr/_spec/README.md`. This scaffold's first work, `slice-1`, built what `repr`
gives languages that need richer values: four atoms, remarks and a second hash, a CBOR codec, a stored text spelling,
`set-rows` and change classes. Its second, `slice-2`, built relative addresses and definitions: defs, uses, holes, overrides by relative address, exposed names, link integrity through uses and a bounded, shared expansion (`repr/def`).

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | three sources and three precedents, 11 needs restated and placed | [sources/README.md](sources/README.md) |
| designs | atoms, remarks, spellings, change classes, column ranges (built in slice-1); definitions (built in slice-2) | [design/README.md](design/README.md) |
| atoms | symbols, quantities, address atoms (refs), bytes; the `strings` and `typed` text dialects | `repr`'s spec, Values and Atoms |
| remarks | comments and a tool's data on any node, the remark hash, revisions by both hashes, the `remark` op | `repr`'s spec, Remarks |
| spellings | the CBOR codec (tag block 45504–45511); the stored S-expression, shortest floats, declared order | `repr`'s spec, Codecs |
| patches | `set-rows` (copy once, hash once); change classes (`classifyChanges`, seven classes) | `repr`'s spec, Patches |
| addresses | relative addresses (`.`, `./a`, `../c`), resolved against their holder, kept relative through moves | `repr`'s spec, Addresses |
| definitions | defs, uses, holes, overrides, exposed names, integrity and re-validation through uses; `expand`, `expandCache`, `usesOf` | `repr`'s spec, `definitions.md` |

Needs R1–R11 are built.

## Open

- `packages/core/TODO.md`, Repr: the open items both slices filed (the CBOR tag block's IANA registration, a chunked
  column hash, move and rename inference in `diff`, a `set`'s values read by place below the cap, a use held in an
  `any` param validated as a use, and more).
- The PR for both slices: its message drafted for the authors, not opened.

## Next

`slice-3` (its plan in `execution/slice-3/`): R12–R15, the needs a language's design pass found against `repr`'s
code: dotted namespaces and operator data forms, record kinds in definitions, then insert, remove and move by index
among id-less siblings. Gate 0 agreed (2026-12-09); its designs [heads](design/heads.md), [record-kinds](design/record-kinds.md),
[child-places](design/child-places.md).
