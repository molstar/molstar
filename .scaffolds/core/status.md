# @molstar/core: status

`@molstar/core` is Mol\*'s base layer, under every package; its `repr` folder is the tree core languages are written
on, specified in `packages/core/src/repr/_spec/README.md`. This scaffold's first work, `slice-1`, plans what `repr`
gains for languages that need richer values, remarks, a binary spelling with open tags, a stored text spelling,
change classes, column ranges and definitions; its drafts wait for the authors' Gate 0.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | three sources and three precedents, 11 needs restated and placed | [sources/README.md](sources/README.md) |
| designs | none agreed yet | [design/README.md](design/README.md) |
| the package | `repr` as its spec says: the tree, values and columns, the pinned hash, addresses, schema, builder, JSON, S-expression and MessagePack codecs, patches, diff, merge | `packages/core/src/repr/_spec/README.md` |

## Open

- `slice-1`: Gate 0, the six drafts and the plan's questions, asked of the authors.

## Next

The authors' answers at Gate 0; then slice-1's stages as its plan says (built after the authors' Gate 0, when a
language on the tree starts building on them).
