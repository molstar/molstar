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
| designs | atoms, remarks, spellings, change classes, column ranges (built in slice-1); definitions (built in slice-2); heads, record kinds, child places, column alignment, reader throughput, range validators (slice-3); the printer's rate, an implied id, a unit after a slash, `isUnder` (slice-4) | [design/README.md](design/README.md) |
| atoms | symbols, quantities, address atoms (refs), bytes; the `strings` and `typed` text dialects | `repr`'s spec, Values and Atoms |
| remarks | comments and a tool's data on any node, the remark hash, revisions by both hashes, the `remark` op | `repr`'s spec, Remarks |
| spellings | the CBOR codec (tag block 45504–45511); the stored S-expression, shortest floats, declared order | `repr`'s spec, Codecs |
| patches | `set-rows` (copy once, hash once); change classes (`classifyChanges`, seven classes) | `repr`'s spec, Patches |
| addresses | relative addresses (`.`, `./a`, `../c`), resolved against their holder, kept relative through moves | `repr`'s spec, Addresses |
| definitions | defs, uses, holes, overrides, exposed names, integrity and re-validation through uses; `expand`, `expandCache`, `usesOf` | `repr`'s spec, `definitions.md` |
| writing at scale | the S-expression printer linear in its output, `float32Text` without string round trips; an implied id (`KindSpec.idIsHead`); a unit after `/`; `isUnder` public | `repr`'s spec, Codecs, Schema, Values, Addresses |

Needs R1–R23 are built.

## Open

- `packages/core/TODO.md`, Repr: the open items both slices filed (the CBOR tag block's IANA registration, a chunked
  column hash, move and rename inference in `diff`, a `set`'s values read by place below the cap, a use held in an
  `any` param validated as a use, and more).
- State, transactions that overlap (`state/_spec/reconcile.md` §1): transaction 1 edits `b` and waits; transaction 2,
  begun meanwhile by somebody else, breaks `a` and waits; 1 ends first. 1 is reverted for `a`, which it did not touch,
  and says so; its revert took `a`'s edit back, so 2 ends as if all went well, its work gone. On master too. In Struct\*:
  a story step beside a load in the lane. Needs: an update that says which transaction it is of (a handle `transaction`
  gives its edits, passed on by the builders' commits and `updateTree`; no async context in a browser), failures kept by
  it, and either a revert of its own edits only (a patch, not the tree from before) or transactions of strangers one
  after another, which would make a step wait for a load.
- State, the first of two overlapping transactions to end closes both (on master too): transaction 2 begins in 1 and
  outlives it. From then on `withinTransaction` and `isUpdating` are false while 2 is open, its first plain edit clears
  1's undo step, and its own `canUndo` adds none. Ending with the last record instead is not only `state.ts`'s: the
  engine's managers (structure, volume and particles hierarchy, measurements) sync on `events.changed` with
  `inTransaction` false and `isUpdating` false, so who awaited 1 would read them stale until 2 ends. `withinTransaction`
  alone is no cure: a load of its own (`load-document.ts`) stopped beside a stranger's would not be put back. Needs the
  handle above.
- The PR for both slices: its message drafted for the authors, not opened.

## Next

Slice-3 closed (2026-12-09, [its record](records/slice-3/2026-12-09-slice-3.md)): R12–R19, what a language on `repr`
needs, built and gated; its PR message drafted for the authors, not opened. Slice-4 closed (2026-12-10, [its record](records/slice-4/2026-12-10-slice-4.md)): R20–R23,
writing at scale, built and gated; its fold-back applied (item 8 of the guide). Slice-5, outside `repr`
(`execution/slice-5/plan.md`): a Ritter bounding sphere, bytes across realms, the input observer's wheel and
pinch, from the graphics scaffold's needs: built and merged, I1 as an `isPinch` flag (the author's answer), at its last gate (the author's end review). A next `repr` plan starts from `packages/core/TODO.md`'s Repr items, and with item 8: a spelling's draft tables every place a node sits before
Gate 0, a speed-up keeps its predecessor as the oracle, heavy rows run while no sibling work runs one, and an export
finds its copies across the workspace. After the merge, Seq\*'s private `under` moves onto `isUnder` (its session).

`slice-6`, at its Gate 0 (`execution/slice-6/plan.md`): geometry to share (C3–C7) and an error for a download no server
answered (C8).
