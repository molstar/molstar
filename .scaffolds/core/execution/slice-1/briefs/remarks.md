# Lane REMARKS: remarks, the remark hash, revisions by both hashes, the `remark` op

**Model**: strong (identity, patches). **Base**: `core/scaffold` after REFS's merge. Branch `core/remarks` in
`.claude/worktrees/core-remarks`. Nothing beside you in `repr/` (CBOR's part 1 is in `data/cbor` only).

**Why**: slice-1, stage 1; the design [remarks](../../../design/remarks.md), M1–M4 (Gate 0 Q7; the review's
refinements, the authors, 2026-12-08: "Agree all four").

**Read first**: the design whole; the spec's The tree, Identity, Patches, Merge, Codecs; `tree/{node,hash}.ts`,
`patch/{patch,work,apply,diff,merge,language}.ts`, `schema/changes.ts`, `codecs/{json,msgpack,sexpr}`; Seq\*'s
`packages/seq/viewer/src/models/spec.ts` and `packages/seq/core/src/lang/refs.ts` (revision sites).

**Items**, a commit at each:

1. **The types**: `Node.remarks`, `Remark` (`type`, `text?`, `data?`, `at`), `RemarkAnchor`; `assertPrintable` and
   the shape checks accept them. Proof: a type test.
2. **Hashes**: `hashNode` skips remarks (the pinned test untouched); `hashRemarks` computed in the same walk and cached
   beside it; `revisionOf`, `sameRevision`. Proof: tests that a tree's meaning hash is equal with and without remarks,
   the remark hash at every anchor and in slots and data forms, `revisionOf` of a remark-free tree equals `hashNode`.
3. **No-change tests by revision**: `applyPatch`'s `changed` and `base`/`result` checks, `set`'s and `replace`'s no-op
   tests, `diff`'s skips, `merge3`'s equal-change collapse use `sameRevision`. Proof: a remark-only difference planted
   at each, each a test that fails on the parent.
4. **The `remark` op** (`at`, `path?`, `remarks`), its inverse, its refusals, `Changes.remarks`, its patch-tree form
   and `patchFromNode`; `diff` emits it; `merge3`'s `remark` conflict kind. Anchors stay as written through every op.
   Proof: patch conformance cases with inverses; the diff and merge laws' property tests over trees with remarks.
5. **Fields kept**: every path that rebuilds a node field by field keeps `remarks` (normalize, the draft's finalize,
   the decoders, the builder). Proof: a seeded property test: a tree with remarks at every anchor survives each codec,
   `normalize`, `applyPatch` of each op kind, `diff`+apply and `merge3`, both hashes equal.
6. **Codecs**: JSON and MessagePack's `remarks` key (entries by position, `type` not `kind`); the S-expression prints
   remarks (`;` runs, `(@type …)` forms, `PrintOptions.remarks`); its reader reads them only when asked
   (`ReadOptions.remarks`, which STORED turns on for the stored codec); the default reader skips `;` as it does.
   Proof: conformance cases with remarks, every codec.
7. **Composers**: Seq\*'s revision sites move to `revisionOf`, each with a test of a remark-only edit through it.
8. **The heavy test** `diff.heavy.test.ts`: `diff` of two 10^5-node revisions with no remark, within 5 % of the parent.
9. **The spec**: The tree, Identity, Patches, Merge, Codecs for remarks. Proof: the diff.

**How, Where, Checks, Commit, Stop, Report**: as [atoms.md](atoms.md)'s, with the Seq\* sites of item 7 in scope.
`patch/refs.ts` is 974 lines: a change that takes it past 1,000 first splits it as a pure move at the seam between the
ref pass (`mayHoldAtom`, `RefPass`) and the index (`MapRefIndex`, `LiveRefs`). Refs are address atoms now (REFS):
remarks' data holds atoms that are never refs (M1).
