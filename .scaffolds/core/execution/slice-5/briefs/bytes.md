# Lane BYTES: bytes recognised across realms

**Model**: fast (a one-line fix and its tests). **Base**: this slice's branch at the orchestrator's head. Branch
`core/slice-5-bytes`. SPHERE and INPUT run beside you; no file is shared.

**Why**: slice-5, stage 1; [drafts/outside-repr.md](../drafts/outside-repr.md) B2, Gate 0's question 2.

**Read first**: B2; `util/type-helpers.ts`; the callers (`io/reader/cif/text/parser.ts`,
`io/reader/common/text/text-byte-tokenizer.ts`; search for others).

**Items**, a commit at each:

1. **B2**: the test by tag. Proof: `type-helpers.test.ts` (quick): a `vm` realm's `Uint8Array` true; `Int8Array`,
   `Uint8ClampedArray`, a string, a `DataView` false; fails on the parent for the realm case.
2. **A reader across realms**: an `@molstar/io` test (`// @vitest-environment jsdom`) parsing CIF bytes made in the
   window's realm. Proof: the test; fails on the parent.

**Where**: a worktree on `core/slice-5-bytes`. Touches `type-helpers.ts`, the two tests. Hot files never staged. Never
touch the network.

**Checks**: `pnpm test:unit packages/core/src/util packages/io`; the type check, lint, format, workspace and instance
checks.

**Commit as you go.** **Stop when** green, or the same check failed twice, or a step is refused.

**Report** (under 200 words): commits; items with proofs; the callers found; the changelog text.
