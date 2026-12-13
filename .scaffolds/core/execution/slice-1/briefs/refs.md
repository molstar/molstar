# Lane REFS: refs as address atoms, followed and judged with or without a language

**Model**: strong (patches' identity and link integrity). **Base**: `core/scaffold` after ATOMS's merge. Branch
`core/refs` in `.claude/worktrees/core-refs`. Nothing beside you.

**Why**: slice-1, stage 1; [atoms](../../../design/atoms.md), A3, and its Consequences' composer sites (the authors,
2026-12-08, Gate 0 Q4 as recommended).

**Read first**: A3 and Consequences of the design; the spec's Patches (refs follow, the ref index, link integrity, the
inverse's restoring sets, `inverseNeeds`) and Merge (independence by node); `patch/{refs,work,apply,merge,language}.ts`;
Seq\*'s `packages/seq/core/src/lang/refs.ts` and every `parseAddress` of a ref value in `packages/seq`.

**Items**, a commit at each:

1. **Normalization**: an address string in a `ref` slot (not with `in`) becomes an `AddressAtom`; one with `in` stays
   a string. Proof: normalize tests; the builder's ref params typed and normalized.
2. **The ref index reads atoms anywhere**: sites for address atoms in every value (`custom`, `any`, lists, records,
   args, tables), with or without a language; string refs in typed slots as before. Proof: `refindex.test.ts` cases.
3. **Rewriting**: `Work.rewrite` writes an atom at any path (`custom` included); moves rewrite atoms with no language
   (`refs: 'rewritten'` when it did; `'not-rewritten'` only for string refs without a language); nested addresses are
   part of their atom; a stored patch's `at`/`parent` and `place.after` stay strings by their own rule. Proof: patch
   conformance cases (with and without a language) and their inverses; the diff and merge property tests green.
4. **Link integrity and merge** read atoms: dangling, rebound and `inverseNeeds` for atoms in `custom`; merge's
   dependencies by an atom's id runs. Proof: cases both ways round.
5. **Composers**: Seq\*'s `refAddresses` and every site reading a ref as a string (the design's list, by search),
   moved to read atoms, each with a test through it on a normalized spec. Struct\*'s plugin and `@molstar/io` checked
   the same way. Proof: the sites listed, their tests.
6. **The spec**: Patches (refs follow, ref index, link integrity) and Schema (refs) for atoms. Proof: the diff.

**How, Where, Checks, Commit, Stop, Report**: as [atoms.md](atoms.md)'s, with `packages/seq/**`,
`packages/struct/plugin/**`, `packages/io/**` in scope for item 5 only. Performance: `scale.test.ts`'s ref index build
within 10 % of the parent with no atom in `custom` (report both figures). A stored hash that moves (a fixture, a
pinned revision in a composer's test) is listed with why: Q4 agreed that normalized trees holding refs move once.
