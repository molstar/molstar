# Lane ROWS: `set-rows`, a patch op on some rows of a column

**Model**: strong (patches). **Base**: `core/scaffold` after REMARKS's merge. Branch `core/rows` in
`.claude/worktrees/core-rows`. Beside you: CBOR part 2 and STORED (codecs only).

**Why**: slice-1, stage 2; the design [column-ranges](../../../design/column-ranges.md), K1, K2 (Gate 0 Q11; budgeted
with its hash, the authors, 2026-12-08: "Agree all four").

**Read first**: the design whole; the spec's Values (columns, ownership, NaN) and Patches; `patch/{patch,work,apply,
language,conformance}.ts`, `schema/{changes,normalize,validate}.ts`, `tree/column.ts`.

**Items**, a commit at each:

1. **The measurement first**: `rows.heavy.test.ts`'s scenario on the parent with a whole-column `set` of the same
   1,000 rows into a 10^7-row float32 column (apply, hashing included); the figure in the report.
2. **The types**: `SetRowsOp`, `RowSet`, `ColumnRows`; `ParamChange.rows`. Proof: a type test.
3. **The op**: writes, refusals (`repr.patch.rows`: no column, type, bounds, order, length), category columns made
   canonical, canonical NaN, `path` into a table's or record's column, the inverse. Proof: patch conformance cases per
   element type, dense and sparse, with their inverses.
4. **Copy once a patch, kept out of the caches** until `finalize` (K2); the no-op test by the written rows' bytes.
   Proof: a test that hashes and compares between ops (a `replace` above, a `set` of the same key) and checks the
   final hash against a fresh tree's.
5. **Normalization and validation** of the written values with a language; `Changes`' `ColumnRows`. Proof: tests.
6. **The patch tree**: `(set-rows :at … :key … :from … :count … :values …)` and `:rows`; `patchFromNode`. Proof: round
   trips through every codec.
7. **The heavy test** `rows.heavy.test.ts` (dense and sparse): its figure against item 1's; budget: no more than one
   copy, one hash and one compare of the column.
8. **The spec**: Patches (`set-rows`), Merge (columns unchanged). Proof: the diff.

**How, Where, Checks, Commit, Stop, Report**: as [atoms.md](atoms.md)'s. `OrderedSet` from `data/int` inside the apply
only.
