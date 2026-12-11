# Lane SPELL: an implied id, `isUnder` public

**Model**: strong (every reading of a node's id). **Base**: this slice's branch at `d0dd70a16` or later (PRINT, UTIL
and P6 committed there). P6 is built (d0dd70a16); this lane is P4 and P5.

**Why**: slice-4, stage 1; [spellings](../../../design/spellings.md) S3 and S5 (Gate 0, 2026-12-10: "all as
recommended"; question 3, `KindSpec.idIsHead`).

**Read first**: S3 and S5 whole (they are the rule; this brief does not restate them); `repr`'s spec: README ›
Addresses, codecs.md › Codecs (S-expressions), schema.md › Schema; `codecs/sexpr/print.ts` (`nodeDoc`),
`codecs/sexpr/read.ts` (`toNode`, `parseSexpr`, `formToValue`), `codecs/sexpr/sexpr.ts`, `schema/language.ts`
(`KindSpec`, `dataFormsOf`), `schema/check.ts`, `tree/address.ts` (`isUnder`), `patch/paths.ts`.

**Items**, a commit at each or together:

1. **S5**: "`isUnder` from `repr/tree`: whether an address is at or below another, by ids, exported as the tree's one
   copy; the patch's and the tests' prefix tests are it." Proof: `tree/_test/address.test.ts` cases (equal, below,
   beside, above, the root `[]`); the private copies in `patch/_test/*` removed for the export; `patch/paths.ts`
   re-exports the tree's.
2. **S3 the language**: `KindSpec.idIsHead?: true`; `checkLanguage` refuses it on a kind that is no id, a data form, or
   one whose `ids` is not `'required'`; `idIsHeadOf(languages)` beside `dataFormsOf`. Proof: `check` tests, each
   refusal and the accepted shape.
3. **S3 the printer and the reader**: the printer leaves out an id equal to the head of an `idIsHead` kind in the
   language it prints in, writes any other, and throws on such a node with no id; `ReadOptions.idIsHead` gives the head
   as the id where none is written (never in a data form); `sexprCodec({ language })` reads its language's. Proof:
   round trips with the language (printed without the id, read back equal by hash), with another id, without a
   language (every id printed), the codec's `decode(encode(x))`, a child and a slot's node; the reader's fixture
   unchanged (`node packages/core/src/repr/codec/_test/sexpr-fixture.mjs`, no `--update`).
4. **The spec**: S3's and S5's rows (codecs.md › Codecs; schema.md › Schema; README › Addresses) and README ›
   Configuration's rows, rules and reasons only, no composer's or language's name. Tests are named in the report.

Every new test is shown failing on the parent (or with its fix reverted). The pinned hash test is never edited; no
stored hash may move.

**How**: the reader threads one set more beside the data forms, no cost a node beyond a set lookup when no id is
written; the reader's rate (`sexpr-rate.heavy.test.ts`) not lowered, the printer's (`print-rate.test.ts`) measured.
Composers: search `packages/**`, `apps/**` for `isUnder` and `KindSpec` copies; nothing outside `repr` changes.

**Where**: `packages/core/src/repr/{tree,schema,codecs/sexpr,patch}` and their tests, the spec sections above. Out of
scope: `packages/core/package.json`, `pnpm-lock.yaml` (none needed: `repr/tree` and `repr/schema` are exported
entries). Headers per the root `AGENTS.md`.

**Checks**: the loop's, from the worktree root; `pnpm test:unit packages/core packages/seq packages/struct` in the edit
loop; the heavy lane for `packages/core/src/repr` after `npx tsc -b`, nothing else running.

**Report**: commits; each item with its proof and the test shown failing on the parent; each check with exit code and
test count; the measurements; drift between design, spec and code; the changelog text.
