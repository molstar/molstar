# Lane RECORDS: a record kind read at a definition's records

**Model**: strong (definitions: validation, expansion, integrity through uses). **Base**:
`claude/core-repr-needs-2-694a35` at the orchestrator's head (`git reset --hard claude/core-repr-needs-2-694a35`
first, then `git log --oneline -1` shows the commit adding this brief or later; stop otherwise). Branch `core/records`
in `.claude/worktrees/core-records`. HEADS runs beside you in other files (the plan's "Files apart").

**Why**: slice-3, stage 1; [record-kinds](../../../design/record-kinds.md), G1 (Gate 0, 2026-12-09: "Agree as
recommended"; the review's calls: "Accept all six").

**Read first**: the design whole (it is the rule; this brief does not restate it); [definitions](../../../design/definitions.md)
D1, D3, D4, D5 for the passes it extends; `repr`'s spec: schema.md › Schema › Definitions and Parameters inside a
body, definitions.md whole; the files the design's Consequences names.

**Items**, a commit at each:

1. **The reader and `checkLanguage`**: `DefinitionsSpec.recordKind`; one reader of a record or a record-kind node;
   `definitionsMisfits` per the design's `checkLanguage` and Malformed bullets. Proof: `check` tests (each declaration
   shape accepted or refused; a record kind with ids, data, params or another role refused).
2. **Validation and the skeleton**: parameters (at every record position of a type), arguments, exposed names read
   through the reader; the generic walk skipping these places; one issue for a malformed one at the record's path;
   holes and uses found inside. Proof: validation tests in both spellings, the paths named.
3. **Normalization, change validation, counts**: a record-kind node's params normalized, the node kept; the placed
   counts reading the record (validation's count equal to expansion's at the bound, both spellings). Proof: tests.
4. **Expansion and the cache**: arguments, the exposed table, `countDef`, `argsKey` hashing the record as read; uses
   in either spelling sharing an instance; defs in two spellings keyed apart. Proof: `expand.test.ts` cases; the
   expansion property test run over both spellings comparing derived trees by meaning (quick seeds and a medium
   sweep at 100×), its oracle independent (substitution by hand).
5. **Integrity through uses**: a ref argument in a record-kind `with` followed through a move and a rename; an exposed
   name in a record-kind `exposes` reached and kept by link integrity; re-validation of uses after a `set` of the
   key. Proof: `conformance-defs.ts` cases in both spellings with inverses.
6. **The spec**: the design's In the specs rows (schema.md › Schema › Definitions; definitions.md › The surface and
   Expansion, the cache-key line), rules and reasons only, no history, no language's name. Proof: the diff.

Every new test is shown failing on the parent (or with its fix reverted), named in the report. The pinned hash test is
never edited; no stored hash may move (stop and ask if one would).

**How**: reuse `@molstar/core`'s helpers and `recordAt`'s neighbourhood; `def/expand.ts` is at 834 lines (a
`file-size` note): do not grow it; if you must, split it along its seams first with no behaviour change, in its own
commit. A walk over shared values reads each object once (the manifest's rule): a record-kind node held at many
places is read once. Performance: the quick representative of expansion once with a record kind; `expand.heavy.test.ts`
within its bounds.

**Where**: the worktree on `core/records`. Touches `schema/definitions.ts` (but not the exposed step's pattern
line, HEADS's), `schema/validate-defs.ts`, `schema/skeleton.ts`, `schema/normalize.ts`,
`schema/validate-changes.ts`, `schema/checker.ts`, `schema/placed.ts`, `schema/language.ts` (the `DefinitionsSpec`
field), `def/`, `patch/def-refs.ts` (tests only unless a change is needed), `patch/conformance-defs.ts`, their
tests, and the spec sections above. Out of scope: `tree/`, `codec/`, `codecs/`, `schema/check.ts`, `patch/work.ts`
(HEADS's); the work folder, `.v6/changelogs/`, `packages/core/package.json`, `pnpm-lock.yaml`, `TODO.md` (name what
you need in the report). Headers: the root `AGENTS.md` rule: every file you modify gets
`@author David Sehnal <david.sehnal@gmail.com>` (the git user) if not already there, and its copyright years extended
to 2026. Never touch the network. Write only in your worktree and your own temporary space; logs to files named
`records-*`.

**Checks**, each its own command from the worktree root, green only on exit 0 with a non-zero test count;
`npx tsc -b --force` once at the start: `pnpm test:unit packages/core` (edit loop), then `pnpm test:unit` (the whole
workspace), `pnpm test:medium`, `npx tsc -b`, `node scripts/workspace/assets.mjs`, `pnpm lint`, `pnpm format:check`,
`pnpm check:workspace`, `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/core`,
`node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core`, and
`pnpm test:heavy packages/core/src/repr/def` (after `npx tsc -b`). All were green at the base (quick 19,164, medium
1,098).

**Commit as you go**, your own paths only (`git commit -- <paths>`), each item before the next, ending each message
with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the
permission system (report it; don't work around it).

**Report** (under 900 words): commits; each item with its proof and the test shown failing on the parent; each check
with exit code and test count; the measurements; changed expectations with why; what you left out; drift between
design, spec and code; the changelog text (one line for `.v6/changelogs/`).
