# Lane ALIGN: CBOR columns padded by self-describe tags, every column a view

**Model**: strong (a spelling's bytes). **Base**: `claude/core-repr-needs-2-694a35` at the orchestrator's head (`git
reset --hard claude/core-repr-needs-2-694a35` first; `git log --oneline -1` shows the commit adding this brief or
later). Branch `core/align` in `.claude/worktrees/core-align`. THROUGHPUT runs beside you in other files.

**Why**: slice-3, stage 3; [column-alignment](../../../design/column-alignment.md), L1 (the authors, 2026-12-09:
"Agree both", "Nested 55799 tags").

**Read first**: the design whole (the rule; this brief does not restate it); [spellings](../../../design/spellings.md)
S1; `repr`'s spec codecs.md › Codecs; `data/cbor/{encode,decode,typed-arrays}.ts`, `repr/codecs/cbor/cbor.ts`, the
codec conformance suite and how CBOR runs it.

**Items**, a commit at each:

1. **The encoder places an aligned column**: the aligned-content value in `data/cbor/encode.ts`, placed by one function
   of a running offset in the size pass and the write pass (the self-describe prefix included); the fewest nested
   self-describe tags that align the payload to its element size; the plain-value encoder of `data/cbor` too. Proof:
   unit tests at every starting residue 0..7 for every element size, byte-exact against a hand-built expectation
   (an independent oracle: offsets computed by hand, not by the encoder).
2. **The codec asks for it**: every typed column and a category's codes in `repr/codecs/cbor/cbor.ts`. Proof: the
   conformance suite's CBOR runs check every typed column decodes as a view (`buffer === input.buffer`) from an aligned
   input, except a float column holding a NaN and on a big-endian host; a case of a column after odd-length content
   for every element type; failing on the parent.
3. **The reader drops nested self-describe tags without a depth level**: `data/cbor/decode.ts`. Proof: a document of
   a column at `MaxDepth` with seven nested tags reads; one past the bound is refused as before.
4. **A medium test**: a 10^6-row `float32` column decoded as a view after odd-length content.
5. **The spec**: codecs.md › Codecs, the CBOR bullet: the padding and the view rule, rules and reasons only.

Every new test shown failing on the parent. The pinned hash test never edited; no stored hash moves (bytes are no
hash). `json(cbor(x)) = json(x)` holds (the suite).

**Where**: the worktree on `core/align`. Touches `packages/core/src/data/cbor/**`, `packages/core/src/repr/codecs/cbor/**`,
the codec conformance suite's CBOR checks, their tests, `_spec/codecs.md` (the CBOR bullet only). Out of scope: the
S-expression reader and `tree/` (THROUGHPUT's), the work folder, `.v6/changelogs/`, `package.json`, the lockfile,
`TODO.md`. Headers: `@author David Sehnal <david.sehnal@gmail.com>` if not there, copyright years to 2026. Never touch
the network; never `git stash`; logs `align-*` in your own space.

**Checks**, green only on exit 0 with a non-zero count; `npx tsc -b --force` once at the start:
`pnpm test:unit packages/core`, `pnpm test:unit`, `pnpm test:medium`, `npx tsc -b`, `node scripts/workspace/assets.mjs`,
`pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, `node .scaffolds/_method/_checks/file-size.ts --instance
.scaffolds/core`, `node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core`,
`pnpm test:heavy packages/core/src/repr/codecs/cbor` alone (the CBOR decode rows within 2 % of the parent; measure the
parent first).

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** green, or a check failed twice after a fix,
or a step is refused.

**Report** (under 700 words): commits; each item's proof and its failing run; checks with counts; measurements,
parent and yours; drift; the changelog line.
