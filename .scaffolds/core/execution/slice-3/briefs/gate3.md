# Lane GATE3: the fixes GATE 3's read asks for

**Model**: strong. **Base**: `claude/core-repr-needs-2-694a35` at the orchestrator's head (`git reset --hard
claude/core-repr-needs-2-694a35` first; `git log --oneline -1` shows the commit adding this brief or later). Branch
`core/gate3` in `.claude/worktrees/core-gate3`. Nothing beside you.

**Why**: slice-3, GATE 3: the spec read against [column-alignment](../../../design/column-alignment.md) L1 and
[reader-throughput](../../../design/reader-throughput.md) T1–T2 by a fresh agent; its fixes are a lane of their own.

**Read first**: both designs (revised at the commit before this brief); `repr`'s spec `codecs.md` › Codecs,
`README.md` › One NaN and Tests; `repr/codecs/cbor/cbor.ts`, `repr/tree/column.ts` (`categoryFromCodes`,
`canonicalView`), `codec/conformance.ts` (`copiedColumns`), `codec/_test/sexpr-corpus.ts`, `sexpr-fixture.*`.

**Items**, a commit at each:

1. **code: a category's codes a view** (column-alignment, Consequences): a decoded category whose codes are already
   canonical (first-use order, no unused value: one scan) takes its codes in place (a view when aligned), else is
   rebuilt as now; CBOR and MessagePack alike where they share the path. `copiedColumns` inspects a category's
   `codes.buffer` (its doc "every typed column" then true); the test pinning the exemption in `codec/_test/codec.test.ts`
   changes to the rule. Identity: the hash and equality of a category unchanged (the canonical form is what the tree
   holds; prove a non-canonical input still rebuilds and hashes as before). Proof: failing on the parent.
2. **code: the fixture appends** (reader-throughput T2): `corpus()` takes mutation sources so that a tree added to
   the conformance suite never moves an existing text (sources from the hand-written and random texts, or printings
   by tree name); new trees' printings last. `--update` refuses to change or drop an existing record unless given a
   second flag (`--rules`), printing which records would change. The corpus comment true to it. Regenerate once if the
   source change moves records (a change of the corpus, not of the reader: say so in the commit, and show no reading
   of an unchanged text differs). Proof: a planted reorder of the conformance trees leaves the fixture test green
   with no `--update`; `--update` without the flag refuses a changed record.
3. **spec: Tests** (`README.md` › Tests): name, per lane, the fixture (quick: the corpus in four readings; medium: the
   seeded sweep by hash) and its rule (a changed record is a change of the reader's rules; a new text appends), the
   rate guard (heavy: a bound and a ratio to the JSON codec; no figure), the CBOR padding at every residue and size and
   `checkCodec`'s `views` (quick), the 10^6-row float32 view (medium).
4. **spec: one statement each**: the NaN-copy rule kept in README.md › One NaN; codecs.md's three other statements
   (MessagePack › Zero copy, CBOR columns, the view rule) cite it (file, section, lead). The odd-offset conformance
   case kept in the conformance bullet; the CBOR bullet points to it. The view rule true to item 1 (a category's
   codes a view when canonical).
5. **spec: no history, no alternatives**: codecs.md ~215 "the hash … does not move" → "the hash is of the tree, never of
   its bytes"; ~210-214 keep the reason (three bytes a tag, 3 and 8 coprime: every residue; every reader drops 55799),
   cut the rejected alternatives.

**Where**: the worktree on `core/gate3`; `packages/core/src/repr/**` and its `_spec/`. Out of scope: everything else,
the work folder, `.v6/changelogs/`, `package.json`, the lockfile, `TODO.md`. Headers: `@author David Sehnal
<david.sehnal@gmail.com>` if not there, copyright years to 2026. Never touch the network; never `git stash`; logs
`gate3-*` in your own space.

**Checks**, green only on exit 0 with a non-zero count; `npx tsc -b --force` once at the start:
`pnpm test:unit packages/core`, `pnpm test:unit`, `pnpm test:medium`, `npx tsc -b`, `node scripts/workspace/assets.mjs`,
`pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, `node .scaffolds/_method/_checks/file-size.ts --instance
.scaffolds/core`, `node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core`,
`pnpm test:heavy packages/core/src/repr` alone. Green at the base (quick 19,276, medium 1,103, `repr` heavy 63).

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** green, or a check failed twice after a fix,
or a step is refused.

**Report** (under 500 words): commits; each item's proof; checks with exit codes and counts; a category decode
measured before and after (10^6 codes).
