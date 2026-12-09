# Lane GATE1: the fixes GATE 1's read asks for

**Model**: strong (definitions' readers, the spec). **Base**: `claude/core-repr-needs-2-694a35` at the orchestrator's
head (`git reset --hard claude/core-repr-needs-2-694a35` first; `git log --oneline -1` shows the commit adding this
brief or later). Branch `core/gate1` in `.claude/worktrees/core-gate1`. Nothing beside you.

**Why**: slice-3, GATE 1: the spec read against [heads](../../../design/heads.md) H1, H2 and
[record-kinds](../../../design/record-kinds.md) G1 by a fresh agent; the fixes it asks for are a lane of their own,
reviewed as any lane. With them, two nits carried from RECORDS's review and one bug on master that a language's
definitions meet.

**Read first**: the two designs' Decision sections; `repr`'s spec files `README.md`, `codecs.md`, `schema.md`,
`definitions.md`; the files each item names.

**Items**, a commit at each:

1. **code: a field, column or union member named `default`** is skipped by `asData`
   (`schema/definitions.ts` ~298: `if (key === 'default') return v;` at every depth), so the record kind is never read
   there, while `holderOf` (`patch/refs.ts`) and `typeNodes` (`schema/placed.ts`) read it as a type position. Skip
   `default` only as a type record's own key, never as a name in `fields`, `columns` or a union. Proof: tests of a
   field and a column named `default` in both spellings, through `paramSpecOf`, validation, the counts and integrity.
2. **code: merge's holder lookup** (`patch/merge.ts` ~374): a synthetic `set` holder's kind looked up in `theirs` at
   `op.at` finds nothing when a later op of the same side moved the node; fall back to the base. Proof: a merge test
   of a record-kind `with` set then its use moved on one side, both spellings giving the same dependency.
3. **code: validation's def count** (`schema/validate-defs.ts` ~121) counts the `parameters` key only, where
   expansion's def count covers all of the def's params and its custom data; count as expansion does, so validation
   refuses what expansion refuses. Proof: a def whose other params alone pass the bound, refused by both.
4. **code: a `set` putting a hole into a typed slot inside a def body** (`target: (arg t)`) is refused
   (`param.type`): `validateChanges` reads the value with no current language, so the hole check never runs; on
   master already, with or without record kinds. Read it as validation reads a hole in a body. Proof: a patch
   conformance case (with its inverse) in both spellings; RECORDS's workaround in `patch/conformance-records.ts`
   removed.
5. **spec**: (a) the holder rule for a record-kind node stated once, in schema.md › Definitions, Record kinds;
   README › Addresses keeps one clause pointing there (file, section, lead); (b) the namespaced-key rule once, in
   schema.md › Validation, Extension params; codecs.md keeps the spelling rule (quoted when no bare keyword) and points
   there; (c) README › Identity: absent or empty `args` hash alike and are absent in every codec (`(?)` is
   `{ kind: '?' }`), the Operator kinds bullet pointing there; (d) README's "One pattern for …" list gains
   `assertPrintable` (the builder through it); (e) the `strings` default's reason once (codecs.md or README's
   Configuration table, the other pointing to it); (f) history out: codecs.md ~43-44 ("not widened", "were never
   kinds": "Why: a key is no kind; reading it by the kind grammar would make a foreign key an unknown param"),
   codecs.md ~55 ("every existing text…"), schema.md ~183 ("checked as ever", "a newer type's"); (g) schema.md ~176
   the missing full stop after "skipped". Rules and reasons only. Proof: the diff.

Every code fix with a test shown failing without it. The pinned hash test is never edited; no stored hash moves.

**Where**: the worktree on `core/gate1`; `packages/core/src/repr/**` and its `_spec/`. Out of scope: everything else,
the work folder, `.v6/changelogs/`, `package.json`, the lockfile, `TODO.md`. Headers: every file you modify gets
`@author David Sehnal <david.sehnal@gmail.com>` if not already there and its copyright years extended to 2026. Never
touch the network; logs in your own space, files `gate1-*`. Never use `git stash` (the stash is shared with other
worktrees): to show a test failing without a fix, revert the file with `git show HEAD~1:<path> > <path>` or a scratch
copy, and restore it.

**Checks**, each from the worktree root, green only on exit 0 with a non-zero count; `npx tsc -b --force` once at the
start: `pnpm test:unit packages/core`, `pnpm test:unit`, `pnpm test:medium`, `npx tsc -b`,
`node scripts/workspace/assets.mjs`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`,
`node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/core`,
`node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core`,
`pnpm test:heavy packages/core/src/repr` (after `npx tsc -b`). Green at the base (quick 19,223, medium 1,098, `repr`
heavy 48).

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** green, or a check failed twice after a fix,
or a step is refused (report it).

**Report** (under 700 words): commits; each item's proof and its failing run; checks with exit codes and counts;
changed expectations with why; drift.
