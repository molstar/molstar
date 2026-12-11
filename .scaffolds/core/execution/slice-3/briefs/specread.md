# Lane SPECREAD: the spec whole, true and each rule once

**Model**: strong. **Base**: `claude/core-repr-needs-2-694a35` at the orchestrator's head (`git reset --hard
claude/core-repr-needs-2-694a35` first; `git log --oneline -1` shows the commit adding this brief or later). Branch
`core/specread` in `.claude/worktrees/core-specread`. Nothing beside you.

**Why**: slice-3, SPECREAD: `repr`'s spec read whole against the slice's designs by a fresh agent; spec edits only,
no code (one code comment excepted, item 13).

**Items** (paths under `packages/core/src/repr/_spec/`; line numbers as read at the base), a commit for 1, one for
2-5 (Tests and Configuration), one for 6-7, one for 8-12, one for 13:

1. patches.md ~254: `ClassedChange`'s shape gains `child?` (as `patch/classes.ts` declares).
2. README.md › Tests, Quick: record kinds (checkLanguage's refusals; both spellings at every key through validation,
   expansion, link integrity and the placed bound; a record-kind node held at many places read once an object;
   `conformance-records.ts`); no empty list (`empty-lists.test.ts`); the operator kinds' schema cases; `data/cbor`'s
   nested self-describe tags at the depth bound. Medium: `relative-property.test.ts`'s sweep.
3. patches.md ~335-343: the conformance files list names `conformance-records.ts` (each case in both spellings).
4. README.md › Configuration: rows for `DefinitionsSpec.recordKind` (absent: none; reason: a language with no bare
   record names one), `maxOps` (10,000), `maxIssues` (100), the printing's column head (8) — each default as the code
   has it (verify) with its reason from the section that states it; those sections then cite the row.
5. schema.md ~58-59 and definitions.md ~329: the bounds' figures cite Configuration instead of repeating them.
6. codecs.md ~229-230 "For a plain value": `cborColumnEncoder` writes aligned, as the codec does (Aligned columns).
7. patches.md: `diff`'s three laws stated once under `diff` (read them from the property tests: what each law checks),
   with a lead; "law 1" (~117) and "Law 3" (~301) and README › Tests' "diff's three laws" refer to it.
8. README.md ~162-165: the head token rule and its example kept only in codecs.md "Atoms' spelling", The head token;
   README keeps one line and a link naming file, section and lead.
9. codecs.md ~198-201 vs ~209-211 (and MessagePack ~165-166): the view rule once, in Aligned columns; the others point
   to it.
10. The `ordered` rule once, in schema.md › Schema, Kinds; patches.md ~272 and the README Configuration row's reason
    link to it.
11. Figures outside Tests: patches.md ~110-111 "ten writes … what one does" → "any number of writes … what one does";
    README.md ~249 "(3 to 4 deep)" and codecs.md ~72 "(at most 8 values)": keep only if a rule (a bound the code
    holds), else cut.
12. README.md ~38: the patches.md row names the index place and `child`, and `set-rows`.
13. `codec/_test/sexpr-rate.heavy.test.ts` ~29: the comment's history wording ("before the char-code reading took")
    reworded to what the row measures.

**Where**: the worktree on `core/specread`; `packages/core/src/repr/_spec/**` and the one test comment. Out of scope:
code, the work folder, `.v6/changelogs/`, `TODO.md`. Never touch the network; never `git stash`; logs `specread-*` in
your own space. Headers: the test file's `@author David Sehnal <david.sehnal@gmail.com>` if not there, years to 2026.

**Checks**: `pnpm format:check`, `pnpm lint`, `node .scaffolds/_method/_checks/no-design-citations.ts --instance
.scaffolds/core`, `node .scaffolds/_method/_checks/links.ts`, `pnpm test:unit packages/core` (spec examples in tests,
if any). Each true statement checked against the code (file:line in your report).

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Report** (under 400 words): commits; per item what
changed and the code line it was checked against; checks.
