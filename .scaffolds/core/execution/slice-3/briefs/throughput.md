# Lane THROUGHPUT: the S-expression reader to its rate, its rules unchanged

**Model**: strong (a stored spelling's reader). **Base**: `claude/core-repr-needs-2-694a35` at the orchestrator's head
(`git reset --hard claude/core-repr-needs-2-694a35` first; `git log --oneline -1` shows the commit adding this brief or
later). Branch `core/throughput` in `.claude/worktrees/core-throughput`. ALIGN runs beside you in other files: its
heavy runs and yours must not overlap (run your timings when the machine is quiet; report the load you saw).

**Why**: slice-3, stage 3; [reader-throughput](../../../design/reader-throughput.md), T1 and T2 (the authors,
2026-12-09: "Agree both").

**Read first**: the design whole (the rule; this brief does not restate it); `repr`'s spec codecs.md › Atoms' spelling
and Codecs (the S-expression); `repr/codecs/sexpr/read.ts`, the atoms' reading it calls in `tree/`,
`codec/_test/read.heavy.test.ts`, `test-harness/src/timing.ts`.

**Items**, a commit at each:

1. **The fixture first** (T2), at the base before any change: the corpus (a few hundred generated and hand-written
   texts: every atom kind in both dialects, remarks, data forms, operators, errors at every kind of place), the script
   with `--update` writing per text the tree as the JSON codec's text and the issues whole, the committed fixture (under
   1 MB), and the quick test comparing against it. Proof: the test passes at the base; a planted rule change (a
   number read as a string) fails it.
2. **The generator and the guard** (T1): the seeded spec generator shared by the guard and the profile; heavy rows in
   milliseconds (`itWithin`) for `readForms` and `parseSexpr` in both dialects, set from the design's goals with room
   for a slower machine, and a `ratioWithin` against `JsonCodec.decode` of the same tree. Measure the base first and
   report it (MB/s per row, best of several runs).
3. **The speed-ups**, one change a commit, each with its measure before and after and the fixture green: profile
   first (`node --cpu-prof` or equivalent), then change what it names (a delimiter test per character by a regular
   expression to a char-code table; a word read twice under `typed`; `charCodeAt` over `text[i]`; number and quantity
   parsing; symbol interning's cost; allocation per form). Stop when the design's goals are met on this machine, or
   report what the profile says remains.
4. **No spec rule changes**; the spec's Tests section is the orchestrator's (name your tests in the report).

The pinned hash test never edited; no stored hash moves; the codec conformance suite, the fuzz and the dialect tests
unchanged and green.

**Where**: the worktree on `core/throughput`. Touches `packages/core/src/repr/codecs/sexpr/**`, the atoms' reading in
`packages/core/src/repr/tree/` the profile points at, `codec/_test/` (the fixture, the heavy rows), a script under
`packages/core/scripts/` or the test folder for `--update`. Out of scope: CBOR and `data/cbor` (ALIGN's), the work
folder, `.v6/changelogs/`, `package.json`, the lockfile, `TODO.md`. Headers: `@author David Sehnal
<david.sehnal@gmail.com>` if not there, copyright years to 2026. Never touch the network; never `git stash`; logs
`throughput-*` in your own space.

**Checks**, green only on exit 0 with a non-zero count; `npx tsc -b --force` once at the start:
`pnpm test:unit packages/core`, `pnpm test:unit`, `pnpm test:medium`, `npx tsc -b`, `node scripts/workspace/assets.mjs`,
`pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, `node .scaffolds/_method/_checks/file-size.ts --instance
.scaffolds/core`, `node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core`,
`pnpm test:heavy packages/core/src/repr` alone.

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** green and at the goals, or a check failed
twice after a fix, or a step is refused.

**Report** (under 800 words): commits; each item's proof; the rates at the base and after each speed-up; checks with
counts; drift; the changelog line.
