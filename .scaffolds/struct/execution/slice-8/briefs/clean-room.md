# Lane CLEAN-ROOM: 15 files re-implemented

**Model**: strong (a rewrite that must keep behaviour exact: measurement code, a data model, an exporter). **Base**:
`struct-viewer` (your worktree is cut at the launch's commit; `git log --oneline -1` shows it or later; stop
otherwise). Branch `struct/clean-room`. Beside you: V5-3 (plugin features) and UI-3 (ui patterns, views) in review; you
don't touch their files.

**Why**: the author, 2026-12-01: re-implement these files separately, adjusting naming if needed; "let's schedule a
lane for this right now".

**The files** (15):

- `test-harness/src/`: `alloc.ts`, `heap.ts`, `quick.ts`, `scaling.ts`, `timing.ts`, `vitest.mjs`, `perf-reporter.mjs`,
  `_test/heap.test.ts`
- `packages/extensions/model-archive/src/`: `pae/data.ts`, `pae/associated.ts`, `quality-assessment/auto-preset.ts`,
  `quality-assessment/plddt-bands.ts`, `_test/associated-fixture.ts`
- `packages/extensions/model-export/src/pdb.ts`
- `packages/extensions/kinemage/src/_test/kin-fixture.ts`

**Items**, a commit per area (test-harness; model-archive; model-export; kinemage):

1. **Write each anew, not edited**: for each file, take what it must do from outside it — its exports as its callers
   use them (`git grep` the imports), its tests, the specs and formats it serves (PDB's format, PAE's and pLDDT's as
   ModelArchive/AlphaFold define them, V8's GC profiler, Vitest's config) — and write a new implementation from that,
   in your own structure and words. Never copy or paraphrase the old file's code or comments line by line; don't keep
   it open while writing the new one. The old file is deleted in the same commit.
2. **Names**: keep the public names where callers rely on them, unless a clearer name is warranted ("adjust naming if
   needed"); a renamed export or file updates every caller in the same commit. The headers: the Mol* copyright and the
   authors who write the new file (`@author David Sehnal <david.sehnal@gmail.com>`) only.
3. **Same behaviour**, proved: every existing test of these modules and of their callers passes unchanged (a test
   that was itself a marked file is rewritten anew too); for the test harness, each tier run once on a package that uses
   it (`test:perf`, `test:heap`, `test:scaling` where a package has them; the struct plugin's perf baseline unchanged
   within its threshold) and `itWithin` in quick and heavy mode; for model-export, a PDB written for a fixture
   byte-identical to the old writer's (record the old output first, before deleting); for model-archive, the PAE matrix
   and picture and the pLDDT bands equal to the old ones on the fixture (recorded first).
4. **Nothing left**: none of the 15 old files remains, and no line of theirs is carried into a new file.

**Where**: a worktree at `.claude/worktrees/clean-room`. Touches only the 15 files, their replacements and their
callers' imports. Not the engine (`packages/graphics`, `model`, `core`: stop and report). This lane commits its own
manifest or export-map changes (if a file is renamed) in one commit of their own, listed. Headers per `AGENTS.md`.
Never `git stash`, never `git reset`, never a shell `&`. Write only in your worktree and your own temporary space. Never
touch the network.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`; the quick lane for
`test-harness`, `packages/extensions/{model-archive,model-export,kinemage}` and every package that imports
`@molstar/test-harness` (`--exclude '**/*particle*/**' --exclude '**/*particle*'`); `node
.scaffolds/struct/execution/merge-checks.mjs --base struct-viewer`. One wide run at a time.

**Commit as you go** (`clean-room: …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop when**
the checks are green and item 4 holds, or the same check failed twice after a fix, or a step is
refused by the permission system (report it; don't work around it).

**Report** (under 500 words): commits; each file → its replacement (renamed or not, callers updated); the behaviour
proofs (the recorded outputs compared, the tiers run); each check's exit code; any rule broken.
