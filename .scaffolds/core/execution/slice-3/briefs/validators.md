# Lane VALIDATORS: a range reader gives the validators of the revision it reads

**Model**: strong. **Base**: `claude/core-repr-needs-2-694a35` at the orchestrator's head (`git reset --hard
claude/core-repr-needs-2-694a35` first; `git log --oneline -1` shows the commit adding this brief or later). Branch
`core/validators` in `.claude/worktrees/core-validators`. Nothing beside you.

**Why**: slice-3, R19; [range-validators](../../../design/range-validators.md) V1 (the authors, 2026-12-09: "Agree V1").

**Read first**: the design whole (the rule; this brief does not restate it); `util/_spec/assets.md` §8, §9, §10;
`util/assets-range.ts`, `util/internal/range-pages.ts`, `util/internal/fs.ts`, the assets conformance suite and the
range-read tests.

**Items**, a commit at each:

1. **The field**: `AssetRangeReader.validators` (`{ readonly etag?: string; readonly lastModified?: string }`), filled
   by every store: HTTP (both headers of the first response as sent, a weak tag kept; a 200 the same), `File`
   (`lastModified` as an HTTP date, `new Date(ms).toUTCString()`), a plain `Blob` none, a Node `file://` URL its
   `stat` `mtime` as an HTTP date, the whole-asset fallback `{}`; readers of one key the same object. Proof: tests with
   a fake fetch (each header, both, neither, a weak tag, a 200, a cross-origin response hiding them), a `File`, a
   `Blob`, a Node temp file (no network), two readers of one key; failing on the parent (by type or value).
2. **The conformance suite**: its range reads check `validators` for the sources it has.
3. **The spec**: `util/_spec/assets.md` §10, one bullet (rule and reason: the reader gives the facts, the consumer
   compares across opens; a source with none is compared by size; a change during a reader's life stays a refusal).
   Its lead must start with the words "The reader's validators" (the design's row points to it).

**Where**: the worktree on `core/validators`; `packages/core/src/util/assets-range.ts`, `util/internal/**`, their
tests, the assets conformance suite, `util/_spec/assets.md`. Out of scope: `repr`, the work folder, `.v6/changelogs/`,
`TODO.md`, `package.json`, the lockfile. Headers: `@author David Sehnal <david.sehnal@gmail.com>` if not there,
copyright years to 2026. Never touch the network; never `git stash`; logs `validators-*` in your own space.

**Checks**, green only on exit 0 with a non-zero count; `npx tsc -b --force` once at the start:
`pnpm test:unit packages/core`, `pnpm test:unit`, `pnpm test:medium`, `npx tsc -b`, `node scripts/workspace/assets.mjs`,
`pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, `node .scaffolds/_method/_checks/no-design-citations.ts
--instance .scaffolds/core`. Any other package implementing `AssetRangeReader` or `openRange` (grep the workspace)
compiles: `npx tsc -b` covers it.

**Commit as you go** (`git commit -- <paths>`), messages ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Stop when** green, or a check failed twice after a fix.

**Report** (under 400 words): commits; each item's proof and its failing run; checks with counts; the changelog line.
