# Lane EXT-FAIL: a failed report fetch said

**Model**: Sonnet (two extensions, one behaviour). **Base**: `struct-viewer` (your worktree is cut at the launch's
commit; `git log --oneline -1` shows it or later; stop otherwise). Branch `struct/ext-fail`. Beside you: TESTS-3 (test
files across packages; you touch only these two extensions' tests).

**Why**: EXT-STORIES' find (slice-8 `findings.md` › EXT-STORIES › Open): PDBe's quality theme and RCSB's validation
themes swallow a failed report fetch: the command ends "Colored by …" and the 503 reaches only the console
(`packages/extensions/pdbe/src/structure-quality-report/prop.ts`, `packages/extensions/rcsb/src/validation-report/
prop.ts`). The rule: a failure is said where the person acted (Struct*'s Reporting: the pill, the Log).

**Read first**: `packages/struct/plugin/_spec/README.md` › Reporting; the two extensions' `struct-plugin.ts`, their
`_spec/`; how an extension that does report a fetch failure does it (SB NCBR's tunnels: "ChannelsDB has no tunnels for
1tqn: 503 …" with Retry and Show; Zenodo's records); the stories `PDBe.stories.tsx`, `RCSB.stories.tsx` (Failed).

**Items**:

1. **The failure said**: applying PDBe's quality theme or an RCSB validation theme when the report fetch fails (a
   503, a 404, a network error, a malformed body) fails the command with the service's error, as SB NCBR's does: the
   pill says it (with Retry where the others have it), the Log has the entry; the theme isn't applied (the previous
   coloring stays). Through the extensions' Struct* parts only; v5's behaviour unchanged (v5 parts untouched or, if a
   shared `prop.ts` must change, v5's tests green and its behaviour the same). Proof: a test per extension (red
   before); the Failed stories now show the failure (look: one tab, closed after).

**Where**: a worktree at `.claude/worktrees/ext-fail`. Touches `packages/extensions/{pdbe,rcsb}` and their stories in
`packages/struct/storybook`. Not: the engine, the plugin. Headers per `AGENTS.md`. Never `git stash`, never `git
reset`, never a shell `&`. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`; the two extensions' and the
storybook's tests (`--exclude '**/*particle*/**' --exclude '**/*particle*'`); `node
.scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` once at the end.

**Commit as you go** (`slice-8(ext-fail): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 300 words): commits; the failure's path before and after per extension; the tests (red before); the
look; each check's exit code; any rule broken.
