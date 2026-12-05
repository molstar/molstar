# Lane EXT-STORIES: a Storybook entry for every extension

**Model**: Sonnet (a closed list of stories on an existing precedent). **Base**: `struct-viewer` (your worktree is cut
at the launch's commit; `git log --oneline -1` shows it or later; stop otherwise). Branch `struct/ext-stories`. Beside
you: MEMORY (test config and test files; you don't touch `vitest.config.ts`).

**Why**: slice-8's Gate 1 (the author, 2026-12-01: "ok, let's do a loop for overnight run for this"); `review.md` ›
Sort A3, the author: "every extension shuold get a storybook entry?".

**Read first**: `packages/struct/storybook/src/_stories/viewer/PAE.stories.tsx` and `AssemblySymmetry.stories.tsx` (the
precedent: the real plugin and viewer composed as the app composes them, the extension's parts lazy, its service a
stand-in in the asset manager answering in the service's shape: no network); `storybook/packages.ts`; each extension's
`struct-plugin.ts`, `struct-viewer.tsx` and its `_spec/`; `apps/struct-viewer`'s composition (which extensions it
adds and how); `packages/struct/storybook/src/_stories/docs/` (the docs test lists the stories).

**Items**, a commit per few extensions:

1. **An entry for each extension with a Struct* part that has none**: anvil, backgrounds, command-language (if
   Console isn't it: say), debug-helpers, dnatco, g3d, geo-export, kinemage, model-archive's quality part (PAE has
   one), pdbe, rcsb, sb-ncbr, wwpdb, zenodo — under `Struct*/Viewer/Extensions/<Name>`. Each shows what the extension
   adds to the viewer (its panels, menus, Home sections, Scene rows, formats, representations, exports), live on a
   local fixture (the repo's test fixtures or one made in code); a service it fetches from answered by a stand-in, as
   PAE's; the states worth seeing (loading, failed, empty) where the extension has them. Proof: each story renders in
   the browser with no console error.
2. **Headless twins**: each story's composition tested once in the quick lane (the docs or stories test pattern the
   package uses), so a story can't break silently. Proof: the test, red when the extension isn't composed.
3. **The docs**: the Extensions docs page (or the overview) lists every entry; `docs.test.ts` passes.

**How**: reuse the PAE story's helpers before writing new ones (move a shared helper into
`packages/struct/storybook/src/_stories/support/` if two stories need it); no change to an extension's behaviour (a bug
found is reported, not fixed, unless it blocks its story: then the smallest fix, said); the look in a real browser
(Storybook from your worktree, one tab, closed at your report; the preview server stopped), light and dark.

**Where**: a worktree at `.claude/worktrees/ext-stories`. Touches `packages/struct/storybook`, stand-in fixtures beside
it. Not: the extensions' sources (but a blocking bug, said), `vitest.config.ts`, the engine. This lane commits its own
manifest changes (a storybook dependency on an extension package) in one commit of their own, listed. Headers per
`AGENTS.md`. Never `git stash`, never `git reset`, never a shell `&`. Write only in your worktree and your own temporary
space. Never touch the network.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`, the storybook's typecheck, the
storybook built; tests with `--maxWorkers=3 --exclude '**/*particle*/**' --exclude '**/*particle*'` (the machine is
memory-constrained); `VITEST_MAX_WORKERS=3 node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer`
once at the end.

**Commit as you go** (`slice-8(ext-stories): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 500 words): commits; each extension → its story and what it shows (and what it couldn't, why);
bugs found in extensions; each check's exit code; any rule broken.
