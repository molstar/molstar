# Lane RENAME: Seq* (next) is Seq*

**Model**: Sonnet (a mechanical rename across the workspace, checked by the tools). **Base**: `struct-viewer` after
REMOVE's merge, at the launch's commit (`git log --oneline -1` shows it, or later; stop otherwise). Branch
`struct/rename`. Runs alone.

**Why**: slice-7's plan; the author: "after removal of packages/sequences ... seq's seqx gets renamed to jsut
@molstar/seq and the header in stroybook drops the (next) for seq*"; "yes, drop the x from each package"; "start RENAME
after REMOVE merges". REMOVE freed the names (the old Seq* held `@molstar/seq-core`, `-viewer`, `-storybook`).

**Read first**: `plan.md` (this folder); `AGENTS.md`; `packages/seq/AGENTS.md`; `scripts/workspace/inventory.json`;
`storybook/packages.ts` and `storybook/.storybook/preview.ts`; `packages/seq/*/package.json`.

**Items**, a commit each:

1. **The names**: `@molstar/seqx-core`, `-viewer`, `-ext-rondo`, `-examples`, `-storybook` → `@molstar/seq-core`,
   `-viewer`, `-ext-rondo`, `-examples`, `-storybook` (each keeps its own, the x dropped); every `package.json` (name,
   dependencies), import, export map, the inventory, references, Biome's blocks, `vitest.config.ts` (the Seq* projects,
   their names and filters), scripts and CI that name them; the lockfile regenerated offline.
2. **Storybook**: the `Seq* (next)` group → `Seq*` (`storybook/packages.ts`, `preview.ts`'s sort, the docs pages'
   titles and every story title under it, story ids in tests (`docs.test.ts`, the hover contract, the card digests if
   ids are part of them: re-pin with the file's own command and say so), links in pages and specs).
3. **Words**: "Seq* (next)" and "seqx" in `AGENTS.md`, `packages/seq/` AGENTS, specs, TODO, README, docs site pages and
   `.v6/` designs and plans → "Seq*" and `seq`; a changelog entry in `.v6/changelogs/` and a line in
   `.v6/plans/breaking-v6-changes.md` (the package names).

**How**: `rg -i 'seqx|Seq\* \(next\)'` over the repository (outside `node_modules`, `lib`, `build`, `.claude`,
`.scaffolds`) before and after: zero left. Storybook built (the repo's build command) with no missing story; the Seq*
docs pages opened in Storybook (one tab, closed after; the preview server `storybook`, stopped after).

**Where**: a worktree at `.claude/worktrees/rename` (made by the orchestrator). This lane commits its manifests,
references, lockfile, configs and `.v6/` changes itself, in commits of their own, listed in its report. Not:
`.scaffolds/`, behaviour. Headers per `AGENTS.md`. Never `git stash`, never a shell `&`. Write only in your worktree and
your own temporary space. Never touch the network.

**Checks**: `pnpm install --offline`; `npx tsc -b`; `pnpm check:workspace`; `pnpm lint`; `pnpm format:check`; the
quick and medium lanes (`--exclude '**/*particle*/**' --exclude '**/*particle*'`); `node
.scaffolds/struct/execution/merge-checks.mjs --base struct-viewer --full`. One wide run at a time.

**Commit as you go** (`slice-7(rename): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green and `rg` finds none, or the same check failed twice after a fix, or a step is refused by the
permission system (report it; don't work around it).

**Report** (under 400 words): commits; the counts renamed (packages, files, imports); pins re-recorded and why; `rg`'s
before and after; each check with its exit code; the changelog and breaking entries' text; any rule broken.
