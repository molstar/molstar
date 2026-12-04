# Lane REMOVE: Prism, the AI harness and the old Seq* removed

**Model**: strong (a repository-wide removal: what may go, what must be ported first, what still points at it).
**Base**: `struct-viewer` at the launch's commit (`git log --oneline -1` shows it, or later; stop otherwise). Branch
`struct/remove`. Runs alone.

**Why**: slice-7's plan (`plan.md` › Lanes, What was checked); the author: "slice 7 will be removing packages/{ai,
sequences, prism} (plus the prism-related extensions)"; "and remove prism in the slice 7" (the deploy); Gate 0: the two
examples "Port to struct viewer"; `.v6`'s Prism and AI docs "delete them".

**Read first**: `plan.md` (this folder); `AGENTS.md` (the table, the rules: packages own their dependencies, the
inventory, `check:workspace`, the breaking-changes file); `scripts/workspace/inventory.json`; `storybook/packages.ts`;
`scripts/deploy.js`; `.github/workflows/`; `vitest.config.ts`; `biome.json`; `packages/struct/AGENTS.md`;
`examples/bond-providers` and `examples/mvs-stories` (what each shows on Prism today).

**Items**, a commit each (a big deletion may be several; keep each building):

1. **Port the two examples** to the struct viewer (`@molstar/struct-viewer`, its host or the app's composition), each
   showing what it shows today; their Prism dependencies gone; built and looked at (item 6's look).
2. **The extensions' Prism parts**: every `prism-*` file, export, test and story in the nine extensions (anvil,
   assembly-symmetry, command-language, geo-export, kinemage, model-archive, model-export, video-export, zenodo), their
   `@molstar/prism-*` dependencies; their Struct* parts untouched and green.
3. **Delete** `packages/prism/*`, `apps/prism-viewer`, `examples/minimal-prism-viewer`, `packages/ai`,
   `packages/sequences` (the old Seq*: only Prism uses it, checked at the plan; check again).
4. **Everything that named them**: the inventory, the root `tsconfig.json` references, `storybook/packages.ts` (and
   `preview.ts`'s sort), `scripts/deploy.js` (`prism/`) and anything the deploy copies for it, CI workflows,
   `vitest.config.ts` (projects, filters and isolation entries only Prism or the old Seq* used; keep the
   `packages/prism/**` exclude harmless or remove it and say so), Biome's blocks, the lockfile, `mise.toml`/package
   scripts, `AGENTS.md`'s table and rules (the Prism and AI rows, links), the docs site (`apps/docs`: Prism's pages and
   links), `README`s.
5. **`.v6/`**: a design or plan wholly about Prism or the AI harness is deleted ("delete them"); one that only mentions
   them has the mention removed or rewritten to the struct viewer where it still holds; `migration-map.json` and
   `migration-symbols.json` entries pointing into removed packages dropped. A breaking entry in
   `.v6/plans/breaking-v6-changes.md` (the packages and apps gone, what replaces them) and a changelog entry file in
   `.v6/changelogs/` (this lane may stage `.v6/` and the configs it names: the removal is their change).
6. **The look**: `pnpm build` and `pnpm deploy:local` (the deploy folder without `prism/`, with `struct/`); the two
   ported examples opened in the browser pane (one tab, closed after) and what each showed; Storybook builds
   (`pnpm -C storybook build` or the repo's command) with no missing story.

**How**: `rg` the whole repository (outside `node_modules`, `lib`, `build`, `.claude`, `.scaffolds`) for every removed
package name, path and import before and after; zero left outside history files (`CHANGELOG.md`'s released sections,
`.scaffolds/`). Never touch the network except the app's own loads in the look.

**Where**: a worktree at `.claude/worktrees/remove` (made by the orchestrator). This lane commits its manifests,
references, lockfile, configs and `.v6/` changes itself, in commits of their own, listed in the report (the fold-back's
rule). Not: `.scaffolds/` (agent context: the orchestrator updates it), behaviour of the struct packages. Headers per
`AGENTS.md`. Never `git stash`, never a shell `&`. Write only in your worktree and your own temporary space.

**Checks**: the whole quick lane and the medium lane (`pnpm test:unit`, `pnpm test:medium`, the excludes no longer
needed for Prism but the particle ones kept: `--exclude '**/*particle*/**' --exclude '**/*particle*'`), `pnpm
check:workspace`, `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm build`, `node
.scaffolds/struct/execution/merge-checks.mjs --base struct-viewer --full`. One wide run at a time.

**Commit as you go** (`slice-7(remove): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or a removed package turns out to be used by something not Prism (report it, don't port it
unasked), or the same check failed twice after a fix, or a step is refused by the permission system (report it; don't
work around it).

**Report** (under 700 words): commits; what was deleted (counts: packages, files, lines) and what was edited; the two
examples' port and their look; anything found still using a removed package and what you did; `.v6/` files deleted and
edited; the deploy's folder listing; each check with its exit code and count, the quick lane's time; the changelog and
breaking entries' text; any rule broken; what to look at.
