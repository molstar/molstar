# Lane CHECKS: the fold-back's checks

**Model**: Sonnet (three small checks with tests). **Base**: `struct-viewer` at the launch's commit (`git log --oneline
-1` shows it, or later; stop otherwise). Branch `struct/checks`. Runs alone.

**Why**: slice-6's fold-back, merged (the author: "rest we can use, be concise as always"): B1 (v5's structure kept
where code relies on it: a check), B2 (scoped checks miss packages that pin another's output), B6 (the app's byte
budgets edited by every lane, a conflict at each merge).

**Read first**: `.scaffolds/struct/execution/slice-6/foldback.md` › B1, B2, B6; `packages/struct/AGENTS.md`;
`packages/struct/plugin/src/load/` and v5's hierarchy presets (`packages/plugin/core/src/state/builder/structure/
hierarchy-presets/`); `scripts/workspace/inventory.json` and its checks; `.scaffolds/struct/execution/merge-checks.mjs`;
`apps/struct-viewer/package.json` (`molstar.budgets`) and `scripts/esbuild/app.mjs` (where they are enforced).

**Items**, a commit each:

1. **The v5 tree parity test** (quick lane, small fixtures): load the same file with v5's plugin (its default
   hierarchy and representation presets) and with Struct*'s load (default, model, all-models); compare the state trees'
   transformer chains by kind and order (not params, not representations' count); a difference fails unless it is
   listed in the test with the spec section that records it (each listed one cites `packages/struct/plugin/_spec`).
2. **`pinnedBy` in the inventory**: an optional field on a package's entry naming the packages that pin its output
   (Seq*'s core and viewer → `packages/seq/storybook`); the inventory's check validates the names; `merge-checks.mjs`
   reads it (a touched package adds its `pinnedBy` to the scope) and the special case for Seq*'s stories goes.
3. **The app's byte budgets in a file**: `apps/struct-viewer/budgets.json` (one key per output file, with a comment
   rule in the app's README: a lane raises its entry by what it added, in its own commit), read by
   `scripts/esbuild/app.mjs` instead of `package.json`'s `molstar.budgets` (kept working for the other apps if they use
   it: check). The numbers moved as they are.

**Where**: a worktree at `.claude/worktrees/checks` (made by the orchestrator). Touches a test in
`packages/struct/plugin/src/load/_test`, `scripts/workspace/` (the inventory and its check), `scripts/esbuild/app.mjs`,
`apps/struct-viewer`. This lane commits its config and manifest changes itself (its own commit, listed in the report)
and may edit `.scaffolds/struct/execution/merge-checks.mjs` (item 2). Headers per `AGENTS.md`. Never `git stash`,
never a shell `&`.

**Checks**: `npx tsc -b`, `pnpm check:workspace`, `pnpm lint`, `pnpm format:check`, `node
.scaffolds/struct/execution/merge-checks.mjs --base struct-viewer`; the app built (`pnpm build` for the app) to prove the
budgets are read. Every test run with `--exclude '**/*particle*/**' --exclude '**/*particle*'`.

**Commit as you go** (`slice-7(checks): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or the parity test finds a difference not recorded in a spec (report it: the author
decides), or a step is refused by the permission system.

**Report** (under 400 words): commits; the parity test's findings (each difference, recorded or not); the three
checks' proof (a deliberate break each caught, then reverted); each check's exit code; any rule broken.
