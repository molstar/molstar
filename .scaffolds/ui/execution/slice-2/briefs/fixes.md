# Lane FIXES: GATE 2's two open items

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes`. Alone.

**Why**: GATE 2 left two items (`.scaffolds/ui/execution/slice-2/fixes.md`, Open): a press that silently does
nothing, and a crowded shell that takes the content below its least.

**Read first**: the two Open items in `fixes.md`; `.scaffolds/ui/design/shell.md` D4 (the toolbar item), Defaults
(Crowded); `packages/ui/src/shell/_spec/README.md` §2.1 (Placements, the items), §3.3 (`MinMainSize`, the crowded
rule, sizes); the code: `placement-items.ts`, `placements.ts` (`lastOf`, `refusal`, `firstSide`), `region-sizes.ts`,
`region-sizing.ts`, `layout-normalize.ts`, `folds.ts`; the stories Shell/Placements and Shell/Docking › Crowded.

**Items**, a commit at each; each new test shown failing on its parent:

1. **A view's toolbar item never presses into nothing**: a press on a view that is off takes its last placement when it
   is allowed now, else its first placement it allows (beside at its allowed sides, then over, then replace); when
   every placement is refused, the press does nothing and the item says the reason (its tip, greyed as `view.place`
   greys a row). Proof: tests with the story's Properties (refuses beside: the press lays it over), a view refusing all.
2. **The crowded rule folds a column**: when the open columns' least sizes leave the content under `MinMainSize`, the
   column opened last folds (as the person's fold would, its edge or rail button showing, one undo step if the person's
   act caused it; a resize causes none), and unfolds by hand only; never a column the app rests or locks against folding
   (then the next). Proof: headless tests at 800 px with three side columns (`beside` and `over`), a resize back to 1440
   not unfolding it; the Crowded story at 800 played in a browser if you can, else jsdom boxes.
3. **The spec**: §2.1 (the item's press), §3.3 (the crowded rule).

**How**: no app word in `packages/ui`; every module under 800 lines (`shell-model.ts` delegation only); headers on new
and modified files (year range to 2026, `@author David Sehnal <david.sehnal@gmail.com>`). Struct\*'s tests green.

**Where**: a worktree on `ui/fixes` (`.claude/worktrees/ui-fixes`). Touches `packages/ui/src/shell/`. Hot files never
staged: `pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`.
Write only in your worktree and your own temporary space. Never touch the network. Never use `git stash`. Never merge.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
node scripts/workspace/check.mjs
```

**Commit as you go**: messages `@molstar/ui shell: …`, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 300 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; the changelog text.
