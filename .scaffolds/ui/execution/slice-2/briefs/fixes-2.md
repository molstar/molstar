# Lane FIXES-2: the novice pass's items

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-2`. Alone.

**Why**: the novice pass found five items (`.scaffolds/ui/execution/slice-2/fixes.md`, Open, marked FIXES-2); two are
reproduced, three are to verify first.

**Read first**: those five items; `.scaffolds/ui/design/shell.md` D3, D6, D10; the stage and shell `_spec`s (the line,
the slots, bands, menus); the stories Stage/ToolbarLine, Stage/Slots, Shell/Bands › Edges, Shell/Placements; the
context menu component (`components/context-menu/`).

**Items**, a commit at each; each new test shown failing on its parent (a "to verify" item that does not reproduce: a
test proving it holds, and say so):

1. **The toolbar line story: Escape ends the tool** through the real keymap (B6), as its hint says; the hint and the
   key agree in every story that shows "Esc".
2. **A right band switched to push draws its content** (Shell/Bands › Edges: the colour bar at the right edge set to
   Pushing it shows nothing): find why (its body's size, the fit, a layer under the content) and fix it in the shell,
   not the story, unless the story's view is at fault. A test at each side edge.
3. **A cut chip shows its whole text on hover** (Stage/Slots › Narrow at 360 px; D6, C1): verify, fix if missing.
4. **The narrow line's ⋯ and View menus**: rows that can run read as enabled (their ink, not the disabled one); a
   toggle's check visible. Verify, fix if missing.
5. **A choice menu opens with the focus on its checked row** (the placement item's menu, any menu whose rows are a
   choice): when the menu opens from the keyboard or a press, the checked row has the focus; none checked: the first.

**How**: no app word in `packages/ui`; modules under 800 lines; headers on new and modified files (year range to 2026,
`@author David Sehnal <david.sehnal@gmail.com>`); the specs say what changed.

**Where**: a worktree on `ui/fixes-2` (`.claude/worktrees/ui-fixes-2`). Touches `packages/ui/src/`. Hot files never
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

**Commit as you go**: messages `@molstar/ui <area>: …`, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 300 words): commits; each item with its proof (or "held: test added"); each check with its exit code
and test count; the changelog text.
