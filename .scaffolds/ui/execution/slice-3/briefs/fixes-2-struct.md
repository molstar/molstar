# Lane FIXES-2-STRUCT: the novice pass's items in Struct\*

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-2-struct`. Beside you: FIXES-2-UI
(`ui/fixes-2-ui`: `packages/ui/` only); you never edit `packages/ui`.

**Why**: the novice pass found these, each reproduced in a browser by the orchestrator (`fixes.md`, Open).

**Read first**: `fixes.md` (Open); Struct\*'s viewer spec (`packages/struct/viewer/_spec/README.md`, Snapshots and
Keys); `packages/struct/AGENTS.md`.

**Items**, each with a test that fails on its parent (in its own fixture: the Snapshots view tests' shared scenario is
a carried followup, don't build on it):

1. **Remove keeps the focus in the snapshots list** (`views/snapshots/`): Remove from a row's ⋯ menu, by keyboard
   (Enter on Remove) and by click, leaves the focus on `body` or on Add, depending on the path. After a remove with the
   focus in the panel or its menu, the focus goes to the row now at the removed one's place, else the previous row,
   else the list (as Dismiss's ✕ gives it); Restore gives it to the restored row. Test: each path, activeElement in
   the listbox.
2. **A new snapshot's name is unused** (`views/snapshots/snapshots-model.ts` or where names are made): two Adds after
   a remove gave "Snapshot 2" twice (keys `snapshot-2`, `snapshot-2-2`). A new name takes the next number no row uses.
3. **A story file exports only stories** (`packages/struct/storybook/src/_stories/viewer/Viewer.stories.tsx`:
   `viewerHostStyle`, a helper, draws as a broken story): move it into a file of its own, its importers updated.

**As it behaves now** (B2): every other behaviour of the snapshots view stays; a difference you find asked of the
authors through the report, never changed.

**How**: headers on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/fixes-2-struct` (`.claude/worktrees/ui-fixes-2-struct`). Touches `packages/struct/`
only. Hot files never staged: `pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/fixes-2-struct-lane/`, never another's.
Write only in your worktree. Never touch the network. Never use `git stash`. Never merge another branch into yours.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `Struct* viewer: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 350 words): commits; each item with its proof and how its test failed on the parent; each check
with its exit code and test count; the changelog text.
