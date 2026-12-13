# Lane FIXES: `fixes.md`'s open items after GATE 2

**Model**: fast (two small items with their tests). **Base**: `ui/scaffold` at the orchestrator's head (`git reset
--hard ui/scaffold` first; `git log --oneline -1` shows REMOVABLE's merge or later; stop otherwise). Branch
`ui/fixes`. Nothing beside you.

**Why**: GATE 2's answers (the authors, 2026-12-05: "Yes, as recommended").

**Read first**: `execution/slice-1/fixes.md` (Open: the first two items; the other two are carried, not yours);
`.scaffolds/ui/design/shell.md` D2 (✕ and fold: the header's end, Put back); `packages/ui/src/shell/_spec/README.md`
§3.1, §3.2, §7.

**Items**, a commit at each; each changed or new test shown failing on the parent:

1. **One header end**: remove `ShellOptions.headerEnd`; the header ends ⋯, ✕ (when the view is removable), then the
   fold button last; a group of one view shows both. The `HeaderEnd` story shows the one order (rename it if it reads
   as a choice). Proof: a test of the order; the option's tests and spec row gone.
2. **Put back's rail button only when needed**: the rail's foot (or the main area's top right without a rail) shows the
   Put back button only while some hidden view has no frame showing whose ⋯ could put it back; the "Put back ›"
   submenu stays in every ⋯. Proof: tests (a hidden view beside a showing frame: no button; every frame gone: the
   button; Put back from it returns the view).
3. **The spec**: §3.1, §3.2, §7 as the items change them. Proof: the diff.

**How**: no app word in `packages/ui`; `shell-model.ts` under 800; headers on modified files (year range 2026,
`@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/fixes` (`.claude/worktrees/ui-fixes`). Touches `packages/ui/src/shell/`, its tests,
stories, `_spec`; Struct\*'s tests if they read `headerEnd`. Hot files never staged: `pnpm-lock.yaml`, every
`package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and
your own temporary space. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count (`npx tsc
-b --force` once if a stale build reports errors in files you did not touch):

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 250 words): commits; each item with its test and how it failed on the parent; each check with its
exit code and test count.
