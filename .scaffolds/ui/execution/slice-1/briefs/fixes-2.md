# Lane FIXES-2: the novice pass's items, each reproduced first

**Model**: fast (seven small items with their tests). **Base**: `ui/scaffold` at the orchestrator's head (`git reset
--hard ui/scaffold` first; `git log --oneline -1` shows this brief's commit or later; stop otherwise). Branch
`ui/fixes-2`. Nothing beside you.

**Why**: slice-1's novice pass (a fresh agent who read no design) found these while using the built shell.

**Read first**: `execution/slice-1/fixes.md` (Open: the seven items without a "Carried" or "Followup" note: undo's key in
the stories, the edge labels, a greyed place with no reason, the rail's hide icon, nothing says a view was removed,
"stands alone", a locked layout's menus); `.scaffolds/ui/design/docking.md` L1 (locks), L3 (labels), L5 (Move to);
`packages/ui/src/shell/_spec/README.md` §3.2, §3.9, §3.10, §4, §6.

**Items**, a commit at each:

1. **Reproduce** each of the seven before fixing it: in a test where you can, else in Storybook in your own browser
   tab (port 6051), and say how. An item you cannot reproduce: say so with what you tried, and leave it.
2. **Fix** each reproduced item as its line in `fixes.md` says ("Done when"), each with a test that fails before its
   fix. The undo key: also check the macOS event shape (`key: 'Ω'`, `code: 'KeyZ'`, `metaKey`, `altKey`) through the
   real keymap, and wire the shell's commands and keymap in every Shell/Docking and Shell/Shell story that lacks them.
3. **The spec**: §3.2 (the rail's hide icon), §3.10 and §6 (labels, reasons), §4 (the lock's row), as the fixes change
   them. Proof: the diff.

**How**: no app word in `packages/ui`; `shell-model.ts` under 800 (at ~799: put code elsewhere); headers on modified
files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`). Stop every server you start and close your
tab.

**Where**: a worktree on `ui/fixes-2` (`.claude/worktrees/ui-fixes-2`). Touches `packages/ui/src/shell/`, its tests,
stories, `_spec`; the icon folder if an icon is missing. Hot files never staged: `pnpm-lock.yaml`, every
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

**Commit as you go**: each fix committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 350 words): each item: reproduced how (or not), its fix, its test and how it failed before; the
commits; each check with its exit code and test count.
