# Lane CARRIED: slice-1's carried items, the shell mock retired

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head, with BANDS merged (`git reset --hard ui/scaffold`
first; `git log --oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/carried`. Beside you:
STRUCT (`ui/struct`: `packages/struct/`, `apps/struct-viewer/`); you never edit those, it never edits `packages/ui`.

**Why**: four small things the novice pass and slice-1's GATE 2 found are still open, and the shell mock's stories are
now played by the built parts.

**Read first**: `.scaffolds/ui/execution/slice-2/fixes.md` (Open: the four items for CARRIED); `.scaffolds/ui/design/shell.md`
D11 (named layouts), Defaults (Crowded); `.scaffolds/ui/design/styles.md` (dark colours, 7.1); `packages/ui/src/shell/_spec/README.md`
§2 (Window geometry, Layouts), §3.3 (`MinMainSize`, the crowded rule); the code: `shell-commands.ts` (Layouts),
`windows-view.tsx`, `dock-tree.tsx`, `region-sizes.ts`, `stage/` (`canvas-ink.ts`, the stand-in canvas in the
stories), the drop preview (`dock-overlay.ts`); the mock `packages/ui/src/_stories/design/mocks/shell/` and its twins.

**Items**, a commit at each; each new test shown failing on its parent:

1. **Layouts › marks the current layout**: the layout applied is marked (a radio row checked) until the person edits
   the layout, then none. Proof: a test applying, editing, re-applying.
2. **A window's keyboard move**: a step (arrows a fixed step, Shift a larger one; name both in the spec) and an
   on-screen hint while moving by keys (`ShellLabels`). Proof: tests through the real keymap.
3. **Narrow widths** (800 px): the columns leave the content at least `MinMainSize`; no tab title cut against its ✕
   (the title ellipsed, the ✕ whole); the bottom group not clipped. Proof: jsdom boxes at 800 px; a story at 800.
4. **Dark colours**: the stand-in canvas in the stories follows dark; the drop preview's wash reads on dark chrome
   (styles' tokens). Proof: tests of the tokens used; a story in dark.
5. **The shell mock retired**: every twin case of `mocks/shell/_test/` (docking, folds, homes, placements,
   toolbar-line, slots) has a built equivalent: name each in your report (those already ported by earlier lanes: cite
   the test); port the missing ones; then delete `mocks/shell/` (stories, twins, `canvas.tsx`, `frame.tsx`). The
   selection and keys mocks stay. Proof: the mapping; Storybook's build (`pnpm -C storybook build` if it is quick, else
   the stories' test).
6. **The spec**: shell §2, §3.3, §6 for what changed.

**How**: no app word in `packages/ui`; every module under 800 lines; headers on new and modified files (year range to
2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/carried` (`.claude/worktrees/ui-carried`). Touches `packages/ui/src/` only. Hot files never
staged: `pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`.
Write only in your worktree and your own temporary space. Never touch the network. Never use `git stash`.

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

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 300 words): commits; each item with its proof and how its test failed on the parent; the mock-twin
mapping; each check with its exit code and test count; the changelog text.
