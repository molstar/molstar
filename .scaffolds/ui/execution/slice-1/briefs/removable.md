# Lane REMOVABLE: a view the person cannot remove

**Model**: fast (one option through the built close rule). **Base**: `ui/scaffold` at the orchestrator's head (`git
reset --hard ui/scaffold` first; `git log --oneline -1` shows this brief's commit or later; stop otherwise). Branch
`ui/removable`. Nothing beside you.

**Why**: GATE 2, question 3 (the authors, of Struct\*'s rail panel: "it's possible to remove the "home tab" with it ...
i think we need an option to make a tab "non-removable""; they chose: every Struct\* built-in view non-removable).

**Read first**: `.scaffolds/ui/design/docking.md` L1 (whose moves the locks govern), L2 (A view the person cannot
remove; Where a view lives); `.scaffolds/ui/design/shell.md` D2 (✕ and fold); `packages/ui/src/shell/_spec/README.md`
§2 (the close rule), §3.1 (the header), §6, §7; `packages/struct/viewer/src/viewer.tsx` (its view defs; the `card`
parts are the extensions').

**Items**, a commit at each; each new test shown failing on the parent:

1. **The option**: `ShellViewDef.removable?: false` (default removable). For such a view: no ✕ on its header or its
   tab (wherever the shell draws one: docked frames, the rail's group, region panes, windows, compact), no "Remove
   from layout" row in ⋯ or any menu, no Put back row (it is never hidden by the person); `close(ref, { by: 'person'
   })` refused with `ShellLabels.cannotRemove(title)` (a `Refusal`, as moves return), and `view.close`-style commands
   run by the person refused the same way; the app's own `close` still hides it. Its group's fold button stays. A
   window holding only non-removable views: its ✕ folds nothing and hides nothing: it docks the window back home
   instead, or is absent (pick the simpler, say which). Proof: tests in `shell-model.test.ts` (the person refused, the
   app not) and `shell-view.test.tsx` (no ✕, no Remove row; the fold button present; header end in both `headerEnd`
   orders).
2. **Struct\***: every view its viewer registers itself sets `removable: false`; the views from its `card` parts (the
   extensions') stay removable. Proof: a test in Struct\*'s viewer tests (Home and a built-in panel: no ✕; an
   extension's panel: ✕); its suite green.
3. **The spec and a story**: the shell `_spec` §2, §3.1, §6 (`cannotRemove`), §7 (`removable`); a story
   `NonRemovable` under the shell's `_stories/` (a frame of fixed, non-removable views beside a removable one). Proof:
   the diff; the stories typecheck.

**How**: no app word in `packages/ui`; `shell-model.ts` under 800 (the rule in `person-acts.ts`/`move-rules.ts`, where
the other person's rules are); headers on new and modified files (year range 2026, `@author David Sehnal
<david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/removable` (`.claude/worktrees/ui-removable`). Touches `packages/ui/src/shell/`, its
tests, stories, `_spec`; `packages/struct/viewer/src/` and its tests. Hot files never staged: `pnpm-lock.yaml`, every
`package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree
and your own temporary space. Never touch the network. Never use `git stash`.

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

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`
(Struct\*'s `@molstar/struct-viewer: …`), ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 300 words): commits; each item with its test and how it failed on the parent; the window choice in
item 1; each check with its exit code and test count; the changelog text.
