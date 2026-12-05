# Lane RESETS: Reset layout, Reset location, named layouts (the model and the commands)

**Model**: fast (a closed list over the built layout; the menus are MOVE-TO's). **Base**: `ui/scaffold` at the
orchestrator's head (`git reset --hard ui/scaffold` first; `git log --oneline -1` shows `7bc745877` or later; stop
otherwise). Branch `ui/resets`. Beside you: FOLDS (`ui/folds`: the frame's header, the rail, folds, `view-menu.ts`'s
rows) and DRAG (`ui/drag`: `dock-*` modules, the drag's overlay). You never edit `view-menu.ts`, `view-frame.tsx`,
`rail-view.tsx`, `dock-tree.tsx`, `windows-view.tsx` or any `dock-*` file. In `shell-model.ts` you only move code out
and add one-line delegations (FOLDS adds its own there).

**Why**: slice-1, re-planned on the authors' word to run three lanes where they do not overlap. Shell D11 (the authors
at gate 0b: "should we also have "Reset layout" option(s)?"): putting a layout back is three operations, each one undo
step, never a loss. The menu rows for them (⋯'s Reset location, Layouts ›, Reset layout) are MOVE-TO's, after FOLDS.

**Read first**: `.scaffolds/ui/design/shell.md` D11 (all), D7 (late views at their homes); `.scaffolds/ui/design/
docking.md` L1 (whose moves; `locked`), L2 (undo); `execution/slice-1/gate-1.md` (agreed: undo is of values, `{ by:
'person' }`, what `locked` stops); `packages/ui/src/shell/_spec/README.md` §2 (Persistence, undo), §3.9 (the shell's
commands), §6, §7. The docking mock's behaviour, never imported: `packages/ui/src/_stories/design/mocks/docking/
docking.ts` (`resetLayout`, `applyLayout`, `atHome`, `resetLocation`, `layoutItems`) and its twins (`ResetAndLayouts`).

**Items**, a commit at each; each new test shown failing on the parent:

1. **Room in the model**: the model's save, restore and reset logic (`save`, `restore`, `resetLayout` and what they
   call) into `layout-store.ts`, a collaborator the model composes, its public members kept as delegations; no
   behaviour change. `shell-model.ts` at least 25 lines under its count at your base. Proof: `wc -l`; the shell's
   tests unchanged and green.
2. **Named layouts** (D11): `ShellOptions.layouts?: readonly { id: string; label: string; layout: ShellLayout }[]`,
   the first the default; `ShellModel.layouts` (the list, readonly) and `applyLayout(id, options?)`: one undo step
   when the person's, placed as `restore` places (views a layout does not hold at their homes, late views included,
   D7), never clearing the undo. Without `layouts`, the shell's own default is the default. Proof: tests in
   `shell-model.test.ts` (apply; undo puts back the layout before; a late view kept; an unknown id refused).
3. **Reset layout undoable** (D11): `resetLayout(options?)` writes the default layout (the first named one, else the
   shell's), nothing hidden, no window, keeping `docking` and late views at their homes; one undo step when the
   person's (`by: 'person'`), and the status says "Layout reset" (`ShellLabels.layoutReset`) with Undo where the
   shell's status takes an action; never a clear of the undo. Refused while `locked` for the person. Proof: tests
   (reset then undo; locked refuses the person, not the app).
4. **Reset location** (D11): `resetLocation(ref, options?)`: that view back at its place in the default layout,
   shown, the rest kept: into its home group when that group is there, else to its def's `home`; `atHome(ref)` says
   when it is already there (the row greyed later with `ShellLabels.atHome(title)`); one undo step; under `chosen`,
   the person may reset only a view `mayMove` allows. Proof: tests (a moved view back; the rest unchanged; at home
   refused `unchanged`; a fixed view refused for the person).
5. **Commands** (`shell-commands.ts`): `view.reset-location` (with a ref argument, as `view.show` takes one),
   `view.layouts` (with an id; its title the layout's label for the palette's rows, one row a layout), the existing
   `view.reset-layout` undoable; each refused with its reason when locked or when nothing would change; run with no
   origin is the app's (gate 1). Proof: tests (each; the palette rows of `view.layouts`).
6. **The spec**: §2 (Persistence: `layouts`, `applyLayout`, `resetLocation`, `atHome`, reset undoable), §3.9 (the
   commands), §6 (the labels), §7 (`layouts`). Proof: the diff.

**How**:
- **pure where it can be**: the default layout and a view's default place computed by pure functions from the
  options and the defs.
- **no app word** in `packages/ui`; the layouts' labels are the app's.
- **headers** on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/resets` (`.claude/worktrees/ui-resets`). Touches `packages/ui/src/shell/` (`shell-model.ts`
by moves and delegations, `layout-store.ts`, `shell-commands.ts`, `shell-types.ts`, `shell-labels.ts`), the shell's
tests and `_spec`. Out of scope: every menu row (MOVE-TO), the files named above as FOLDS' and DRAG's, the mocks, the
browser. Hot files never staged: `pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count:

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

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; `shell-model.ts`'s line count before and after; the API added; the changelog text.
