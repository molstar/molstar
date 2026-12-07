# Lane MOVE-TO: the places in words, the view menu's layout rows, the docking mock deleted

**Model**: fast (a closed list on built parts: the targets, the preview, the resets). **Base**: `ui/scaffold` at the
orchestrator's head (`git reset --hard ui/scaffold` first; `git log --oneline -1` shows DRAG's merge or later; stop
otherwise). Branch `ui/move-to`. Nothing beside you.

**Why**: slice-1, the last lane before GATE 2. A drag with no keyboard way is a gesture a keyboard user never has; a
list says every place in words for the pointer and the keys alike (docking L5; the authors at gate 0b, of the move
mode it replaces: "i don't know how it works"). The resets are built in the model (RESETS); their rows are here. With
this lane every story of the docking mock plays on the built shell, so the mock goes.

**Read first**: `.scaffolds/ui/design/docking.md` L5 (all), L1 (whose moves, `locked`), Defaults; `.scaffolds/ui/design/
shell.md` D2 (the header's order and ⋯'s rows), D11 (the rows' words, greyed with reasons); `execution/slice-1/gate-1.md`;
`packages/ui/src/shell/_spec/README.md` §2, §3.1, §3.2, §3.9, §3.10 (the drag: targets, preview), §4, §6, §7. Built
parts: `dock-targets.ts` (`dockTargets`, zones, labels), `dock-overlay.ts` (the preview), `layout-store.ts`
(`resetLayout`, `resetLocation`, `atHome`, `applyLayout`, `layouts`), `view-menu.ts`. The mock, as the behaviour to
match and the cases to port: `packages/ui/src/_stories/design/mocks/docking/` (`docking.ts`: `moveToItems`,
`#previewZone`, `layoutItems`; `_test/docking.test.tsx`).

**Items**, a commit at each; each new test shown failing on the parent:

1. **Move to ›** (docking L5): in a view's menu (⋯, a tab's and a rail button's right-click, Shift+F10 on them, a lone
   view's header right-click) and `view.move` (a command, a ref argument): every place a drag offers the view, from
   `dockTargets` with the boxes read when the menu opens, named as the drag names them: the shell's edges, the rail,
   each group (Join Notes; Beside Notes › its four splits; Out of its group › for one of several), Beside the content ›
   its four sides, Window. The row the pointer or the keys rest on shows the drag's preview and label (the menu's
   active-row hook; add one to the package's menu if it has none, with its spec line); a click or Enter moves it with
   `{ by: 'person' }`, one undo step; Escape closes with nothing moved and no preview left. A place a lock forbids is
   greyed with its reason; one that changes nothing is not listed. Only for a view `mayMove` allows; none while
   `locked`. Proof: tests (the rows in words; a row previewed then moved and undone; the submenus and Escape; a lock's
   reason; a fixed view and `locked` show no Move to).
2. **The layout rows** (shell D2, D11): ⋯'s order Fold, Move to ›, Float, Dock right (the short ways, kept), Remove
   from layout, Reset location (greyed with `atHome`'s reason when at its place), Layouts › (the app's named layouts,
   shown with two or more), Reset layout, then FOLDS' Put back ›; the same layout rows in a tab's and a rail button's
   menu. Gated by `mayMove` and `locked` as LAYOUT gated the rest. Proof: tests (the order; each row runs its
   operation as the person's; Reset location greyed at home; Layouts › hidden with one layout).
3. **The labels in the spec**: the shell spec's label list (§6) carries every label LAYOUT, RESETS, FOLDS, DRAG and this
   lane added. Proof: a test or a check that every key of `DefaultShellLabels` appears in §6 (add the test to the shell's
   spec tests if there is such a file, else to `shell-model.test.ts`).
4. **The mock's cases ported, then the mock deleted**: list every case of `mocks/docking/_test/docking.test.tsx` and,
   for each, the built test that covers it (DRAG ported the drag's and the zones'; FOLDS and RESETS covered theirs);
   write the missing ones on the built shell. Then delete `packages/ui/src/_stories/design/mocks/docking/` whole, and
   any story index entry that names it. Proof: the list in your report (case → built test); the folder gone; the
   storybook typecheck green.
5. **The design's mock line**: not yours (the scaffold is the orchestrator's): name in your report the built stories
   that replace each mock story (`DragTab`, `DragGroup`, `Region`, `StandsAlone`, `Chosen`, `Close`, `MoveTo`,
   `LockedAndUndo`, `ResetAndLayouts`, `Touch`), adding a built story for any with none (`MoveTo` and `ResetAndLayouts`
   at least) under the shell's `_stories/`.
6. **The spec**: §4 (Move to, its keys), §3.9 (`view.move`), §6, and the menu's active-row hook in its own spec.
   Proof: the diff.

**How**:
- **one source of places**: Move to's rows come from `dockTargets` only; never a second list of places.
- **no app word** in `packages/ui`; labels through `ShellLabels`.
- **`shell-model.ts` at ~790**: Move to's code in `move-to.ts`, the model unchanged or one delegation.
- **headers** on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/move-to` (`.claude/worktrees/ui-move-to`). Touches `packages/ui/src/shell/`
(`move-to.ts`, `view-menu.ts`, `shell-commands.ts`, labels, stories, tests, `_spec`), the package's context-menu
component if it needs the active-row hook (with its spec and test), `packages/ui/src/_stories/design/mocks/docking/`
(deleted). Out of scope: the shell, bands and selection mocks; `.scaffolds/`. Hot files never staged: `pnpm-lock.yaml`,
every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your
worktree and your own temporary space. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
```

and the storybook typecheck the repository uses for stories (`tsconfig.storybook.json`).

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof and how its test failed on the parent; the mock's
cases → built tests; the mock's stories → built stories; each check with its exit code and test count; the API added;
the changelog text.
