# Lane FIXES-STRUCT: the selection's menu on a selected thing; nine rows

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-struct`. Beside you: FIXES-UI
(`ui/fixes-ui`: `packages/ui/`); you never edit `packages/ui`.

**Why**: the authors, with GATE 2's answer: "when i select something (e.g. range) and right click and then choose
color, it will only color the single residue. same problem with "show as"." The design says a menu on a thing in the
selection is the selection's, so an action acts on the set (menus and selection, M1, "The selection's menu"). GATE 2
question 4: the atom menu keeps the design's nine rows (More… for an extension's rows).

**Read first**: `.scaffolds/ui/design/menus-and-selection.md` M1; `packages/ui/src/components/context-menu/_spec`
§ 3 (`inSelection`, `selectionKind`); `packages/struct/viewer/_spec/README.md` (Selection, the canvas's menus); code:
`viewer/src/views/selection/selection-bar-view.tsx` (`stageMenus`: no `inSelection`, `mostRows` unbounded),
`selection-bar.ts` (`atomMenu`, `menu`), `canvas-menu.ts`, `viewer/src/_test/stage-menus.test.tsx` (its "on a selected
atom it is still the atom menu" pins the old behaviour the authors now changed).

**Items**, each with a test that fails on its parent:

1. **A right-click on a thing in the selection opens the selection's menu**: `inSelection(target)` true when the
   picked atom lies in the current selection (a range, residues, chains: whatever the selection holds); its rows act on
   the selection (Color…, Show as…, Focus, Hide and the rest of the selection's menu, with `target: 'selection'`), its
   title names the selection in the bar's words ("3 residues"). A right-click on a thing outside the selection keeps
   the atom menu as now. Struct\*'s before-test "on a selected atom it is still the atom menu" is replaced, citing the
   authors' report (the only before-test that changes). Proof: a test that selects a range, right-clicks a residue in
   it, picks Color… and checks the command ran on the selection, not the residue (and the same for Show as…); one
   outside the range still the atom's.
2. **Nine rows**: `mostRows` back to the default (nine; the rest under More…). Proof: the before-tests green (the menu
   has nine rows today) and a test with an extension's tenth row under More….
3. **The spec**: the viewer's Selection and canvas-menu sections. Proof: the diff.

**How**: no change to `packages/ui`; if the shared routes cannot hold item 1, stop and report. Headers on new and
modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/fixes-struct` (`.claude/worktrees/ui-fixes-struct`). Touches `packages/struct/viewer/`. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/fixes-struct-lane/`, never another's. Write only in
your worktree. Never touch the network. Never use `git stash`. Never merge another branch into yours.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every size or perf row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `Struct* viewer: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 350 words): commits; each item with its proof and how its test failed on the parent; each check
with its exit code and test count; every size and perf row; export entries needed; the changelog text.
