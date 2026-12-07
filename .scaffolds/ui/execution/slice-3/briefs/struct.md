# Lane STRUCT: Struct\*'s viewer on the shared menus, selection, keys and selection bar

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/struct`. Beside you: CARRIED
(`ui/carried`: `packages/ui/src/shell/` and `stage/`); you never edit `packages/ui`. If a shared part cannot hold what
Struct\* needs, stop and report it (the orchestrator decides); never add to `packages/ui` here.

**Why**: Struct\*'s viewer keeps its own copies of what `@molstar/ui` now gives (menus and selection, Consequences;
keys, Consequences). The authors' rule: an app moved onto a shared part keeps its behaviour, recorded before the move
(Gate 0 questions 2, 3, 6: "Yes, as recommended").

**Read first**: `.scaffolds/ui/design/menus-and-selection.md` (M1, M2, M3, Consequences' Struct\* line, Rejected
alternatives: ranges on a canvas), `.scaffolds/ui/design/keys.md` (K2, K3, Consequences' Struct\* line);
`packages/struct/viewer/_spec/README.md` (Command menu, Escape's one order; Selection; Stage; Scene; Help); the shared
parts' specs: `packages/ui/src/components/context-menu/_spec/README.md` § 3, `selection/_spec/README.md`,
`status/_spec/README.md` § 2, `commands/_spec/README.md` § 6.1, 6.5, `shell/_spec/README.md` § 4. Code:
`viewer/src/viewer.tsx` (`onKey`, `onPageKey`, its `fieldKeepsChord`), `viewer/src/stage.tsx` (`chordOfId`),
`viewer/src/views/selection/canvas-menu.ts`, `selection-bar-view.tsx`, `viewer/src/views/help/`,
`plugin/src/features/keys/keymap.ts` (`chordOfId`), the views calling `openContextMenu` (`grep -rln openContextMenu
packages/struct/viewer/src`).

**Items**, a commit at each:

1. **The before-tests first** (one commit, test files only, every test passing on this brief's base): the canvas's and
   an atom's menu (rows, their order, words, greyed rows and reasons, where it opens: pointer, menu key, Shift+F10);
   Escape's order in the viewer (a text field's, an open menu's, the tool's drag, the tool, the command menu, then the
   shell's rungs) with the focus inside and on the page; what Shift and Mod do in each Struct\* list that picks many
   today and on the canvas; the selection bar's words, count, actions and ⋯; Help's rows for the keys whose ids
   `chordOfId` reads. Proof: the tests, green on the base; list them.
2. **Menus by kind**: the atom and canvas menus become routes of two kinds on `ContextMenus` with
   `installMenuRoutes` on the canvas; a view whose rows open the same thing's menu uses the kind's route (a row's ⋯ the
   same menu); other menus stay as they are. Proof: item 1's menu tests unchanged and green.
3. **Picks through `ListSelection`**: a Struct\* list that picks many today takes the grammar (its port the plugin's
   selection); the canvas keeps its own binding (Shift adds, Mod toggles: the app's). Proof: item 1's pick tests
   unchanged.
4. **Escape a ladder**: the viewer's Escape order becomes `escapeLadder` with its rungs in today's order, the shell's
   rungs placed where they act now; nothing it did before changes. Proof: item 1's Escape tests unchanged.
5. **The chord copies gone**: the viewer's `chordOfId` and the plugin's (`features/keys/keymap.ts`) replaced by
   `parseChord`, the viewer's `fieldKeepsChord` by the exported one. The exported one keeps a `<select>` out (as
   Struct\*'s did); any other difference is reported and asked, never absorbed. Proof: item 1's Help and key tests
   unchanged; a grep showing no copy.
6. **The selection bar on `SelectionBar`**: its words, count and actions as today; Narrow to only where it has kinds
   now; its ⋯ the selection's menu (item 2's route). A look difference is reported for GATE 2, never decided here.
   Proof: item 1's bar tests unchanged.
7. **`msui-list` removed** from the viewer, its storybook and the zenodo extension (48 places; defined nowhere, read by
   nothing), and the viewer gets its own class test: every `msui-*` class it names is defined by `@molstar/ui`'s
   stylesheets or its own (as `packages/ui/src/styles/_test/classes.test.ts`, reading the compiled CSS). Proof: the
   test, failing before the removal.
8. **The spec**: the viewer's sections that name these parts (Command menu's Escape order, Selection, Help), citing
   the shared specs. Proof: the diff.

**How**: the look unchanged except where a design says; Struct\*'s look tests green, a diff explained by a design or
asked; headers on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/struct` (`.claude/worktrees/ui-struct`). Touches `packages/struct/` (viewer, plugin, storybook) and `packages/extensions/zenodo/` (the class only). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/
inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Use your own temporary folder under the scratchpad
(`scratchpad/struct-lane/`), never another lane's. Write only in your worktree. Never touch the network. Never use `git
stash`. Never merge another branch into yours.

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

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `Struct* viewer: …`, ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof and how its test failed on the parent; each check
with its exit code and test count; every size and perf row with its number; export entries needed; the changelog text.
