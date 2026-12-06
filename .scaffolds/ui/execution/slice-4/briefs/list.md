# Lane LIST: a grouped list

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/list`. Beside you: ROWS (`ui/rows`: tooltip, rows, toolbar, button, meter, `StepCard`) and LEGEND (`ui/legend`: `components/legend/`);
you never edit their files.

**Why**: slice-4's plan (`.scaffolds/ui/execution/slice-4/plan.md`), Gate 0 agreed by the authors 2026-12-06 ("Yes, as
recommended").

**Read first**: `.scaffolds/ui/design/components.md` C4 (Decision, Defaults, Configuration, Consequences' edge cases, Performance)
and `.scaffolds/ui/design/menus-and-selection.md` M2 (the selection grammar); `components/tree/` (its folds and keys:
the tree spec § 3), `components/virtual-list/list-window.ts` (`listWindow`), `selection/` (`ListSelection`, its
spec), `components/expandable/` (the fold chevron).

**Items**, each with a test that fails on its parent (a test of what already stands passes on the parent and is your
first commit; say which is which):

1. **`GroupedList`** (a new `components/list/`): groups with a head (a label, a count after a gap, a fold chevron
   as `Expandable`'s), groups open by default and folding as the tree folds; rows that open in place (`detail(row)`:
   a body under the row; one open at a time by default, `openMany`); heads 24 px in the label style, rows 24 px.
2. **The selection grammar** (M2, through `ListSelection` over the app's port): click, Shift, Mod, Mod+A, Escape as
   in every list; members drawn as one block in the selected fill, the ring on one row.
3. **Virtualized** on `listWindow` with heads and rows of two heights; a head sticky while its group scrolls; keys
   as the tree's (↑ ↓ Home End, → opens a head or a row, ← closes). Edge cases: filtered to nothing, its empty line
   once; a focused row folded away or closed gives the focus to its head (dom § 7).
4. **Its quick case and spec**: `components/list/_test/grouped-list.quick.ts` (`test:perf`): a scroll frame 0 B warm,
   counting everything the frame allocates; the list `_spec` (`components/list/_spec/README.md`, § 1 The list); a
   story `List/Grouped` (folding, opening, selecting, a long list, light and dark).

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

The package's exports: a new folder needs its entries (`./components/list/*` is covered by the `./*` wildcard; its
`_test`, `_stories`, `_spec` need `null` entries): name them in the report, the orchestrator adds them.

**Where**: a worktree on `ui/list` (`.claude/worktrees/ui-list`). Touches `packages/ui/src/components/list/` (new) only. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/list-lane/`, never another's. Write only in
your worktree. Never touch the network. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names like "C2", no lane or
slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent (or that
it pins what stands); each check with its exit code and test count; every size and perf row; every composition site of a
changed part and what changes there; export entries needed; the changelog text.
