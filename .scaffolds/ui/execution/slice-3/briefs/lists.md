# Lane LISTS: the selection drawn in every list

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/lists`. Beside you: MENUS (`ui/menus`: `context-menu/`, `RowMore`) and BAR (`ui/bar`: `status/`, `command-menu/`, `breadcrumb/`); you never
edit their files. You own `packages/ui/src/components/tree/`, `virtual-list/` and `select/`, and the callers of
`Tree`'s `selected` outside the package (Struct\*'s `views/state-tree/state-tree-page.tsx`, `views/scene/scene-view.tsx`,
the kinemage extension's `panel-view.tsx`: those call sites only).

**Why**: a list showed one picked row, its own way; many members drew boxes whose edges doubled where they met
(menus and selection, M2: "the UI for the selection isn't really very nice .. e.g. with how the "borders compose"").

**Read first**: `.scaffolds/ui/design/menus-and-selection.md` M2 (all, the drawing above all), Defaults, Consequences
(performance: a hover written only on change); `packages/ui/src/selection/_spec/README.md` and `list-selection.ts`
(merged: the grammar you call, never re-implement); `components/tree/_spec/README.md`; `styles/_spec/README.md` § 8.5
(the picked row) and § 10 (the list's keys). Code: `tree.tsx`, `virtual-list.tsx`, `select.tsx` (`OptionList` where it
is multi), `shell/view.module.css` (the rows' fills). The mock, as a reference only: `packages/ui/src/_stories/design/
mocks/selection/rows-view.ts`, `grammar.ts`, `_test/selection.test.ts`.

**Items**, a commit at each; each new test shown failing on its parent:

1. **`Tree`'s `selection?: ListSelection<string>`** replacing `selected` (no shim): `aria-multiselectable`,
   `aria-selected` per row, each member lit; pointer and keys through `fromPointer` and `fromKey`; one key is a
   selection of one. The callers above moved in the same commit, their behaviour as today (their tests green).
   Proof: tests (click, Shift, Mod, Mod+A, Escape handing on when empty).
2. **The drawing**: members take the selected fill and nothing else (no box, edge or border); members next to each
   other one block (no gap, no inner line); a row lit from elsewhere (`lit?`) the hover step; the focus ring on one row
   only (inset, `:focus-visible`); Tab rings the last selected row, else the first; after a pointer press the ring
   hides and the cursor stays on the pressed row. Proof: CSS tests on the compiled rules (as `shell/_test/
   view-css.test.ts`) and jsdom tests.
3. **`hovered?: State<K | undefined>`**: written on pointer over (delegated), only when it changes; read back to light
   the row a hover elsewhere names. Proof: a test, and `components/tree/_test/hover.quick.ts` (0 B warm on a pointer
   move over the same row).
4. **`VirtualList`** and a multi **`OptionList`** take a `ListSelection` the same way. Proof: tests.
5. **Stories**: a tree and a list sharing one selection with a stand-in canvas (hover from the canvas lights the row),
   light and dark, controls through the real keymap; the mock's grammar and drawing twins each with a built equivalent
   (list them).
6. **The spec**: tree § 1 (selection, hover), styles § 8.5 (many picked rows) and § 10 (Mod+A, Escape). Proof: the
   diff.

**How**: no app word, kind, level or default in `packages/ui`; labels through the existing label objects; a look
correction takes the narrowest token; every `msui-*` class you name defined (the class test, styles §9); headers on new
and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/lists` (`.claude/worktrees/ui-lists`). Touches `components/tree/`, `virtual-list/`, `select/`, the three callers, tests, stories and specs. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/
inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own temporary space. Never
touch the network. Never use `git stash`. Never merge another branch into yours.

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

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui tree:
…`, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; the API added
and anything beyond the design; each check with its exit code and test count; every size and perf row against its
bound; export entries needed; the changelog text.
