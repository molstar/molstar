# Lane BAR: the selection bar, find in the command menu, the breadcrumb

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/bar`. Beside you: MENUS (`ui/menus`: `context-menu/`, `RowMore`) and LISTS (`ui/lists`: `tree/`, `virtual-list/`, `select/`); you never
edit their files. You own `packages/ui/src/status/`, `components/command-menu/` (find only), a new
`components/breadcrumb/`, and the selection mock folder (deleted at your end).

**Why**: a selection's count and actions lived in each app's own bar; the command menu found commands, not things; a
path had no shared breadcrumb (menus and selection, M3, M4, M5).

**Read first**: `.scaffolds/ui/design/menus-and-selection.md` M3, M4, M5 (the breadcrumb), Defaults, Configuration;
`.scaffolds/ui/design/shell.md` D6 (a slot's line yields by cutting); `status/_spec/README.md` § 2;
`commands/_spec/README.md` § 5 (5.1 the filter's debounce); `selection/_spec/README.md`. Code: `status/status-line.tsx`
(`StatusChip`), `components/command-menu/` (`command-menu.tsx`, `list.tsx`, `rows.tsx`), `stage/` (the `row` slot),
`selection/pick-path.ts`. The mock, as a reference only: `packages/ui/src/_stories/design/mocks/selection/bar.ts`,
`find.ts`, `breadcrumb.ts`, `_test/find.test.ts`.

**Items**, a commit at each; each new test shown failing on its parent:

1. **`SelectionBar`** (`status/selection-bar.tsx`) for the stage's `row` slot: the app's label and count (`labels.count(n)`
   by `Intl.PluralRules`, "3 items" by default), a press runs `focus`, ✕ `clear`; Narrow to per kind with its count
   (`kinds?`, `narrow(id)`); the app's first actions (command rows with reasons) and ⋯ for the selection's menu (an
   `onMore` the app wires to MENUS' routes: no import of them); one line, cut by yielding; hidden with nothing
   selected. Proof: jsdom tests.
2. **Find sources** (`FindSource { id; title; prefix?; search(query, signal) }`, registered with the command menu): a find
   mode by its prefix or a command; the query in its own box above the list with its hint or parse error under it;
   answers under one caption per source or group, each with its count and Show all past `FindMostRows` (8); a row
   picks (`pick(answer)`) or opens its menu (`menu?(answer, anchor)`); the search debounced on the frame, the one
   before cancelled through `signal`, "Searching…" in the polite status. Proof: tests with fake timers (debounce,
   cancel, two sources, Show all).
3. **`Breadcrumb`** (`components/breadcrumb/`): a `nav` of the steps, each a button (`go(step)`), the last
   `aria-current`, cut from the middle with an ellipsis menu when it does not fit, the full label on hover; 24 px
   buttons, a chevron between. Proof: tests (a fit measured with a stubbed width).
4. **Stories** for each, light and dark, controls through the real keymap; then **the selection mock deleted** after
   every twin case of `mocks/selection/_test/` has its built equivalent here or in MENUS' or LISTS' tests (list each
   with where; a case that only an unmerged lane's code can hold: keep it in a story of yours on what is merged, or
   report it and leave the mock).
5. **The spec**: status § 2 (the selection bar), commands § 5 (find sources), a breadcrumb `_spec` (or the components
   spec it belongs to). Proof: the diff.

**How**: no app word, kind, level or default in `packages/ui`; labels through the existing label objects; a look
correction takes the narrowest token; every `msui-*` class you name defined (the class test, styles §9); headers on new
and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/bar` (`.claude/worktrees/ui-bar`). Touches `status/`, `components/command-menu/`, `components/breadcrumb/`, the selection mock, tests, stories and specs. Hot files never staged:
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

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui status:
…`, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; the API added
and anything beyond the design; each check with its exit code and test count; every size and perf row against its
bound; export entries needed; the changelog text.
