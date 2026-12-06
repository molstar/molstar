# Lane MENUS: one context menu by the kind of the thing

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/menus`. Beside you: LISTS (`ui/lists`: `tree/`, `virtual-list/`, `select/`) and BAR (`ui/bar`: `status/`, `command-menu/`, `breadcrumb/`); you never
edit their files. You own `packages/ui/src/components/context-menu/` and `RowMore` in
`shell/view-frame.tsx` (that function only). `context-menu.tsx` is at 708 lines: the kinds and the routes go in
modules of their own.

**Why**: each surface opened its own menu, so the same thing got two menus on two surfaces (menus and selection, M1).

**Read first**: `.scaffolds/ui/design/menus-and-selection.md` M1 (all), M5 (the path the title row reads), Defaults,
Configuration, Consequences (edge cases: a menu closing after another opened), Tensions (Alt+↑ ↓ in the capture phase);
`packages/ui/src/components/context-menu/_spec/README.md` (all); `commands/_spec/README.md` § 7 (`commandItem`);
`styles/_spec/README.md` § 10 (what a row may do to the UI). Code: `context-menu.tsx` (`openContextMenu`,
`installMenuPress`, aim, submenus), `shell/view-frame.tsx` (`RowMore`), `selection/pick-path.ts` (merged),
`commands/keys.ts`. The mock, as a reference only (never import it): `packages/ui/src/_stories/design/mocks/selection/
menus.ts`, `kinds.ts`, `_test/selection.test.ts` (its menu cases).

**Items**, a commit at each; each new test shown failing on its parent:

1. **`ContextMenus`** (`components/context-menu/routes.ts`, DOM-free model): `kindOf(target)`, routes per kind (`rows`,
   `more?`, `title?`, `steps?`), contributors adding rows to a kind by name (`after?: rowId`, merged in registration
   order), `MenuMostRows` (9) and More… (a submenu, a hairline above), `inSelection(target)` and `selectionKind`.
   Proof: tests of the merge and the cut.
2. **`installMenuRoutes(el, menus, find, { hold })`**, one delegated listener a container: `contextmenu` at the
   pointer, the menu key and Shift+F10 under the anchor, a held press (`holdMs` 500 within `DragSlopPx`) on touch and,
   with `hold`, on a mouse, its ending click swallowed; a right-drag past the slop opens nothing; a menu closing after
   another opened leaves the other (a token). Proof: jsdom tests with fake timers.
3. **The title row**: the app's words, and with `steps` the widen and narrow buttons (named with the level and key);
   Alt+↑ ↓ re-open the menu one step up or down at the same point, taken in the capture phase only when there is a
   path; a menu from the pointer rings no row, from the keyboard its first. Proof: tests.
4. **`RowMore`** opens the same menu under itself (the kind's route). Proof: a test.
5. **Submenus on the side with room** (slice-1's carried item): a submenu opens to the right unless it would leave the
   window, then to the left, never over its parent row's menu. Proof: a test at a narrow window.
6. **Stories** under `components/context-menu/_stories/`: one menu on a row, a legend entry and a stand-in canvas;
   nine rows and More…; widen and narrow; the selection's menu; hold on touch; their controls through the real keymap.
   The mock's menu twins each have a built equivalent (list them); the selection mock stays (BAR deletes it).
7. **The spec**: context-menu § 3 (menus by kind, the routes, the title row's steps), § 2 (submenus' side). Proof: the
   diff.

**How**: no app word, kind, level or default in `packages/ui`; labels through the existing label objects; a look
correction takes the narrowest token; every `msui-*` class you name defined (the class test, styles §9); headers on new
and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/menus` (`.claude/worktrees/ui-menus`). Touches `packages/ui/src/components/context-menu/`, `RowMore`, their tests, stories and `_spec`. Hot files never staged:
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

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui context-menu:
…`, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; the API added
and anything beyond the design; each check with its exit code and test count; every size and perf row against its
bound; export entries needed; the changelog text.
