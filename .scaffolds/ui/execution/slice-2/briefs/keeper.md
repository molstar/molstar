# Lane KEEPER: the keeper, kept window places, a view giving way, lazy views, ordered contributions, section counts

**Model**: fast (small parts, each headless first). **Base**: `ui/scaffold` at the orchestrator's head (`git reset
--hard ui/scaffold` first; `git log --oneline -1` shows this brief's commit or later; stop otherwise). Branch
`ui/keeper`. Beside you: MAIN (`ui/main`: the free rectangle, `docking`, the main area's box); you never edit its code.
Where you must touch `shell-model.ts` (at 797 lines), add one delegation line each and nothing else.

**Why**: every app wrote the same debounce around `save`, its own ordering of contributed parts, its own lazy view
(shell D8, D9).

**Read first**: `.scaffolds/ui/design/shell.md` D8, D9 (all), Configuration (`keepLayout` `debounceMs`);
`packages/ui/src/shell/_spec/README.md` §2 (Persistence, Window geometry), §2.1, §3.1, §6; the code: `layout-store.ts`
(`save`, `restore`), `layout-persist.ts`, `windows-view.tsx`, `view-state.ts`, `view-frame.tsx`, the section list
(`grep -rn SectionList packages/ui/src`). `@molstar/core`'s `data/util/` (look for an id-list order first).

**Items**, a commit at each; each new test shown failing on its parent:

1. **The keeper** (`keepLayout(shell, store, { debounceMs })`, `shell/keep.ts`): `store` a port `{ read(): unknown;
   write(value: unknown): void | Promise<void> }`; restores from it once, writes `shell.save()` `debounceMs` (150) after
   the last layout write; `pending`, `flush()`, `dispose()`. Proof: tests with fake timers (one write after a burst; a
   flush; dispose writes nothing after; a bad stored value leaves the default).
2. **A window's place kept**: `ShellLayout.places?: Record<ref, Rect>`, saved with the layout unless the view's
   `remember` is false; `freeCorner(area, size, occupied, { inset, top })` in `layout.ts` or a module beside it (top
   right, top left, bottom left, bottom right); a window with no kept place uses it when the app gives `occupied`.
   Proof: tests (saved and restored; each corner taken in turn; `remember: false`).
3. **A conditional view gives way**: when a group's active view becomes absent (`visible` false), the group shows the
   one it showed before that is still there (a short history per group, for the session), else its first; a folded
   group stays folded. Proof: tests.
4. **A lazy view** (`lazyView(load, { what, labels })`, `shell/view-frame.tsx` or a module beside it): loaded on its
   first show; a failed load draws one line ("<what> could not load", `ShellLabels.loadFailed`) with Retry. Proof:
   jsdom tests (loads once on show; failure then Retry succeeds).
5. **Ordered contributions** (`ordered(entries, order, { rest: '...' })`, `overridden(entries, overrides)`,
   `shell/contributions.ts`): an id list with a rest marker standing for the others in their own order; an unknown id
   or a second rest marker refused with a reason; `null` removes, an object patches keeping its id. If `@molstar/core`
   has a fit, use it; if the routine is generic and nothing fits, say so in your report (don't change core). Proof:
   tests.
6. **Sections that count**: `ShellSection.count?: ReadonlyState<number>`; `SectionList` shows its `empty` line (a prop)
   when every shown section says 0; one without `count` counts as drawing. Proof: jsdom tests.
7. **The spec**: shell §2 (D8, D9: the keeper, places, giving way, lazy views, contributions), §6 (`loadFailed`).
   Proof: the diff.

**How**: no app word in `packages/ui`; labels through `ShellLabels`; headers on new and modified files (year range
2026, `@author David Sehnal <david.sehnal@gmail.com>`). Struct\* is not moved here (STRUCT's lane).

**Where**: a worktree on `ui/keeper` (`.claude/worktrees/ui-keeper`). Touches `packages/ui/src/shell/` (new modules,
the layout's value, the section list, tests, `_spec`). Hot files never staged: `pnpm-lock.yaml`, every `package.json`,
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own
temporary space. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; the workspace's export check (`node scripts/workspace/check.mjs`) for any `.tsx` you
add, the entries named in your report:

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

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; the API added;
what `@molstar/core` had; each check with its exit code and test count; export entries needed; the changelog text.
