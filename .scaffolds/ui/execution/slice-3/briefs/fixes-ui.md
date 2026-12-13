# Lane FIXES-UI: GATE 2's items in the package

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-ui`. Beside you: FIXES-STRUCT
(`ui/fixes-struct`: `packages/struct/` only); you never edit Struct\*'s files.

**Why**: the authors agreed GATE 2 as recommended (`.scaffolds/ui/execution/slice-3/gate-2.md`, questions 1, 3, 7).

**Read first**: `gate-2.md` (all); `.scaffolds/ui/design/menus-and-selection.md` M3 and `keys.md` K3; the specs of the
parts you touch (`status/_spec`, `commands/_spec` § 6.1, `styles/_spec` § 8.5, `components/tree/_spec`,
`commands/_spec` § 5.6, `components/context-menu/_spec`, `stage/_spec`).

**Items**, each with a test that fails on its parent:

1. **The selection bar's gaps** (question 1, `status/selection-bar.tsx`): one Tab stop for the bar with ←/→ (Home/End)
   between its buttons, as a `toolbar`; an action's sentence (its command row's reason or hint) as its accessible
   description (`aria-describedby` or `aria-description`), the tip kept; a `menuSide?: 'above' | 'below'` (default by
   the slot: `above` in a bottom row) for ⋯'s menu, passed to the app's `onMore`; ⋯ opened from the keyboard rings the
   menu's first row (the app's `onMore` told `{ keyboard: true }`). The spec (status § 2, M3 lines in the spec).
2. **The field rule keeps Mod+Shift+V** (question 3, `commands/keys.ts` `isFieldChord`): paste as plain text stays the
   field's; the spec (commands § 6.1).
3. **Look items** (question 7):
   (a) at 800 px a notice ("Selection cleared" with Restore) lies over the stage's bottom-row content (a scale bar):
   reproduce in a stage story with a bottom-row part and a notice at 800 px; the stage's slots yield (cut or move) as
   shell D6 says, never overlap; if the overlapping part turns out to be the app's own placement and not a slot, report
   it with the boxes instead of fixing;
   (b) in light, a selected row's fill and a lit row's fill are hard to tell apart: a token for the lit step only
   (`--msui-...-lit` or the narrowest name that fits), light and dark checked, its other uses listed in the report;
   (c) a tree scrolls its first row out of view after a click (story Tree/Selection: click a row, Shift+click another):
   the press keeps the scroll where it was unless the focused row is out of view;
   (d) find's hint ("Type to find.") under a typed query: the source's hint shows only with an empty query (or as the
   spec says; spec and code agree);
   (e) a menu opened from a part of a page in the dark theme draws light: a menu (and a flyout) takes the theme of the
   element it opens from (`closest('[data-msui-theme]')`), as the dock's preview does.

**How**: no app word in `packages/ui`; a look correction takes the narrowest token; every class defined (styles § 9);
headers on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/fixes-ui` (`.claude/worktrees/ui-fixes-ui`). Touches `packages/ui/src/` (status, commands, styles, tree, command-menu, context-menu, stage). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/fixes-ui-lane/`, never another's. Write only in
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

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check
with its exit code and test count; every size and perf row; export entries needed; the changelog text.
