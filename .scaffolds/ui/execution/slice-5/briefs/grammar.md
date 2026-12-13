# Lane GRAMMAR: one selection grammar, every list

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/grammar`. Beside you: NAMES (`ui/names`: `testing/axe.ts`, controls outside the lists, the dom spec, Struct\*'s names) and SHEETS (`ui/sheets`: `vitest.setup.ts`, `testing/sheet.ts`, the tests that read computed styles); you never edit their files.

**Why**: `GroupedList` shipped without Shift+↑↓, and `Tree` and `VirtualList` lack it too: each list's tests covered what its lane remembered. The grammar becomes one table run against every list.

**Read first**: `.scaffolds/ui/design/menus-and-selection.md` M2 (the grammar) and keys K2 (Escape's rung); `packages/ui/src/selection/` (`ListSelection`, `extendFrom`, `fromPointer`, `fromKey`, its spec); the tree, virtual-list, option-list and list specs and their keyboard tests; `components/tree/_test/tree-focus.browser.ts` (the browser tier).

**Items**, each with a test that fails on its parent (say which pins what stands); an item marked "check" is fixed if real,
else reported with how you looked:

1. **The table**: the grammar's keys and pointer rules as M2 states them (click, Mod+click, Shift+click, Shift with Mod,
   ↑↓ and Shift+↑↓, Home/End, Mod+A, Escape's clear and its return, a Mac's ⌃-press, a key repeat, a text field's keys),
   one table in a test helper, run as a `describe.each` over `Tree`, `VirtualList`, `OptionList` (multi) and
   `GroupedList`, by real events; a list opting out of a row names it and why in the table (`OptionList` single: the
   extend rows). First commit: the table against what stands, the rows that fail today marked as expected failures.
2. **Shift+↑↓ in `Tree` and `VirtualList`**: through `ListSelection.extendFrom`, as `GroupedList` does; the table's
   expected failures removed. Shift+Home/End where M2 or the list's spec says so (check).
3. **A browser case** (real layout): Shift+↓ held through a scrolled `VirtualList` keeps the focused row in view and
   extends over the rows scrolled in (`*.browser.ts`); give its result.
4. **A perf row**: a list's extend by Shift+↓, 0 B warm a step, counting the frame's own writes, not the ids array the
   port receives (a `*.quick.ts` case for `test:perf`; give its figure).
5. **The specs**: the selection spec says the table is the grammar's test and lists the opt-outs; each list's spec
   cites it. Every composition site of `Tree` and `VirtualList` (Struct\*'s scene, state tree, sequence inspector;
   Seq\*) and what changes there; their tests on the real parts.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

A real-layout item names its browser case (`pnpm -C packages/ui test:browser`, Chromium, by hand: run it and give its numbers). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/grammar` (`.claude/worktrees/ui-grammar`). Touches `packages/ui/src/` (selection, tree, virtual-list, option-list, list, their specs and stories); Struct\*'s and Seq\*'s tests only where a composition site changes. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/grammar-lane/`, never another's. Write only in
your worktree. Never touch the network. Never start Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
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
