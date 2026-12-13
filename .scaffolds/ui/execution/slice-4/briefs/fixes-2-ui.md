# Lane FIXES-2-UI: the novice pass's package bugs

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-2-ui`. Beside you: FIXES-2-STRUCT (`ui/fixes-2-struct`: `packages/struct/` only); you never edit their files.

**Why**: slice-4's novice pass (`fixes.md`, Open: "From the novice pass"), each bug reproduced by the orchestrator.

**Read first**: `.scaffolds/ui/execution/slice-4/fixes.md` (Open); `.scaffolds/ui/design/menus-and-selection.md` M2 (the selection
grammar); the list spec (`components/list/`), the toolbar's (styles § 10), the playback spec, the shell spec § 3 (folds
into the rail), the dom spec § 7 (a removal says where the focus goes).

**Items**, each with a test that fails on its parent (say which pins what stands); an item marked "check" is fixed if real,
else reported with how you looked:

1. **`GroupedList`'s Shift+↑↓** extends the selection over the rows it moves through (the grammar's, as `Tree` and
   `VirtualList` do; heads skipped or as the grammar says), a test by real key events. Check: whether an opened row's
   body should be a `treeitem` and a focus stop (the list spec); fix if not.
2. **A name holds the visible words** (WCAG 2.5.3, label in name): a toolbar item with a caption is named by its caption
   and its action ("12 picked, Pick" or as the toolbar spec words it), a caption kept whole read whole; the playback
   speed button's name holds its value ("Speed, 2×"); `Select`'s button holds its value. One test per part reading the
   accessible name against the visible text. List every composition site (Struct\*, Seq\*) whose name changes.
3. **A column folded into the rail by its header's Fold** (pointer or Enter) gives the focus to the rail button that
   brings it back (dom § 7); a test reading `document.activeElement` after Enter.
4. **`PlaybackBar` disabled with why**: a disabled control's tip and description give the reason (the group's "No
   animation in this step"), never its enabled tip; drawn in the disabled ink.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/fixes-2-ui` (`.claude/worktrees/ui-fixes-2-ui`). Touches `packages/ui/src/` (list, toolbar, playback, select, shell, their specs and stories). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/fixes-2-ui-lane/`, never another's. Write only in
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
