# Lane FIXES-2-UI: the novice pass's package bugs

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-2-ui`. Beside you: FIXES-2-STRUCT (`ui/fixes-2-struct`: `packages/struct/` only); you never edit their files.

**Why**: the novice pass (`fixes.md`, Open: "From the novice pass"), each bug reproduced by the orchestrator.

**Read first**: `.scaffolds/ui/execution/slice-5/fixes.md` (Open); `.scaffolds/ui/design/menus-and-selection.md` M2; the selection, list and tree specs; the shell spec (the rail); the playback spec; the dom spec § 7.

**Items**, each with a test that fails on its parent; an item marked "check" is fixed if real, else reported with how
you looked:

1. **A listbox's focus after a Shift+click** (`OptionList` many; `Components/Tree selection` Shared selection: click
   map's neighbour, Mod+click, Shift+click a row below): the focus goes to the row clicked, as the tree does (M2: the
   cursor stays on the pressed row); Shift+↓ then grows the range. Check every list in the grammar's table for the
   same, and add a table row (the focus after a Shift+click and a Mod+click).
2. **The rail's Tab stop** is the selected tab (`Shell/Rail` Changed: Layers selected, Home tabbable); a rail with no
   selected tab, the first; the stop follows the selection; the arrows as now.
3. **The playback stepper's scene list**: ↓ (and ↑) in its filter moves into the list (as the select's search does);
   the list opens with the current scene in view and the Tab and the arrows starting from it.
4. **Check: a row's focus ring** clipped to a line in the listbox and the scene list (a full box in the grouped list):
   the ring drawn whole (inset, as styles § 8.5) in every list.
5. **Check: the stepper's list icon** (the 32-scene bar) looks like a trigger and does nothing: it opens the list, or
   it is drawn as decoration (not a button look), as the playback spec says.
**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

A real-layout item names its browser case (`pnpm -C packages/ui test:browser`, Chromium, by hand: run it and give its numbers). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/fixes-2-ui` (`.claude/worktrees/ui-fixes-2-ui`). Touches `packages/ui/src/` (list, option-list, select, tree, shell rail, playback, their specs and stories). Hot files never staged:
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
