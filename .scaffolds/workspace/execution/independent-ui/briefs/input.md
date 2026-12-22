# Lane INPUT: the pointer rested, the last input a key; a viewer's keys

**Size**: normal, but the order of Escape is delicate. **Base**: the head the orchestrator gives (CMD merged), on
`upstream/input`, in a worktree of its own.

**Goal**: nothing opens under a pointer that did not move, and an app writes no key routing of its own.

**Read first**: `independent.md` (`input/rest`, the Escape ladder); `reports/ui-b` section 1 (Struct\*'s 170 lines), needs 11 to 13;
`commands/escape.ts`, `keymap.ts` and their specs.

**Items**, a commit each, red test first:

1. **`input/rest`**: has the pointer moved since a thing appeared; was the last input a key. One listener a document, taken off
   with its last user. A folder of the base layer, in the lint rule's table.
2. **Its users**: a toolbar's menus, the tip (none for a text field the program focused), the status message's hold.
3. **A viewer's keys** as one function: with a menu open, in a text field, with nothing focused, and the keys a host keeps.
   Struct\* uses it. First, tests that hold today's behaviour: every key and Escape order of `viewer.tsx`, then the change.
4. The menu is no more found by its label "Commands"; selection's `M` is a key of the keymap.

**Files**: `packages/ui/core/src/{input,commands}/`, toolbar, tooltip, status line; Struct\*'s `viewer.tsx`, selection bar.
**Checks**: touched tests; `check edit` for ui and struct; by script in Chrome: Escape through menu, tip, card, focus and
selection; two viewers on a page. **Rules**: the loop, Always.
**Report**, under 300 words: the function's contract, any key that behaves otherwise than before, lines gone, the changelog text.
