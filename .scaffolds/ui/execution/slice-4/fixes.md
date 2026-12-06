# Fixes: slice-4's small findings

## Open

None.

## Done

Fixed by FIXES (`a6f718839`), each with a test or a checked story:

- A narrow strip shows its full line past its box for the moment before its select loads (GATE 2 question 6): kept
  clipped while pending.
- The cascading eye's story cuts its last row (GATE 2 question 6).
- `stage/_test/stage-slots.test.tsx` injects the stage's CSS with its `&` rules stripped by a regex: jsdom still refuses
  the sheet (four messages); the test reads the generated module instead (CARRIED).
- A tree's rows moved back out of a closing fold's clip get no refocus: in Chrome a focused row there loses the focus
  to the page (the TREE lane, found in Chromium; dom § 7).
- A hidden legend entry's mark and label in the muted ink (GATE 1 question 3, decided by the authors): FIXES.
- Struct\*'s failed-cell button drawn red by its own rule, now that `Button` passes `data-*` (GATE 1 question 4: kept
  red): a line in Struct\*'s viewer spec, FIXES.
- Struct\*'s hosts prompt: its "Allow once: …" caption kept whole, every other caption cut at 240 px (GATE 1 question
  5): a way for a caption to stay whole (or wrap) in the toolbar, Struct\*'s prompt passing it, FIXES.
- An opened row's chevron in `GroupedList` stays pointing to the side (`aria-expanded` true; played before GATE 1): FIXES.
- The legend's story installs no tooltip layer, so a cut entry's whole text cannot be seen there (played before GATE 1):
  FIXES.

Found by the novice pass (2026-12-06: two agents, the stories and Struct\*'s viewer with a pasted structure; each bug
below reproduced by the orchestrator in the pane):

- `GroupedList`: Shift+↑↓ moves the focus but never extends the selection (Task 1 selected, the focus on Task 3);
  Shift+click and Mod+click work. Check: an opened row's body is a `treeitem` and a focus stop. Fixed by FIXES-2-UI
  (`dc143853b`).
- A control whose `aria-label` hides its visible words: a toolbar item's caption ("12 picked" named "Pick"; a caption
  kept whole named without its hosts), the speed button ("2×" named "Speed"), a `Select`'s button named without its
  value. Its name holds its visible words (label in name). Fixed by FIXES-2-UI (`dc143853b`).
- The shell: a column folded into the rail by its header's Fold (a press or Enter) leaves the focus on the page body.
  Fixed by FIXES-2-UI (`dc143853b`).
- `PlaybackBar` "disabled with why": the disabled clock and restart show their own tips ("Overview", "Play the animation
  from here"), the reason only on their group; drawn at full contrast. Fixed by FIXES-2-UI (`dc143853b`).
- Struct\*'s inspector: a type switch then Undo does not restore the type's params as they were (Molecular Surface →
  Gaussian Surface → Undo: Molecular Surface back with a Size row, a size factor it never had). Check: Mod+Z with the
  focus on the type strip does nothing. Fixed by FIXES-2-STRUCT (`e6887c8f5`): the inspector rereads at its own last
  edit's end.
- Struct\*'s canvas legend for Element Symbol shows carbon grey while the canvas draws carbons by chain: check whose it
  is (the theme's legend or the viewer's) and fix or file. Graphics' theme legend, not the viewer's: filed in
  `packages/struct/TODO.md` (FIXES-2-STRUCT).

Carried into slice-4 and done there:

- From slice-3: the command menu's announcement test (`command-menu/_test/a11y.test.tsx`, "says what a search found")
  waits 0.8 s on real time: fake timers, CARRIED (`69a427462`).
- From slice-3: app words left in the status line's tests, stories and spec ("Loaded 1tqn", "3 residues", `Cancel
  Loading 1tqn`): generic words, WORDS (`8d3803f19`).

From the lanes:

- LIST started Storybook from its worktree for a visual check; its update notice shows a version check likely reached
  the network (the brief: never the network). Placed: the loop says a lane never starts Storybook or a dev server; no
  lane started one after.

## Carried

- `Tree` and `VirtualList` have no Shift+↑↓ extend either (the grammar never said it): `ListSelection.extendFrom` is
  there for them (FIXES-2-UI's question): the next slice.
- Struct\*'s UI for graphics' modular render passes (outside targets, host composition, the HDR and linear colour chain,
  `origin/master` merged 2026-12-06, `5031dda0e`): the next slice, with the other tweaks (the authors, 2026-12-06).
- The test setup's sheets flattened for jsdom (the shipped CSS unchanged), so the tests' computed styles see every
  rule (GATE 2 question 3): the next slice.
- The package's domain words (`icon/molecular.ts`, `SnfgGlyph`, the stage's molecular placeholders, `forms/labels.ts`'s
  PDB words) and the tests' and stories' domain fixtures (GATE 2 question 4): a design item for the next slice.

## Fixed

- The allocation guard's exit on a row moved within its tolerance (carried from slice-2): cut by the authors, 2026-12-06
  (Gate 0 question 7: "Yes, as recommended"); the lanes name every moved row.
