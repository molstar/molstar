# Fixes: slice-4's small findings

## Open

- An opened row's chevron in `GroupedList` stays pointing to the side (`aria-expanded` true; played before GATE 1): FIXES.
- The legend's story installs no tooltip layer, so a cut entry's whole text cannot be seen there (played before GATE 1):
  FIXES.
- LIST started Storybook from its worktree for a visual check; its update notice shows a version check likely reached
  the network (the brief: never the network). The loop now says a lane never starts Storybook or a dev server.

## Carried

- From slice-3: the command menu's announcement test (`command-menu/_test/a11y.test.tsx`, "says what a search found")
  waits 0.8 s on real time: CARRIED, fake timers.
- From slice-3: app words left in the status line's tests, stories and spec ("Loaded 1tqn", "3 residues",
  `Cancel Loading 1tqn`): WORDS.

## Fixed

- The allocation guard's exit on a row moved within its tolerance (carried from slice-2): cut by the authors, 2026-12-06
  (Gate 0 question 7: "Yes, as recommended"); the lanes name every moved row.
