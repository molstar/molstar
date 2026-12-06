# Fixes: slice-4's small findings

## Open


## Carried

- From slice-3: the command menu's announcement test (`command-menu/_test/a11y.test.tsx`, "says what a search found")
  waits 0.8 s on real time: CARRIED, fake timers.
- From slice-3: app words left in the status line's tests, stories and spec ("Loaded 1tqn", "3 residues",
  `Cancel Loading 1tqn`): WORDS.

## Fixed

- The allocation guard's exit on a row moved within its tolerance (carried from slice-2): cut by the authors, 2026-12-06
  (Gate 0 question 7: "Yes, as recommended"); the lanes name every moved row.
