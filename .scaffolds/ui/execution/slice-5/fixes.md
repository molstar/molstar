# Fixes: slice-5's small findings

## Open

From the orchestrator's look (2026-12-07, overnight; the authors' look deferred), Struct\*'s viewer with 1cbs pasted:

- Settings › Canvas › Effect order names its rows by effect id in words ("Dof"), not by the effect's own name ("Depth of
  field"): FIXES.
- Settings › Canvas's sections "Glow Light" and "Tone Mapping" in title case beside "Depth of field" (graphics' labels;
  the label rule is sentence case, styles § 2): Struct\*'s own labels, graphics untouched: FIXES.
- A parent eye's press says only one child in the status line ("Shown 'Ball & Stick'" after Components' press): it
  names the row pressed: FIXES.

## Carried

- From slice-4: `Tree` and `VirtualList` have no Shift+↑↓ extend (`ListSelection.extendFrom` is there for them):
  GRAMMAR.
- From slice-4: Struct\*'s UI for graphics' modular render passes (origin/master, `5031dda0e`): PASSES.
- From slice-4: the test setup's sheets flattened for jsdom (the shipped CSS unchanged): SHEETS.
- From slice-4: the package's domain words and the tests' and stories' domain fixtures: the words design, MOVES.
- From slice-4: Molecular Surface's quick Size row hidden while only its mesh draws (the authors, 2026-12-07): ADOPT.
- From slice-4's fold-back: B1's axe rule (NAMES) and B2's shared table (GRAMMAR).

## Fixed
