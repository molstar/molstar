# Fixes: slice-3's small findings

## Open


## Carried

- Filed in `packages/struct/TODO.md` (Viewer followups, at FINALIZE): the five Struct\* items below and the novice
  pass's for its authors (menu titles' words, the command search's matches, a node's Focus, a remove notice's time).
- Struct\*'s Snapshots view tests build one scenario across a describe (`{ shuffle: false }`, each test on the rows the
  ones before made): run alone a test fails (FIXES-STRUCT-2's review): a followup for Struct\*'s tests, each its own
  fixture.
- The scale bar's box copies graphics' scale-line geometry (its margin, tick height, label gap): graphics could export
  it (a followup for graphics).

- Struct\*'s scene search: Escape with the search empty closes it and ends the tool in one press (its close does not
  claim the key, `scene-view.tsx`), and the focus falls to the page (played after FIXES-2-ESCAPE; Struct\*'s before): a
  followup for Struct\*'s viewer (one press one layer; the focus back to the search button).
- The command menu's announcement test (`command-menu/_test/a11y.test.tsx`, "says what a search found") waits 0.8 s
  on real time: fake timers (a followup for the package's tests).
- App words left in the status line's tests, stories and spec ("Loaded 1tqn", "3 residues", `Cancel Loading 1tqn`):
  generic words (a followup for the package's tests).
- The allocation guard exiting 0 on a row past its baseline (slice-2's fold-back, B5): a check to weigh; the lanes name
  every moved row meanwhile.

- A Struct\* test, `scene-view-actions` › the inspector's representative, saw 3 renders for 1 once in a full quick run
  (LISTS' lane), passing alone and in three runs of its package: watched; a second failure goes to its authors.

## Fixed

- The shared status line's ✕ after a keyboard dismiss leaving the focus on the page: FIXES-2-UI (`f048eb3aa`, a stage's
  canvas when the app passes no `returnFocus`).
- A search field's Escape with text in Struct\*'s viewer clears the text only (decided by the authors, "Just clear the
  text"); the next ends the tool: FIXES-2-ESCAPE (`58bbf3c1c`; played in the viewer with Measure on).

- The novice pass's items in the package: the status line's ✕ keeps the focus (a stage's canvas without
  `returnFocus`); a breadcrumb keeps the focus; story files export only stories (checked); a params text field's Escape
  backs out its draft, taken on the field; the selection bar's stories bind their hints; the bar's actions drop their
  words before its count is cut (decided by the authors, "Actions drop words first"); a Shift press on a row selects
  no text: FIXES-2-UI (`f048eb3aa`).

- Struct\*'s snapshots: Remove and Restore keep the focus in the list (only from the removed row or the page); a new
  snapshot's name and key skip every step's and the restorable removed one's; Struct\*'s storybook exports only stories
  from its story files (a quick and a medium check): FIXES-2-STRUCT (`62ce83d66`).

- A right-click in a selected range and Color…, Show as… or Focus acting on one residue (the authors, at GATE 2):
  FIXES-STRUCT (`bbf3fb35f`, the selection's menu; its narrow step to the thing's own); a scene node's Focus on the
  selection; the canvas's menus at nine rows; clicks and double-clicks stay on the thing picked (the authors).
- GATE 2's items in the package: the bar's gaps, Mod+Shift+V kept, the five look items, a ✕ on every notice with an
  action, the stage keeping an app's overlay clear (`StageModel.setOverlayBox`): FIXES-UI (`2d50dc167`).
- Struct\*'s bar on `SelectionBar` and the shared field rule (GATE 2, questions 2 and 3); a ✕ on its Restore notices
  (the selection bar's and a removed snapshot's), the focus kept in the viewer after it; its scale bar declared to the
  stage, the box at least its label's width: FIXES-STRUCT-2 (`f1e72c0da`).

- Escape on a view over the content before anything in the shell has the focus (slice-2's novice pass): KEYS
  (`c5e1e83d5`, the last-used shell; GATE 1 question 3).
- Submenus opening to the left over their parent (slice-1's novice pass): MENUS (`ae9129cc5`, `flyoutSide`; a narrowed
  flyout clipped, `f740b290b`).
- A guide over the stage's tool button at 800 px (slice-1's novice pass): CARRIED (`93eb4b952`, the guides clear of
  the stage's chrome; played at GATE 2).
- A band dragged by its title (slice-2's GATE 2): CARRIED (`3d9f133ef`, by its fold: a band has no title row).
- `msui-list` in Struct\*'s viewer, storybook and the zenodo extension: STRUCT (`7b99c2b32`, with `msui-cut-editor`; the
  viewer's class test).
