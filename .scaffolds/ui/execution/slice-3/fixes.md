# Fixes: slice-3's small findings

## Open

The novice pass (2026-12-06), each reproduced in the pane by the orchestrator:

- The status line's ✕ (a message with Retry, Undo or Show) by keyboard leaves the focus on the page (story Stage/Status,
  Failed command: `BODY`): FIXES-2-UI.
- A breadcrumb step pressed leaves the focus on the page (story Breadcrumb, Default: `BODY`); ⌥↓ then has no target:
  FIXES-2-UI.
- Four story files export their bench (`SelectionBench`, `CrumbBench`, `FindStage`, `keysDemo` and two views): each
  draws as a broken story ("created outside a render scope", "Expecting an HTML snippet"): FIXES-2-UI, with a check.
- A params form's text field: Escape keeps the typed draft and the focus (Struct\*'s snapshot Name): FIXES-2-UI.
- Story gaps: the selection bar's Default story passes no `returnFocus` (its ✕ leaves the focus on the page); Mixed
  kinds' hint names a state the story does not start from; Narrow's ⋯ opens nothing: FIXES-2-UI.
- The selection bar at 800 px in Struct\*'s viewer: "49 re…" while Color, Show as and Hide keep their words: the words
  cut first, as status § 2 says, but here the words are the count. Decided by the authors, 2026-12-06: "Actions drop
  words first" (icon only, then the words cut): FIXES-2-UI.

## Carried

- Struct\*'s Snapshots view tests build one scenario across a describe (`{ shuffle: false }`, each test on the rows the
  ones before made): run alone a test fails (FIXES-STRUCT-2's review): a followup for Struct\*'s tests, each its own
  fixture.
- The scale bar's box copies graphics' scale-line geometry (its margin, tick height, label gap): graphics could export
  it (a followup for graphics).
- The shared status line's ✕ on a message with actions (FIXES-UI): after a keyboard dismiss the focus falls to the page
  (the same gap FIXES-STRUCT-2's review found in Struct\*'s notices): the novice pass checks it, FIXES-2 places it.

- The allocation guard exiting 0 on a row past its baseline (slice-2's fold-back, B5): a check to weigh; the lanes name
  every moved row meanwhile.

- A Struct\* test, `scene-view-actions` › the inspector's representative, saw 3 renders for 1 once in a full quick run
  (LISTS' lane), passing alone and in three runs of its package: watched; a second failure goes to its authors.

## Fixed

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
