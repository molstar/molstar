# Fixes: slice-3's small findings

## Open

- With a range selected, a right-click on a residue in it and Color… or Show as… acted on that residue alone (the
  authors, at GATE 2; on the base too: Struct\*'s atom menu never took the selection's): FIXES-STRUCT, the selection's
  menu (M1).
- The selection bar's "Selection cleared · Restore" notice (the authors, with a screenshot): it lies over the stage's
  scale bar (GATE 2's look item a), and it can only be left to expire (8 s): it gains a ✕ after Restore ("Dismiss"), a
  click elsewhere on it doing nothing (Restore stays safe from a stray click): the follow-up after FIXES-UI, with
  Struct\*'s bar on `SelectionBar`.
- Other ways to focus while a selection exists (decided by the authors, 2026-12-06, "yes, as you recommend"): a click or
  double-click (the canvas in Interact, the canvas, the sequence, the scene tree's row) stays on the thing picked; the
  scene node menu's Focus follows the selection when the node holds part of it, as the canvas menu does: FIXES-STRUCT.
- The notice over Struct\*'s scale bar at 800 px (GATE 2's look item a): the scale bar is the canvas's own drawing, and
  in compact the stage's clear bottom centre (`reserve`) is off. Decided by the authors, 2026-12-06: the stage keeps it
  clear: an app names its canvas overlay's box, and the stage's bottom row yields around it at every width (in the
  package, once): the follow-up after FIXES-UI.
- Every notice with an action gets a ✕ (the authors: "would work with toasts with undo as well"): the status line's
  messages with Undo, Redo, Retry or Show (FIXES-UI; it had a ✕ on errors only); Struct\*'s own Restore rows, the
  selection bar's and a removed snapshot's (the follow-up after FIXES-UI).
- With a selection, the selection's menu's Focus focuses the selection (the authors): FIXES-STRUCT, with Color… and Show
  as….
- GATE 2's items: the shared bar's gaps, Mod+Shift+V kept, five look items: FIXES-UI; nine rows in the atom menu:
  FIXES-STRUCT; then Struct\*'s bar on `SelectionBar` and the shared field rule (a follow-up after FIXES-UI).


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

- Escape on a view over the content before anything in the shell has the focus (slice-2's novice pass): KEYS
  (`c5e1e83d5`, the last-used shell; GATE 1 question 3).
- Submenus opening to the left over their parent (slice-1's novice pass): MENUS (`ae9129cc5`, `flyoutSide`; a narrowed
  flyout clipped, `f740b290b`).
- A guide over the stage's tool button at 800 px (slice-1's novice pass): CARRIED (`93eb4b952`, the guides clear of
  the stage's chrome; played at GATE 2).
- A band dragged by its title (slice-2's GATE 2): CARRIED (`3d9f133ef`, by its fold: a band has no title row).
- `msui-list` in Struct\*'s viewer, storybook and the zenodo extension: STRUCT (`7b99c2b32`, with `msui-cut-editor`; the
  viewer's class test).
