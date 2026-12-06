# Fixes: slice-3's small findings

## Open

- With a range selected, a right-click on a residue in it and Color… or Show as… acted on that residue alone (the
  authors, at GATE 2; on the base too: Struct\*'s atom menu never took the selection's): FIXES-STRUCT, the selection's
  menu (M1).
- GATE 2's items: the shared bar's gaps, Mod+Shift+V kept, five look items: FIXES-UI; nine rows in the atom menu:
  FIXES-STRUCT; then Struct\*'s bar on `SelectionBar` and the shared field rule (a follow-up after FIXES-UI).


## Carried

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
