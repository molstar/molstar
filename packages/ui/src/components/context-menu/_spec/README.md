# Context menu: the specification

`openContextMenu`, `openMenuBeside`, `openMenuBelow` (`context-menu.tsx`): a menu of `ContextMenuItem`s at a point,
beside a button (a rail's) or under one inside its panel (a toolbar's: its start edge on the button's, mirrored in RTL),
with flyouts. A key hint is written once (`mod+S`) and shown per platform (`keyHint`: "mod" never shown). Only the rules
about checked rows are here; the rest is in the code's comments and the styles spec (styles §7.1, floating layers).

## 1. Checked rows

- **A choice** (`checked` set on every item of it): `menuitemradio` rows, the chosen one in the accent with a check at
  its end, focused first when the menu opens. Every row of the level keeps the check's slot, so the labels hold one
  column. Why: a choice reads as one list.
- **An on-off row** (`toggle: true`, `checked` its state): `menuitemcheckbox`, a check at its end when on, not the
  accent (no choice is made). It is not focused first. Only the toggle rows take the check's slot: a menu with one
  toggle (Scene's "Show legend") gives the other rows no empty column. Why: a toggle is one row's state, not a list's.
- A run closes the menu either way; the host reads the state again the next time it opens the menu.
