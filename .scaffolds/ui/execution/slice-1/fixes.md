# Fixes: slice-1's small findings

## Open

- **`stage-*` rows beside Move to** (GATE 2 question 4, "as recommended"). Float and Dock right stay as the short ways;
  the `stage-*` rows fold into Move to when placements land. **Carried to slice-2** (placements).
- **Touch on a device** (GATE 2 question 5). Tabs scroll sideways and a long press drags, checked only by computed
  styles and synthetic events. **Followup**: the authors try it on a device; a finding comes back here or to slice-2.

- **Layouts › marks no current layout** (the novice pass, confusion). **Carried to slice-2** (the layouts list; after an
  edit no layout is current).
- **The window's keyboard move has no hint** (the novice pass: "Move with the keyboard gives no on-screen hint";
  arrows 3 px a press). **Carried to slice-2** (windows; a step and a hint).
- **Narrow widths** (the novice pass, 800 px dark: the columns leave the content its 240 px least, a tab "Ins" with ✕
  against it, a bottom group clipped). **Carried to slice-2** (the main area and the free rectangle; shell › 3.3's
  crowded rule).
- **Dark colours** (the novice pass: the stand-in canvas white in dark; the drop preview's wash bright on dark chrome).
  **Carried to slice-2** (the stage's ink; the preview's strength in dark).
- **Submenus opening to the left over their parent; a guide over the stage's tool button at 800 px** (the novice pass).
  **Carried to slice-3** (menus).
- **The header's logo fades in for a second; Struct\*'s Show controls nearly invisible on a black stage** (the novice
  pass, looks). **Followup** (icons' loading; Struct\*'s chrome contrast: its authors).

## Fixed

- **One header end** (the authors, 2026-12-05, GATE 2 question 1, "as recommended"). The header's end is `fold-last`
  (⋯, ✕, then the fold button), a group of one view shows both buttons, and `ShellOptions.headerEnd` goes (one order
  for every app); the `HeaderEnd` story shows the one order. Done when: the option, its spec row and its tests are
  gone, a test asserts the order, the story is updated. **Fixed** (FIXES, `9f2a15e80`)
- **Put back's rail button only when needed** (the authors, 2026-12-05, GATE 2 question 2, "as recommended"). The rail's
  foot (or the main area's top right without a rail) shows the Put back button only while a hidden view has no frame
  showing whose ⋯ could put it back; the "Put back ›" submenu stays in every ⋯. Done when: a test with a hidden view
  beside a showing frame (no button) and one with no frame showing (the button), and the spec says so. **Fixed** (FIXES, `183abccae`)
- **Undo's key in the stories** (the novice pass, 2026-12-05, Shell/Shell › UndoLayout and Shell/Docking › DragTab,
  bug: "The mod+alt+Z undo shortcut never undid anything"; the rail's Undo button worked). Likely: the stories don't
  install the shell's commands and keymap (the chord matching reads `code` for ⌥ on macOS). Reproduce first; done when a
  story drops a view and mod+alt+Z undoes it (a test with the macOS event: `key: 'Ω'`, `code: 'KeyZ'`, `metaKey`,
  `altKey`), and every Shell/Docking story offers undo. **Fixed** (FIXES-2, `40eea0dbb`)
- **"New group at the left" lands in the existing column** (the novice pass, Move to and the drag, confusion: "does not
  make a group at the left ... a new stacked group below Layers"). When the edge container exists, an edge target adds
  a group in it: the label says so ("New group in the left column", "… in the right column", "Join the bottom group" or
  "New group in the bottom"), "New column at the left" only when there is none. Done when: the labels test each case. **Fixed** (FIXES-2, `40eea0dbb`)
- **A greyed place with no reason** (the novice pass, Shell/Docking › DragTab, Move to › "Into the rail, at the end"
  greyed, no reason). Every refused zone carries its reason in the menu row and the drag's pill. Done when: a test
  that every refused zone has a non-empty reason. **Fixed** (FIXES-2, `40eea0dbb`)
- **The rail's hide button looks like a fold** (the novice pass: "The panel's » means Fold, while the » at the bottom of
  the rail means Hide controls ... the whole shell vanished"). The rail's Hide controls takes its own icon (not the fold
  chevrons) and its tip names what it hides. Done when: a test of the two icons differing, the story's look. **Fixed** (FIXES-2, `40eea0dbb`)
- **Nothing says a view was removed** (the novice pass: "nothing says it is gone ... nothing visible hinted at
  recovery"). The person's ✕ or Remove from layout says "<title> hidden" in the status (polite) with its way back
  ("Put back from ⋯"). Done when: a test of the announcement. **Fixed** (FIXES-2, `40eea0dbb`)
- **"Stands alone" is cryptic** (the novice pass: "The "Join Layers: Inspect stands alone" drop hint is cryptic"). The
  reason reads "Inspect keeps a group of its own" (or as clear). Done when: the label and its test. **Fixed** (FIXES-2, `40eea0dbb`)
- **A locked layout's menus are silent** (the novice pass: "A locked view ... shows a right-click menu with only Fold and
  Remove from layout. There is no explanation"; dragging starts nothing). Under `locked`, the view menu shows one greyed
  row "The layout is locked" where the layout rows would be, and a drag attempt (past the slop) says so once in the
  status. A fixed view (not chosen) stays silent: it is the app's frame. Done when: tests of both. **Fixed** (FIXES-2, `40eea0dbb`)
