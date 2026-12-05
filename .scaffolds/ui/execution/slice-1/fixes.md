# Fixes: slice-1's small findings

## Open

- **`stage-*` rows beside Move to** (GATE 2 question 4, "as recommended"). Float and Dock right stay as the short ways;
  the `stage-*` rows fold into Move to when placements land. **Carried to slice-2** (placements).
- **Touch on a device** (GATE 2 question 5). Tabs scroll sideways and a long press drags, checked only by computed
  styles and synthetic events. **Followup**: the authors try it on a device; a finding comes back here or to slice-2.

## Fixed

- **One header end** (the authors, 2026-12-05, GATE 2 question 1, "as recommended"). The header's end is `fold-last`
  (⋯, ✕, then the fold button), a group of one view shows both buttons, and `ShellOptions.headerEnd` goes (one order
  for every app); the `HeaderEnd` story shows the one order. Done when: the option, its spec row and its tests are
  gone, a test asserts the order, the story is updated. **Fixed** (FIXES, `9f2a15e80`)
- **Put back's rail button only when needed** (the authors, 2026-12-05, GATE 2 question 2, "as recommended"). The rail's
  foot (or the main area's top right without a rail) shows the Put back button only while a hidden view has no frame
  showing whose ⋯ could put it back; the "Put back ›" submenu stays in every ⋯. Done when: a test with a hidden view
  beside a showing frame (no button) and one with no frame showing (the button), and the spec says so. **Fixed** (FIXES, `183abccae`)
