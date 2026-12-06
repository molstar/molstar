# Gate 2: the look, and Struct\*'s held moves

Every lane is merged on `ui/scaffold` (SELECTION, KEYS, MENUS, LISTS, BAR, MOCK, STRUCT, CARRIED), each reviewed by a
second agent and its findings fixed with tests; the keys and selection mocks are deleted. Played before this sheet:
Struct\*'s viewer (1440 and 800, dark) with a structure loaded (the atom menu by the pointer, Select, Escape), and the
stories (Tree/Selection, Status/Selection bar, Command menu/Find, Breadcrumb, Context menu/By kind, Shell/Docking at
800). Each question has a recommendation.

## What plays as built

- Struct\*'s atom and canvas menus: the same nine rows, the first row ringed, Escape closing; Escape then clears the
  selection with Restore offered (as before).
- At 800 px the drag's bottom edge guide slides beside the stage's tool button instead of over it (slice-1's item).
- Members of a selection one block; a selected folder lights its files; the selection bar, find's groups with counts
  and Show all, the breadcrumb cut from the middle: light and dark.

## Questions

1. **The shared selection bar's gaps**, found when Struct\*'s bar moved onto it: one Tab stop for the bar with arrows
   between its buttons (it is a `toolbar`); an action's sentence ("Color the 1 residue …; leaves …") as its accessible
   description, not only a tip; the menu's side (`above` for a bar at the bottom); ⋯ from the keyboard ringing the
   first row. **Recommended**: FIXES, in the package (menus and selection M3 gains them).
2. **Struct\*'s bar on `SelectionBar`** (held: the lane's commit reverted, ready to reapply after 1). What it changes:
   ✕ right after the words (Clear now last); Color, Show as and Hide as labelled buttons without separators (now
   icon-only toolbar buttons); a press on the words focuses the selection, its menu on ⋯ (now the words open the menu).
   **Recommended**: yes, after 1 (M3's bar, the same in every app); a look difference after it asked again at the novice
   pass.
3. **Text fields' chords in Struct\*** (held: the viewer keeps its own copy). The shared rule differs in seven ways:
   only the platform's modifier counts (a Mac's Ctrl chords and Meta elsewhere are not field chords); with Shift only
   Mod+Shift+Z is kept; Mod+Y not on a Mac; no other modifier; an `image` input is not a field; letters by `code` on
   non-Latin layouts; `contenteditable` by its attribute. One is a loss for every app: ⇧⌘V (paste as plain text) goes
   to the keymap. **Recommended**: the shared rule keeps Mod+Shift+V too (K3 gains it), then Struct\* takes it.
4. **Nine rows in Struct\*'s atom menu**: the lane left `mostRows` unbounded so an extension's tenth row is not moved
   under More…; the menu has nine now. **Recommended**: the design's nine (an extension's rows go under More…).
5. **One menu a page**: a menu opened by the keyboard in one viewer closes another viewer's (a pointer press already
   did). **Recommended**: as built.
6. **The canvas keeps its own right-click and hold** (its kind is known only after the pick answers; the shared
   routes take a synchronous `find`). **Recommended**: as built; the routes may take an asynchronous `find` when a
   second app needs it.
7. **Look items from the play**: (a) at 800 px the "Selection cleared" notice lies over the 10 Å scale bar (the
   stage's bottom row); (b) in light, the selected fill and a lit row's fill are hard to tell apart; (c) after a click a
   tree scrolled its first row out of view (the Tree/Selection story); (d) find's "Type to find." stays under a typed
   query; (e) a menu opened from a dark part of a page draws light (a page with both themes; an app is one theme).
   **Recommended**: FIXES, each with a test; (b) by a token for the lit step only (the narrowest token).

## Answered

2026-12-06, the authors: "ok". All seven as recommended: the shared bar's gaps fixed in the package, then Struct\*'s bar
on it (1, 2); the shared field rule keeps Mod+Shift+V, then Struct\* takes it (3); nine rows in the atom menu (4); one
menu a page and the canvas's own gestures as built (5, 6); the look items fixed (7). Reported with the answer: with a
range selected, the atom menu's Color… and Show as… act on the one residue under the pointer, not the selection.

## Then

FIXES (the answers' items), the novice pass, the measurements, FINALIZE.
