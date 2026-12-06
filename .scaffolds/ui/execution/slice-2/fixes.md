# Fixes: slice-2's small findings

## Open

Carried from slice-1 (the novice pass and GATE 2), for CARRIED unless a lane names it:

- **Layouts › marks no current layout**: the layout applied marked, none after an edit.
- **The window's keyboard move has no hint**: a step (arrows 3 px a press today) and an on-screen hint.
- **Narrow widths** (800 px): the columns leave the content its least; no tab cut against its ✕; the bottom group
  not clipped (shell › 3.3's crowded rule).
- **Dark colours**: the stand-in canvas in dark; the drop preview's wash on dark chrome.

- **The stage's lead stacks its items** (CHROME's review): D6 makes `lead` one line; Struct\*'s viewer gives it a
  column (its story bar, frames bar and corner parts), so the lead stacks its items, each one line that cuts.
  **GATE 2**: keep the column, or Struct\* moves its parts.

- **The sequence band over the structure** (BANDS): Struct\*'s spec records its author wanting the band never over
  the structure; it is `over` (as the old `top` overlay was). **GATE 2**: keep `over`, or `push` (the whole canvas kept).
- **A band dragged by its title** (the bands mock had it; BANDS built no drag source): **GATE 2**, or slice-3.

## Fixed

- The `stage-*` rows folded into Move to (PLACEMENTS, `cf61f2432`).
- In `over`, panes beside the content inside the free rectangle (PLACEMENTS, `cf61f2432`).
