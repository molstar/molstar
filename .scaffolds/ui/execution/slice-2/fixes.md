# Fixes: slice-2's small findings

## Open

Carried from slice-1 (the novice pass and GATE 2), for CARRIED unless a lane names it:

- **`stage-*` rows beside Move to**: fold into Move to with placements. **PLACEMENTS.**
- **Panes beside the content drawn under the parts in `over`** (MAIN's review): `.region` keeps `inset: 0`, so a
  split pane lies under the right column and the rail, a maximized pane's header under the left column. In `over` the
  panes beside the content take their part of the free rectangle and the content's share is `contentRect` (D1, D4).
  **PLACEMENTS.**
- **Layouts › marks no current layout**: the layout applied marked, none after an edit.
- **The window's keyboard move has no hint**: a step (arrows 3 px a press today) and an on-screen hint.
- **Narrow widths** (800 px): the columns leave the content its least; no tab cut against its ✕; the bottom group
  not clipped (shell › 3.3's crowded rule).
- **Dark colours**: the stand-in canvas in dark; the drop preview's wash on dark chrome.

## Fixed
