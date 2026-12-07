# Gate 2: the look, played

Every lane of slice-1 is merged on `ui/scaffold` (`c04369ea4`): SPLIT, BUGS, LAYOUT, RESETS, FOLDS, DRAG, MOVE-TO. Each
lane was reviewed by a second agent before its merge, and every finding it confirmed was fixed with a test. Quick lane
9509, medium lane 1089, type check, lint, format, file-size and the package's exports green. The docking mock is
deleted; the shell, bands, selection and keys mocks stay for slices 2 and 3.

Play the built shell in `packages/ui`'s Storybook (`pnpm -C storybook storybook`, port 6006) and Struct\*'s viewer
(`pnpm dev:apps -- struct-viewer`), at 1440 and 800, light and dark, with a real pointer, and on touch if you can
(a tablet, or the browser's device toolbar). Then answer the questions; each has a recommendation.

## Answered

The authors: "Yes, as recommended" for 1, 2, 4, 5, 6 (2026-12-05); 3 below. Into `fixes.md`: the one header end
(`fold-last`, both buttons, `headerEnd` removed), Put back's rail button only when needed; 4's `stage-*` rows carried to
slice-2; 5, a followup (a device).

- 3 (Struct\*'s look): not as built (the authors: "actually this doesn't make much sense and i don't like it. for
  example, it's possible to remove the "home tab" with it ... i think we need an option to make a tab
  "non-removable""). Decided: `ShellViewDef.removable?: false` (docking L2), and every Struct\* built-in view sets it
  (the authors chose "All built-in views"): only the panels its extensions contribute keep ✕. Lane REMOVABLE.

## What to play

| Story | Try |
|---|---|
| Shell/Docking › DragTab | drag a tab 4 px: outlines, the edge guides, the rail's slot; over a group its compass; the label pill; drop on each kind |
| Shell/Docking › DragGroup | drag a group's header (its empty part): all its views move |
| Shell/Docking › DragWindow | drag a window's header across groups: nothing docks until a guide; Escape puts it back |
| Shell/Docking › DragRefused | a view kept out of the content's region; a view that stands alone: greyed guides with their reason |
| Shell/Docking › MoveTo | right-click a tab (or Shift+F10): Move to ›; rest on rows: the preview; Enter; then mod+alt+Z |
| Shell/Docking › ResetAndLayouts | drag views about, then Reset location, Layouts ›, Reset layout; each undoable |
| Shell/Docking › Touch | a long press then drag; a quick swipe scrolls the tabs |
| Shell/Folds › Folds | fold the left column (its edge strip), the right one (into the rail), a lower group (its header); rest and wake |
| Shell/Folds › BottomFold | the bottom group to one button: in the rail's foot, or a handle |
| Shell/Folds › HeaderEnd | the two orders of a header's end, one above the other (question 1) |
| Shell/Folds › Badges, LateViews | counts on tabs, rail and edge buttons; a view registered late |
| Shell/Shell › Edges, ChosenViews, Locked, ClosedInPlace, UndoLayout | edge containers; only chosen views move; locked; ✕ then Put back in each place; undo |
| struct-viewer | its rail panel: ✕ hides the view, » folds the column, the rail's button brings it back; an extension's panel drags (the only movable view); Home does not |

## Questions

1. **The header's end** (shell D2, Provisional): `fold-last` (⋯, ✕, then the fold button: what you asked for at gate 0b)
   or `close-last` (⋯, fold, ✕: as every frame had ✕ last when played)? And a group of one view: both buttons, or only
   one? **Recommended**: `fold-last`, both buttons, and the `headerEnd` option removed (one order for every app).
2. **Put back's places**: a "Put back ›" submenu at the end of every ⋯, and a Put back button in the rail's foot
   whenever anything is hidden (in the main area's top right when there is no rail), so a hidden view can always come
   back. **Recommended**: keep the submenu; show the rail's button only when a hidden view has no frame showing (the
   review's minimum), not whenever anything is hidden.
3. **Struct\*'s look**: its panel header ends ✕ » (or » ✕ by question 1); ✕ hides the panel's view (the rail's button
   brings it back), » folds the column. **Recommended**: as built.
4. **Rows that overlap Move to**: the view menu keeps Float, Dock right and the `stage-*` rows beside Move to ›
   (Struct\*'s tests use them). **Recommended**: keep Float and Dock right as the short ways (docking L5); fold the
   `stage-*` rows into Move to in slice-2, when placements land.
5. **Touch**: tabs scroll sideways (`touch-action: pan-x`) and a long press drags; checked by computed styles and
   synthetic events only. **Recommended**: you try it on a device; a finding goes to FIXES.
6. **Anything else** seen while playing: each goes to `fixes.md` (FIXES runs after this gate).

## Then

FIXES (`fixes.md`'s items), the novice pass, the measurements (the shell bundle against +8 kB, a drag's frame 0 B warm),
FINALIZE, and slice-2's plan.
