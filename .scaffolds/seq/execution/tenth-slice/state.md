# State: the tenth slice   (updated 2026-12-24)

Branch: `struct-polish-261224`

## Where it stands

Stage 1, the way back: built, reviewed, tried in the app; not committed. The lens agreed on its mock ([drafts/lens.md](drafts/lens.md)): "otherwise
looks good and we can build this" (the author, 2026-12-24), the window's size configurable.

SEAM, LENS-VIEW, LENS-PLACES and VALUES: built, reviewed, played in the storybook (Features/Lens); not committed. A move takes about 0.1 ms
without its canvas and makes 15 kB, 23 with values.

## In progress

LENS-BAND: done, tried on 1TUP; its footer in author numbering is being fixed.

## Next

1. The lane's result reviewed and tried in the app; a lens over a circular origin tried by eye.
2. The struct side's SEQ-TRACKS.

## Blocked

Nothing.
