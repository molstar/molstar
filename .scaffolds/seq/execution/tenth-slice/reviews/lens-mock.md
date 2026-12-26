# Seq* lens mock: notes

Stories (`packages/seq/storybook/src/_stories/mocks/`, title `Mocks/Lens`): Over A Band, Over A Ring, Over A Foreign Strip. A lens is a real `SeqViewer`. Screenshots: `lens-shots/` (`v2-*` this iteration).

## Recommendation

1. One lens follows; pinning hands over the live viewer and makes a new one to follow.
2. The lens chooses nothing: place, tracks, steady px and size come from the application.
3. **With a strip: pins should float.** Stacked pins line up for comparing, but each takes 163 px, moves the page and pushes the following strip away from the band; after two it is off the screen. Floating keeps all still, at the cost of two thirds of the pin's window (99 residues to 31).
4. On a ring: beside. A popover hides much of it.
5. The lens is handed a place (`system, position, length, positions per px, picture`) and knows no overview.
6. No "Pinned" button: a grip, a number and a close button say it. Pressable parts are product Buttons with a fill at rest; range, name, number and key hint are plain.
7. Pins' marks are neutral with numbers. In the accent they looked like the selection.

## Figures

JS time a frame while following: every viewer's `draw` plus the handler and the placement; no raster or GPU. Dev build, band 1,200 px, synthetic sweep, All tracks, steady 0. The pane was hidden, so frames came from a 16 ms timer: late frames were not measured. Two runs, another lane working beside.

| residues | pins | median ms | p95 ms |
|---|---|---|---|
| 137 | 0 | 0.5 | 0.7–1.3 |
| 400 | 0 | 0.5–0.6 | 0.7 |
| 2,000 | 0 | 0.5–0.6 | 0.8–1.5 |
| 2,000 | 1 | 0.6–0.8 | 0.8–2.0 |
| 2,000 | 4 | 0.4–0.6 | 0.6–0.8 |
| 35,000 | 0 | 0.6 | 0.7–1.7 |
| 35,000 | 1 | 0.6 | 0.8–1.9 |
| 35,000 | 4 | 0.5 | 0.8–1.8 |

Pins were spread out: one away from the pointer draws nothing. Four pins on one range were not measured. A new lens: 0.5–2.0 ms to construct, 3.5–7 ms to its first picture, up to 11 on a fresh page. Handover: same canvas, no blank frame in ten, no movement (four pins).

Each lens has its own store: the same arrays, opened again; files share one reader but are parsed per viewer.

## Library bugs met (first iteration)

- A linear section of a circular sequence over the origin draws no ruler or letters past it: `AxisTransform.cell` (`core/src/render/axis.ts:244`) takes a position's first piece. Worked round.
- Letters past the origin are not read: `mergeNear` (`core/src/render/layer-data.ts:166`) gets display order from `letters.ts:354`, `:360`. **Plasmid lens blank there.**

## API gaps

New:

- Nothing says that a section's window or scale moved on screen, nor where a range is in px: marks compare `placementOf(section).strips.axes[0]` after every `drawn`.
- A highlight has no number and cannot be pointed at, so the marks are the page's elements over the canvas. A ring has none: its pins' extents are highlights, lit from the lens only.
- `linkHost` sends changes only: a viewer joined later must be given the present hover and selection.
- `resize` keeps the scale, so a window for the new width must be set after it.

Before:

- No viewer over another's store: `viewer/src/viewer.ts:281`, `models/store.ts:116`.
- "At its fit" is private (`models/view.ts:263`).
- A hand's move and `setRange` look the same (`models/view.ts:307`).
- `setRange` before a new spec's section has its length does not hold.
- Value and colour domains cannot be given to another viewer (`render/values.ts:785`, `render/channels.ts:185`).
- Whether a system has letters is unknown before its data is read.
- `linkHost`'s hover owner is private (`link-host.ts:105`).
- Every viewer is `role="application"` "Sequence view" with an announcer (`mount.ts:37`, `:38`, `:72`): with pins, a selection may be said many times.
- No helper for a picture from a spec; a `views` node without an id fails silently.
- The hover card's port carries rows only (`hover-card.ts:111`).

## In use

Good: pin and go on; marks and lens lighting together; overlapping ranges read by number.

Bad: right after pinning, the new lens shows the same residues beside the pin until the pointer moves. With pins on both sides the follower goes far from the band. A popover above covers what is there. Closing with Esc takes precedence over the lens's own Esc.

Not done: moving a pin by keyboard, touch, screen readers, narrow pages; "Zoom here" on the ring and foreign strip. Moves were automated: untested under a real hand.

## The column of values (added after the notes above)

"Values" on each page: None, Plain, Custom (it starts on Custom, only to be seen). A cell a track, level with it. The code is `value-column.tsx`; the two custom
columns are under 25 lines each. The band's says residues, the ring's bases: the first try had the ring say "Thr" for a T, so cells are the
application's, never the library's guess. Tried in light and dark, popover and strip, follower and pin, the ring over its origin. Past the origin the
lens has no letter to say (the known gap, BACK's line).
