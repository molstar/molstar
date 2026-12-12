# Draft: a mark of the page store by its marked count

For [marking](../../../design/marking.md) and [page-store](../../../design/page-store.md); folded into them when agreed.

## M1: the average from a count

A marker layer may carry the count of its marked entries (`markedCount`, an optional value beside
`markerInstanceCounts`). Where it does, `Visual.mark` (`repr/visual.ts:195–331`) keeps it by the ranges it applies (the
entries marked in a range read before and after the action, as `addMarkerInstanceCounts` does for instances) and takes
the average as `markedCount / count`, never `getMarkersAverage` (`:313`). Why: a hover marks and clears a few entries of
a layer of millions; the only pass over all of them was the average, and the scene reads only whether it is above 0 and
whether it is 1 (`Scene.markerAverage`, `draw-table.ts` `MarkerAny`, `MarkerFull`).

## M2: the store keeps its count

The page store's `markValues` (`target/paged.ts:283–289`) carry `markedCount`, 0 when its markers are cleared
(`:801–805`), adjusted by the ranges it clears when pages are written while marked (`:806–812`: the range read before the
fill, the average from the count), by a template's marks (`:1107–1110`) and by every other writer of its markers.

## M3: an exact average

The count is exact, so the average is: `markerStatus` 0 at a count of 0, a known status where the action tells it as
before. A seeded sweep compares average and status with the earlier code's (`getMarkersAverage` over the layer after
each action) as its oracle until the next close.

## Tests

- Quick: a mark of 4 slots reads the same number of entries on stores of N and 2N slots; the oracle sweep (200 seeded
  actions: highlight, select, toggle, clear, every loci, ranges overlapping marked ones, pages written while marked).
- Heavy: `itWithin` a hover's mark and clear on a 2 M-slot store.
