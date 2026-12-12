# Marking

Hover and selection mark parts of what is drawn: a marker an element, an object's aggregates standing for its layer
(`repr/visual.ts` `Visual.mark`, `geo/geometry/marker-data.ts`), edges drawn by the marking pass
([effects.md](effects.md) §1).

## 1. Markers

- **A marker an element** (`tMarker`, a byte an element or an instance); an object's `markerAverage` (the share of
  marked entries) and `markerStatus` (0 none, a bit pattern everywhere, -1 mixed) stand for the layer where they can
  (`uMarker`). Why: the scene reads only whether the average is above 0 (the pass) and whether it is 1 (dimming).
- **A mark costs what it marks**: `Visual.mark` applies an action by ranges and reads the ranges alone; it counts the
  marked instances by range where the layer has `markerInstanceCounts`.
- **The average from a count where kept**: a layer that carries `markedCount` (its marked entries) has it kept by
  `Visual.mark` (each range read before and after the action) and its average that count's share, exact; its owner keeps
  the count wherever it writes the markers otherwise. Without it, the average is the action's where it tells it, else
  counted over the layer (`getMarkersAverage`). Why: a mark of a few entries of a layer of millions is otherwise a pass
  over all of them.
- **Status from the count**: a count of 0 is status 0; a known status where the action tells it, else -1.
