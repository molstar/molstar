# Marking: markers by element, an object's average and status, edges drawn by a pass

## Intent

Hover and selection mark parts of what is drawn; the marking pass (`canvas3d/passes/marking.ts`) draws an edge around
what is marked, and the scene dims or tints by the markers. A mark should cost what it marks and draw an edge a reader
can follow.

## Precedents

- Outline by an ID or mask buffer and an edge filter (screen-space selection outlines in DCC tools and engines): taken,
  a marker image and an edge pass; occluded outlines faded (`ghostEdgeStrength`).

## Decision

### Markers and their aggregates

- **A marker an element** (`tMarker`, a byte an element or an instance), with an object's `markerAverage` (the share of
  marked entries) and `markerStatus` (0 none, a bit pattern everywhere, −1 mixed) standing for the layer where they can
  (`uMarker`).
- **`Visual.mark`** (`repr/visual.ts`) applies an action by ranges, counts the marked instances by range where it has
  `markerInstanceCounts`, and takes a partial average where the action and status tell it
  (`getPartialMarkerAverage`); else it counts the layer (`getMarkersAverage`, a pass over every entry).
- **The scene's average** (`Scene.markerAverage`) gates the pass (`> 0`) and dimming (`< 1`).

### Edges

- **Edges in heights of the image** (`edgeWidth`, `effects.md`, section 1); highlight and select colors and strengths;
  `innerEdgeFactor`; `ghostEdgeStrength` the opacity of edges behind other geometry, a depth-tested pass where it is
  below 1 or dimming.

## Defaults

As built: edges 0.0019 of the image's height (2 px at 1080), highlight pink and select green at strength 1, ghost edges
at 0.3, inner edges ×1.5, transparent objects below 0.4 opacity hiding marked ones behind them, marked invisible parts
outlined. **Mock**: none (a design of what stands). **Precedent**: the editors' selection outline.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `edgeWidth` | 0.0019 | 2 px at 1080, a size of the image | CSS pixels (master's `edgeScale`) |
| `ghostEdgeStrength` | 0.3 | what is behind seen, faint | 0 (none), 1 (one pass less) |

## Rejected alternatives

- An average kept per action without the layer: right for `EveryLoci` and known statuses, wrong after mixed actions.

## Consequences

- A mark falls to a pass over the object's whole marker layer where no partial average applies and no counts are kept.
- Edges are found in the marker image: where many marked parts touch, their shared borders are edges too.

## Tensions

- An exact average against its cost: the scene needs only `> 0` and `=== 1`.

## Self-check

The claim: a mark costs what it marks. Negated: a mark costs the layer. That world explains a hover of a few slots
costing a long task on a store of millions.

## In the specs

| Decision | Where |
|---|---|
| Markers and their aggregates | marking › Markers |
| Edges | effects › 1. Params are physical |
