# Draft: a small ring beside the linear section it leads (amends layouts)

Amends [layouts](../../../design/layouts.md) ("The view stacks its sections"): a section may lie beside the one it
leads. Need S7 ([inventory](inventory.md)).

## Intent

A host shows a whole genome's ring and the region it looks at in one short band: a small ring at the band's height,
to the left of the linear section that follows its window, the tracks to its right. The ring says where the region is
in the whole; a press or a drag on it moves the region.

## Precedents

- SnapGene's and Benchling's plasmid maps beside a linear map of one region: taken, a circular overview with the
  region's arc marked beside the linear detail.
- Genome browsers' chromosome ideogram above the tracks, its red box the region: taken, the overview inline with the
  tracks and its box moved by a press or a drag; not taken, a second row of height (the ring lies beside, not above).

## Decision

- **B1. A section beside its follower** (`section.beside?: 'start'`, a rings section whose `follow` names the linear
  section that follows it, or which that section follows): laid out at the start of its follower's band (its left in a
  left-to-right view), its diameter the follower's height (`height: 'follower'`), the follower's tracks to its right.
  Neither title nor labels are drawn (`center: 'none'`, `labels: 'none'`) unless the section says so. Other sections
  stack as built.
- **B2. Its window an arc a press or a drag moves**: the ring's window (`rings.window: 'followed'`) drawn as an arc on
  the ring; a press on the ring's band (not only its rim) centres the window there, a drag on the arc pans it, its ends
  resize it, as the `window` behavior does for a ring's rim; the keyboard as the window's (the focused window's arrows).
- **B3. The hit and the geometry**: the beside ring's placement and hit-testing are the rings layout's (its `at` and
  `blockAt`), offset into the follower's band; the follower's label column starts after the ring.

## Defaults

The ring at the follower's height (a band of 72 px: a 72 px ring), a 4 px gap, its window arc in the accent, its blocks
in their colours; no title, no labels, the genome's name in the hole only when the section sets `center: 'title'`.
**Mock**: `Design/Mocks/Ring beside its region` (a fake genome of 24 blocks; a linear section of three tracks following
it; a press and a drag on the ring), played at GATE 1, deleted by BESIDE's merge. **Precedent**: SnapGene's map pair.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `section.beside` | none (stacked) | the view as built | `start` |
| a beside ring's height | the follower's | one band | px |

## Rejected alternatives

- The host drawing the small ring itself from the genome's numbers: it copies the angle map and the window's gestures.
- A ring above the tracks: a second row of height in a short band.

## Consequences

- The tracks layout places a beside section in its follower's band; the view's stacking skips it.
- The language gains `section.beside` and `height: 'follower'` (a minor version, `0.12.0`, with FOLD's field).

## Tensions

- A press that centres the window against a press that selects: on the beside ring a press moves the window (it is a
  navigator there); selection is the linear section's.

## In the specs

| Decision | Where |
|---|---|
| B1, B3 | core › Section layouts; core › Rings layout |
| B2 | viewer › Behaviors |
