# Draft: marking's edges close where marked parts nearly touch, and run where an unmarked occluder crosses a mark

For [marking](../../../design/marking.md), its section Edges; folded into it when agreed. From the survey
([briefs/survey.md](../briefs/survey.md)).

## The survey

The cases drawn on Dawn by `webgpu-marking-edges.test.ts` (plugin-headless, medium), a sphere an object, impostor
spheres, orthographic, the images written where `MOLSTAR_MARKING_EDGES_OUT` names a folder:

| Case | Image | What is drawn |
|---|---|---|
| (a) a row of five touching spheres, all selected | `a-row-all-selected` | one outline around the row; no edge between the spheres |
| (a') the same, the four around the middle highlighted | `a-row-highlight-around-selected` | one outline, its colour by the part it lies on; no edge at the highlight / select seams |
| (b, c) a selected sphere behind two unmarked ones, `ghostEdgeStrength` 0, 0.3, 1 | `c-behind-selected-ghost-*` | 0: the visible part filled, its own silhouette edged, **no edge where the occluders cross it**; 0.3: the hidden silhouette faint; 1: the whole silhouette at full strength, the hidden part tinted |
| (d) the row, three selected, dimmed | `d-row-three-selected-dimmed` | the unmarked two dimmed; the selected three outlined as one |
| (e) case (b) with the occluders highlighted | `e-behind-selected-front-highlighted-ghost-*` | no edge between the marked neighbours; no outline through them |
| (f) three selected spheres, gaps of about 1 and 4 pixels | `f-gaps-selected` | each sphere outlined: the 1-pixel gap a solid line of edge, two edges merged |
| (c) under `multiSample` off, on, temporal, dimming 0 and 0.6 | `v-*` | `ghostEdgeStrength` 0 against 0.3 differs by 260–308 pixels in every variant |

### The code behind each edge

| Edge | Code |
|---|---|
| any edge | the overlay's `getEdge` (`gl/webgl/shader/marking/overlay.frag.ts:73–97`, `gl/webgpu/shader/marking.wgsl.ts:183–211`): four mask reads `uEdgeScale` texels apart; an edge where the **coverage** (red, 0 where marked) differs across them, nothing else |
| the outline around a group of marked parts, none between them | the mask pass draws marked fragments only, depth tested among themselves (`renderer.ts` `renderMarkingMask`, `pass-draws.ts` `markingMask`; the fragment's `marking_output_wgsl`, `chunks/output.wgsl.ts`): marked neighbours are one region of coverage 1 |
| no edge at a highlight / select seam | the kind (blue) only colours an edge; it makes none |
| a hidden silhouette at `ghostEdgeStrength` | the mask's green (hidden behind the marking depth, `marking_output_wgsl`); `overlay.frag.ts:180`, `marking.wgsl.ts:312`; the depth test on below 1 or dimming (`marking.ts:549`) |
| no edge where an unmarked occluder crosses a mark | the marked fragments behind it are in the mask (coverage 1, hidden): coverage does not change there, so `getEdge` finds nothing; the hidden flag changes and is read for the fill alone |
| an edge along each side of a narrow gap | the gap is coverage 0 between two regions of 1: each side's band (`uEdgeScale` texels either side of the boundary) reaches across it and they merge |

### Against the need

The need (G10): an edge where a marked object meets the unmarked, not between marked neighbours; an outline seen through
what is in front only by `ghostEdgeStrength`. On these cases `ghostEdgeStrength` holds (0 draws no hidden edge, in
every multi-sample and dimming variant) and touching marked neighbours share no edge. Two shortfalls show:

1. **Where an unmarked occluder crosses a marked part there is no edge**: the visible part of a partly hidden mark is
   outlined along its own silhouette only, open where the occluder cuts it (case c at 0).
2. **Marked parts a pixel or two apart are edged on both sides of the gap**, the two edges one solid line (case f): in a
   layer of many small marked parts, a lattice of lines between them.

The measured "an outline through neighbours that `ghostEdgeStrength` 0 does not change" did not appear in these cases
(separate objects, impostors, every multi-sample mode, dimming): an outline through marked neighbours is not drawn by
this pass (case e). Where it is seen, it is from a part these cases do not hold (the same part drawn twice, a second
representation over it): to be found by the look in the struct viewer, the last stage.

## Intent

A mark reads as a region with one closed outline: closed where something unmarked hides part of it, not doubled where
marked parts nearly touch.

## Precedents

- Outline by an ID or mask buffer and an edge filter (screen-space selection outlines): taken, edges where the mask
  changes, and where the selected object's visible part ends at an occluder (an editor outlines what is seen of a
  selection, a hidden part through what is in front only as an x-ray option); not taken, an edge per object id (the
  mask holds a marker, not an object: a pass of its own).
- Morphological closing of a mask before its edge (image processing, a gap narrower than the structuring element
  filled): taken, with a reach of the edge's own width, along the two axes the edge is read on, at the edge's samples.

## Decision

### D1: an edge where an unmarked occluder crosses a mark

`getEdge` reads, besides the coverage, the **hidden** share of each sample (the mask's green, recovered from the
coverage as the fill does): where two opposite samples are both marked and one is hidden and the other not, that is an
edge, of the visible sample's kind and fog, at full strength (not `ghostEdgeStrength`: it bounds what is seen). Its
inner side (the visible mark) is the inner edge (`innerEdgeFactor`), its outer side lies on the occluder. Without the
depth test (`ghostEdgeStrength` 1, no dimming) every marked texel reads hidden and none is drawn: the whole silhouette
is seen, as today. Why: the outline of what is seen of a mark is closed; the hidden part is still shown by
`ghostEdgeStrength` alone.

### D2: gaps narrower than the edge close

Each of the four samples' coverage is closed before the edge is read: a sample counts as marked where marked coverage
(half covered counts) lies within two `uEdgeScale` steps on both sides of it, along either axis. A gap narrower than
about the edge's width draws no edge; the outline goes around the closed region; a wider gap keeps an edge on each side.
The closing is read only where the raw coverage differs across the samples (eight reads a sample there, none
elsewhere). The fill is not closed (the gap stays the scene's). Why: two edges across a gap narrower than one merge into
a line that reads as a lattice between marked parts, not as a boundary of either. A closing along the sample's own axis
alone (two reads an axis) was tried first: the mask's antialiased silhouettes are half covered, and the gap's ends and
the perpendicular axis kept the line.

### D3: what stays

`ghostEdgeStrength`, the depth test's switch (`marking.ts`, below 1 or dimming), the widths, colours and strengths
(effects.md section 1), the kinds' resolution: as they stand. No param: both are the edge's rule, for every caller.

## Defaults

As D1 and D2, no setting. **Mock**: the survey's images (above), before; the lane's images of the same cases, after,
seen at GATE 1, light and dark. **Precedent**: the editors' selection outline.

## Configuration

None added.

| Item | Default | Why | Alternatives |
|---|---|---|---|
| (none) | | | a closing reach as a param: not taken, one rule reads the same everywhere |

## Rejected alternatives

- **Edges by object** (an id an object in the mask): a seam between two marked objects is no boundary of the mark, and
  the mask's channels are full (coverage, hidden and opacity, kind, fog); a target and a pass more.
- **A wider closing** (a reach of several edges): fills real gaps between separate marks; more reads a pixel.
- **The occluder edge at `ghostEdgeStrength`**: leaves the visible mark open at 0, the need's case.

## Consequences

- The marking overlay (WebGL and WebGPU) reads up to 32 more mask texels at a pixel whose samples straddle a
  boundary (the closing), none elsewhere, and the hidden share of the four it reads; the frame time of the marking pass
  within the plan's budget (to be measured).
- Images change where a mark is crossed by an unmarked occluder (an edge more) and where marked parts are within an edge
  of each other (edges less); the existing marking tests' cases (overlapping grids) keep their images up to notches
  between spheres on the outline.
- The design's consequence "where many marked parts touch, their shared borders are edges too" is replaced: touching
  parts share no edge; parts nearer than an edge's width share none.
- An unmarked part thinner than the edge's width between two marked ones at the same depth is not outlined: a tension.

## Tensions

- Closing against thin unmarked parts: a gap is closed whatever fills it; settled for the gap (the need), carried for
  the thin part.

## Self-check

The claim: a mark's outline is closed and single. Negated: the outline is open where hidden and doubled where marks
nearly touch. That world is the survey's cases c at 0 and f. D1 closes the first; D2 the second within an edge's width;
wider gaps keep two edges, by design.

## In the specs

| Decision | Where |
|---|---|
| D1, D2, D3 | marking › Edges |
