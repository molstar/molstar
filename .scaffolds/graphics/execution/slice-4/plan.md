# Plan: slice-4

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-4`. Four options a host needs and the package lacks ([sources](../../sources/README.md)): a page store
placed by the representation's transform (G6), the canvas's interaction picks optional (G7), the trackball's zoom about
the pointer (G9), and a value written to one render object inside `frameStarted` drawn in that frame without forcing
the frames after (G11). One draft, [drafts/options.md](drafts/options.md), a section an item.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` to `slice-3` | the leak, long tasks, in place | the status page's table |
| `slice-4` | options | the store's transform; picks optional; zoom about the pointer; a value drawn that frame |
| `slice-5` | marking's edges | design first |

## The designs

| Design | Lanes |
|---|---|
| [page-store](../../design/page-store.md) by [drafts/options.md](drafts/options.md) O1 | PLACE |
| [interaction-picks](../../design/interaction-picks.md) by [drafts/options.md](drafts/options.md) O2 | PICKS |
| [trackball](../../design/trackball.md) by [drafts/options.md](drafts/options.md) O3 | ZOOM |
| none (the canvas's frame; a design joins if O4 changes a rule) by [drafts/options.md](drafts/options.md) O4 | FRAME |

## How this work runs

- The method's loop, filled in `loop.md` at Gate 0; the earlier slices' fold-backs applied.
- Four lanes; PLACE and ZOOM at once with either canvas lane; PICKS and FRAME one after the other (both may touch
  `canvas3d/canvas3d.ts`, at its size baseline: what they add moves code out first).

## Done when

- PLACE: `setState({ transform })` on a particle target representation drawn by a page store places the store's object
  (no position copied); its bounding sphere is the transformed one (a lattice centred 2.69 r 7.8 under a scale of 10 is
  26.9 r 78); picking and marking by slot unchanged; a quick test of the bounds and the values, a Dawn case of the drawn
  image against a list whose positions were scaled.
- PICKS: with picks off no identify runs on a move or a click (a spy on the pick helper: 0 calls) and the events still
  fire with an empty loci and no position; with them on, as today; the events carry the `PickingId` as Gate 0 answers.
- ZOOM: with `zoomAbout: 'pointer'` the world point under the pointer stays under it across a wheel tick (a quick test
  projecting it before and after, within 0.5 px), the clamps as for the target; `'target'` (default) unchanged.
- FRAME: a value written by `Canvas3D.update` inside `frameStarted` draws in that frame and no forced draw follows (a
  quick test on the canvas's frame loop with a fake clock: draws counted).
- The checks pass: the repository's and the instance's.

## Gate 0

1. **G6, no new API**: the store takes the representation's existing `State.transform` (`setState({ transform })`),
   composed in its cull, its bounds transformed. **Recommended**: yes. Alternative: a store prop `scale` (narrower; a
   second way to place an object).
2. **Public API, G7: `Canvas3dInteractionHelperParams.picking: 'on' | 'off'`** (default `'on'`); off: no identify on
   move or click, the events fire with `EmptyLoci`. **Recommended**: yes.
3. **Public API, G7: the hover and click events gain `pickingId?: PickingId`** (what the loci was made from).
   **Recommended**: yes, additive; a host with its own reading of ids then needs no second pick.
4. **Public API, G9: `TrackballControlsParams.zoomAbout: 'target' | 'pointer'`** (default `'target'`), for the wheel and
   the pinch (its centre). **Recommended**: yes. Alternative name: `zoomToPointer: boolean`.
5. **G11's rule**: an `update` made while `frameStarted` is being emitted is drawn by that frame and sets no forced
   draw; elsewhere as today. No new API. **Recommended**: yes, after FRAME's first item shows where the 3 frames go.
   Alternative: an option on `update` (`{ draw: 'this-frame' }`).

## Testing strategy

- PLACE: quick (bounds, values, a pick's slot); one Dawn case (`webgpu-paged-transform.test.ts`, plugin-headless).
- PICKS, ZOOM, FRAME: quick, jsdom where the input observer is driven; ZOOM by projecting a point before and after.

## Stages and lanes

### Stage 0: designs

- The loop filled; the draft and this plan agreed at GATE 0.

### Stage 1

- **PLACE** (`briefs/place.md`, strong): O1.
- **ZOOM** (`briefs/zoom.md`, fast): O3.
- **PICKS** (`briefs/picks.md`, fast): O2. Then **FRAME** (`briefs/frame.md`, strong): O4, its first item a trace of
  where the frames go.
- GATE 1: all merged; the zoom tried by hand in the struct viewer with a mouse wheel and a trackpad pinch.

### Last stage

- The look: zoom about the pointer, a store under a scale, picks off, in the struct viewer; FINALIZE.

## Measurements

None: no path's cost changes, except FRAME's frames counted in its test.

## Order and parallelism

PLACE after slice-3's merge (`target/paged.ts`, `target/representation.ts`). ZOOM any time. PICKS then FRAME.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/graphics/TODO.md`, this work folder.

## Known risks

- PLACE: the store's poses are written per page untransformed; the transform must reach the paged cull and every pass
  that reads poses (the sphere raster, the culler's bounds, picking's positions): the lane lists each.
- FRAME: a value written in `frameStarted` that the frame read before the write (a pass's prepare): the trace says
  where in the frame `frameStarted` runs.

## Out of scope

The input observer's wheel modifiers, pixel deltas and pinch centre (G8: core's `slice-5`); ZOOM reads the wheel as it
is and gains from G8 when it lands.

## Briefs to write

PLACE, PICKS, ZOOM, FRAME written; re-read at GATE 0.

Gate 0, question 4 answered 2026-12-12 (the author: "ok, add it as recommended"): `zoomAbout: 'target' | 'pointer'`,
default `'target'`, optional (callers that set nothing keep today's zoom); the other questions open.

Re-planned 2026-12-12: no fold-back at this slice's close; its `foldback.md` records the decision alone (the author:
"i think we can skip foldbacks for this run; this is fairly routine stuff").

Gate 0 answered 2026-12-12 as recommended, questions 1–5 (question 4 answered before), the drafts agreed: the author, 2026-12-12: "yes, continue with all the work planned here; this should not need my supervision; i will go
though it in the end"). Each answer stands for the
author's review at the end; a lane that finds a recommendation wrong records it in the findings and takes the
smaller change.
