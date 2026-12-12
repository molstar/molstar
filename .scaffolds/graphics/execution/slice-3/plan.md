# Plan: slice-3

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-3`. Two independent improvements, two lanes at once. **TARGETS** (G4 with M1,
[sources](../../sources/README.md#changes-in-place)): a live target id given another geometry today resets the whole
page store, and a slot list whose pages were given other targets (`ParticleList.withTargets`) reports every such page
removed and added; at the close the changed members' geometries are replaced in place and the pages stay. **TEXT** (G5,
[sources](../../sources/README.md#drawing)): text sized in screen pixels on WebGL and WebGPU, as meshes already can.
Drafts: [drafts/targets-in-place.md](drafts/targets-in-place.md), [drafts/text-screen-size.md](drafts/text-screen-size.md).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1`, `slice-2` | the leak, long tasks | the status page's table |
| `slice-3` | in place | a target's geometry replaced in place; text in screen pixels |
| `slice-4`, `slice-5` | options, edges | the status page's table |

## The designs

| Design | Lanes |
|---|---|
| [page-store](../../design/page-store.md) by [drafts/targets-in-place.md](drafts/targets-in-place.md) | TARGETS |
| [text](../../design/text.md) by [drafts/text-screen-size.md](drafts/text-screen-size.md) | TEXT |

## How this work runs

- The method's loop, filled in `loop.md` at Gate 0; the earlier slices' fold-backs applied. Two lanes at once, no file
  shared.
- TARGETS changes `@molstar/model` (no scaffold of its own): `packages/model/_spec/` and the root rules hold there; the
  model's change lands first in the lane, its own commit and test.

## Done when

- TARGETS: `ParticleSlots.create` reports a page rebuilt by `withTargets` (the same particles, the same line of moves,
  an identity move) as `retargeted`, neither added nor removed (a model test); the page store given a list whose known
  target ids map to other `ParticleTarget`s keeps its store and object, replaces those members' geometries
  (`Merged.replaceGeometry`) and writes no page (a graphics test counting pages written and resets: 0); a changed
  target the store would no longer draw (its geometry choice not the store's) still resets.
- TEXT: `Text.Params.screenSize` (CSS pixels a unit, 0 world units) drawn on both backends; a Dawn case and a native GL
  case: a label at two camera distances keeps its height in pixels (±1 px), and at `screenSize` 0 halves at twice the
  distance; the object's bounds and the overlay's depth range account for it.
- The checks pass: the repository's and the instance's.

## Gate 0

1. **Public API, `@molstar/model`: `ParticlePagesChange` gains `retargeted: readonly ParticlePage[]`** (pages whose
   particles and poses are the same and whose `targetMapping` alone changed). **Recommended**: yes. Alternative: such
   pages counted as `posed` (no new field; the store then writes them again, still no reset).
2. **G4's rule**: a changed `ParticleTarget` of a known id replaces that member in place where the store still draws it
   by its own geometry; else the store resets as today. **Recommended**: yes.
3. **Public API, `@molstar/graphics`: `Text.Params.screenSize`**, the same name, unit and meaning as `Mesh.Params.screenSize`
   (CSS pixels a unit, 0 world units), not hidden (a label's size is a person's setting). **Recommended**: yes.
   Alternative: hidden, as the mesh's is.
4. **The text's bounds when screen-sized**: its bounding sphere grown to the largest it reaches within the camera's
   range, or the object exempt from culling. **Recommended**: the overlay's way (`overlay-helper.ts`'s depth range by
   `uScreenSize`) for the overlay layer, and in the scene the sphere grown by the size at the camera's near distance,
   measured at GATE 1.

## Testing strategy

- TARGETS: model, quick (`particle-slots.test.ts`: a page by `withTargets` retargeted; by `withPoses` posed; new
  particles added); graphics, quick (`target-paged-retarget.test.ts`: counts of pages written, members filled,
  `replaceGeometry` calls, the object's identity kept).
- TEXT: quick, the values and both shaders' code (the GLSL program and the WGSL module compile in the existing shader
  tests); one Dawn case (`webgpu-text-screen-size.test.ts`, plugin-headless) and one native GL case drawing a label
  at two distances.

## Stages and lanes

### Stage 0: designs

- The loop filled; both drafts and this plan agreed at GATE 0.

### Stage 1

- **TARGETS** (`briefs/targets.md`, strong): T1 the model's `retargeted`; T2 the store replaces in place.
- **TEXT** (`briefs/text.md`, strong): X1 the param and values; X2 both shaders; X3 bounds; X4 the drawing cases.
- GATE 1: both merged; the drawing cases seen (their images in the findings row).

### Last stage

- The measurements; a look at a label at three zooms in the struct viewer (light and dark); FINALIZE.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| a target changed on a store of 2 M particles | `target-paged-retarget.test.ts` (quick counts; heavy `itWithin`) | 0 pages written; under 50 ms a changed target | 1 |

## Order and parallelism

TARGETS and TEXT at once. TARGETS after slice-2's merge (`target/paged.ts`).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`,
`packages/graphics/TODO.md`, `packages/model/TODO.md`, this work folder.

## Known risks

- A member's records hold values made from the old target beyond its geometry (sizes by element, site colors): T2 fills
  the whole record as a slot given another target does (`fillMergeRecord`), not the geometry alone.
- A changed target's reach changes the object's bounds (`reaches`): recomputed for the members changed.
- Screen-sized text and picking: the pick pass draws the same quad; the drawing case picks it once.

## Out of scope

A target's geometry changed without a new `ParticleTarget` object (a mutation in place: not supported, by the package's
identity rule).

## Briefs to write

TARGETS and TEXT written; re-read at GATE 0.

Re-planned 2026-12-12: no fold-back at this slice's close; its `foldback.md` records the decision alone (the author:
"i think we can skip foldbacks for this run; this is fairly routine stuff").

Re-planned 2026-12-12: T1 (M1, the slot list's `retargeted` pages) and Gate 0 question 1 moved to the model
scaffold's `slice-1` (the author: "maybe let's add scaffold for model too? so we can track the changes there"); TARGETS
builds T2 alone, after that slice's merge, and reads `retargeted` there.

Gate 0 answered 2026-12-12 as recommended, questions 2–4 (question 1 moved to the model scaffold's `slice-1`, answered there), the drafts agreed: the author, 2026-12-12: "yes, continue with all the work planned here; this should not need my supervision; i will go
though it in the end"). Each answer stands for the
author's review at the end; a lane that finds a recommendation wrong records it in the findings and takes the
smaller change.
