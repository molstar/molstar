# Plan: slice-5

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-5`. Marking's edges where many objects are marked at once (G10,
[sources](../../sources/README.md#drawing)): a layer of copies marked at their atoms draws a lattice of edges between
marked neighbours; a selected copy's outline shows through its neighbours; `ghostEdgeStrength` 0 changed no pixel. This
slice is design first: a survey of the pass on Dawn, a draft with its pictures, the gate, then the lane. At the close
an edge is drawn where what is marked meets what is not (or another object, as the design decides), and edges behind
what is in front are drawn only at `ghostEdgeStrength`.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` to `slice-4` | the leak, long tasks, in place, options | the status page's table |
| `slice-5` | marking's edges | edges per object; ghost edges by their strength |

## The designs

| Design | Lanes |
|---|---|
| [marking](../../design/marking.md) by `drafts/edges.md` (written in stage 0) | EDGES |

## How this work runs

- The method's loop, filled in `loop.md` at Gate 0, with its Design lanes and Seeing it: this slice draws.
- The survey's pictures are the mock: a reference image a case, before and after, reviewed at the gate.

## Done when

- The survey's cases drawn on Dawn and recorded (images in `drafts/`), each finding explained by the pass's code.
- EDGES: the cases as the design says, on Dawn and WebGL (native GL); `ghostEdgeStrength` 0 draws no edge behind what is
  in front; the existing marking tests unchanged where the design keeps their image.
- The checks pass: the repository's and the instance's.

## Gate 0

1. **Scope**: the survey first, its draft agreed at a design gate (GATE 0b), then the lane. **Recommended**: yes.
2. **Public API**: none expected; if the draft adds a param (an edge's scope: by marker or by object), it is asked at
   GATE 0b. **Recommended**: as stated.

## Testing strategy

- Dawn (medium): `webgpu-marking-edges.test.ts` (plugin-headless): a row of touching copies, all marked; one marked
  behind its neighbours; `ghostEdgeStrength` 0, 0.3, 1. Native GL twin for the same cases. Quick: the pass's params and
  defines.

## Stages and lanes

### Stage 0: designs

- **SURVEY** (`briefs/survey.md`, strong): the cases drawn as the pass stands; the code that draws each edge found.
- The draft `drafts/edges.md` from it, with the survey's images as its mock; GATE 0b.

### Stage 1

- **EDGES** (written at GATE 0b, strong): the design built, both backends. GATE 1: the images seen, light and dark.

### Last stage

- The look in the struct viewer (a selection among many marked parts, hover over them); FINALIZE.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the marking pass's frame time | the existing pass timing on Dawn | no more than +10 % at 1080p | 1 |

## Order and parallelism

After slice-2 (`Visual.mark` and the markers' aggregates there). Alone on `canvas3d/passes/marking.ts`.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/graphics/TODO.md`, this work folder.

## Known risks

- Edges by object need an id per pixel the pass may not have (the marker image holds a marker, not an object): the
  survey says what the pass reads.
- Every app's marking changes look: the design gate sees the struct viewer's cases beside the new ones.

## Out of scope

Marking's colours and widths (`effects.md`, section 1, stands).

## Briefs to write

SURVEY written; EDGES at GATE 0b.

Re-planned 2026-12-12: no fold-back at this slice's close; its `foldback.md` records the decision alone (the author:
"i think we can skip foldbacks for this run; this is fairly routine stuff").

Gate 0 answered 2026-12-12 as recommended, questions 1–2, and GATE 0b (the survey's draft) as its recommendation, the drafts agreed: the author, 2026-12-12: "yes, continue with all the work planned here; this should not need my supervision; i will go
though it in the end"). Each answer stands for the
author's review at the end; a lane that finds a recommendation wrong records it in the findings and takes the
smaller change.

Re-planned 2026-12-13 (the author, asked whether a setting turns the new marking off: "yes, add them with defaults
off"): D1 and D2 behind `occluderEdges` and `closeGaps`, off by default, compiled in by defines; off, the shaders are
the plain edge's.

Re-planned 2026-12-13 (the author, after trying them on: "actually, make the new outlines on by default"): both
options on by default, each switchable; the Dawn off case sets them off itself.
