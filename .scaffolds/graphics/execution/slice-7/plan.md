# Plan: slice-7

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-7`. The canvas, its images and its helpers say and do what their settings read as: an overlay that
draws nothing costs nothing (G12), an image is cut where the canvas is (G13), an opaque image is opaque (G14), the
scale line's unit is a setting (G15), a cylinder of no length adds nothing (G16), a headless image's camera and marking
are the canvas's or said (G17) ([sources](../../sources/README.md)).

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` to `slice-5` | the leak, long tasks, in place, options, edges | the status page's table |
| `slice-6` (parked) | unstated rules | the transform in named parts; a counted marker layer; the store's update decided apart |
| `slice-7` | the canvas as its settings say | G12–G17 |
| the volumes' work | slices and surfaces | G22–G24, drawn from the texture, a thickness, a worker |
| the clips' work | clip objects whole | G25, G26 |
| the page store's work | members, poses and levels | G18, G27–G35, after `slice-6`'s Gate 0 |

## The designs

| Design | Lanes |
|---|---|
| none yet: `design/canvas-images.md`, the canvas and its images as they stand, with these rules; drafted by the lane, agreed at GATE 0 | CANVAS |

## How this work runs

- **A lane is an area, not an item**: one agent holds the files its items share, takes them in the order below with a
  commit each, and is resumed for the area's next work while warm. Why: the items read the same code, and an agent an
  item would read it again each time.
- **At most three lanes at once** across the packages, wide runs one at a time (the loop's Measuring).
- The lane is reviewed whole, once, by a fresh agent; each new test is shown failing on the item's parent.
- **CANVAS is one lane**: the frame's passes, the image pass, the helpers and the headless screenshot are one path from
  a camera to pixels. The same agent takes the volumes' and the clips' works after it (`passes/`, the image geometry and
  the shaders' clip chunk are read here first).
- **The page store is another lane's**: its context (the store, the cull, the levels, the raster) shares no file with
  this one.

## Done when

- G12: with an overlay object that draws nothing, a frame runs neither the overlay's pass nor the transparent-depth pass
  (a quick test of the pass plan); with one that draws, as today.
- G13: an image taken under a fixed clip is cut as the canvas (one Dawn case).
- G14: an image at alpha 1 with no transparent texel draws in the opaque pass; one with any, or below alpha 1, as today.
- G15: `unit: 'auto' | 'angstrom' | 'nanometer'` on the scale line, `auto` as today (quick, `formatLength`).
- G16: `addCylinder` of equal points adds no vertex and warns nothing (quick).
- G17: `defaultCanvas3DParams` says its camera in its comment and spec; the screenshot's image pass takes the canvas's
  marking (a headless case: a marked structure's image differs from the unmarked).
- `_spec/` says each rule; the checks pass.

## Gate 0

1. **Public API, G15: a param `unit` on `ScaleLineParams`**, `auto` by default. **Recommended**: yes, additive.
2. **G14's rule**: opaque where the alpha is 1 and the geometry says its texels are opaque (a field the slice sets).
   **Recommended**: yes; never read from the texels.
3. **G13**: the fixed clip copied to the image pass's camera, or put into the camera's snapshot. **Recommended**: copied;
   in a snapshot it would be saved and restored with every state.
4. **G17, the defaults**: the orthographic camera kept and said, or perspective as the canvas's. **Recommended**: kept and
   said: a change alters every headless image taken by default.
5. **G17, the marking on by the canvas's setting**: it changes headless images of marked scenes. **Recommended**: yes, as
   the viewport's screenshot does; a changelog line.

## Testing strategy

- Quick for G12, G14 to G16. One Dawn or headless case each for G13 and G17.

## Stages and lanes

### Stage 0

- The loop filled; the design's draft; GATE 0.

### Stage 1

- **CANVAS** (`briefs/canvas.md`, strong): G16, G15, G12, G14, G13, G17, the smallest first. GATE 1: the workspace's
  quick lane, the Dawn cases, the images read.

### Last stage

- FINALIZE.

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| a frame of a transparent scene with an empty overlay object | the pass plan, by count | no pass more than without the object | 1 |

## Order and parallelism

CANVAS beside READERS and the ui lane: no file shared. Not beside a lane of `slice-6`, whose TRANSFORM reads
`canvas3d/`.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`, the package's
`TODO.md`, this work folder.

## Known risks

- G12: an overlay's count decided before its objects' visibility is synced would drop a frame of a gizmo: decided where
  the scene's draw lists are.
- G14: an image drawn opaque writes depth, so what lies behind it is hidden from the transparent passes.

## Out of scope

G18 to G35.

## Briefs to write

CANVAS, after GATE 0.

Re-planned 2026-12-14: one pull request for this work and its siblings in the other scaffolds (the author, 2026-12-14: "ok, i am thinking we leave STORE and "clip unions and handles" for later and we do rest in a
single PR?"). The volumes'
work (G22–G24) joins this one as its Stage 2, by CANVAS resumed, a draft first, with a worker's entry in the app build;
the page store's (G18, G27–G35) and the clips' (G25, G26) are later works. The design's draft is CANVAS' first item.

Gate 0 answered 2026-12-14. Gate 0 taken as recommended on every question, on the author's "ok" to starting with the recommended answers; each answer
stands for the author's review of the pull request, and a lane that finds one wrong says so in the findings and takes
the smaller change.
