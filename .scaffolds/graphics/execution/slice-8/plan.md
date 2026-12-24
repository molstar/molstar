# Plan: slice-8

Work id `slice-8`. Small fixes a host measured and the package lacks, each a rule the code already states or implies:
the frame and the sphere raster at a fractional pixel ratio, the trackball's drag points in one unit, the pick read
at the ratio its textures were sized at, a fence that settles after a context loss, the merged paged culler's reads
ended by its destroy, a frame that never drops the paged stores while one is added, coarse sites' colour, and the
frame view's viewport documented. No design changes: each item is a bug or a doc against a rule that stands.

## The needs

| Id | Need, restated | Approach | Test (lane) |
|---|---|---|---|
| U92 | At a fractional pixel ratio (1.7) the `static-frame` viewport is fractional (`params × pixelRatio`, unrounded, where `relative-frame` rounds) and the sphere raster's visibility buffer is sized `width × height × 8` bytes from it: a fractional size, every frame "invalid storage buffer range" | `static-frame` rounded to whole device px as `relative-frame` is; the raster pass sizes its buffer from whole pixels (`ceil`), whatever view it is given | quick: the canvas viewport of a `static-frame` at ratio 1.7 whole; the pass's buffer bytes an integer for a fractional view (`gl/compute/_test`) |
| U112 | The trackball reads a drag's points as page CSS px against `viewport` (device px), the ratio put back by the rotate and pan factors; a drag keeps its last point between moves, so a pixel ratio changed under a held drag reads the next move against the old point (a turn of 60–150° for 10 px) | the points in one unit: the element's px times the input's pixel ratio (as the roll reads), the rotate and pan factors without the ratio; a pinch's pan by its centre in element px; pointer lock's centre the same | quick (jsdom): a drag across a ratio change turns as far as a drag without one, within a few degrees; a drag of an element off the page origin turns as one at the origin |
| U114 | `PickHelper.prepare` re-reads `pickRatio` from the live `graphics.pixelRatio` before the pick textures and its viewport follow a ratio change: a pick between reads past the texture (510×425 from 350×213; WebGPU an invalid command buffer) | `PickPass.pickRatio` the ratio its textures were sized at (set by `setSize` and `setPickScale`), not the live one | quick: a ratio changed, the pass not yet resized: the ratio read is the sized one, the helper's pick rectangle inside the textures |
| U105 | WebGL's `checkSync` polls a fence made before a context loss forever: `waitForGpuCommandsComplete` never settles | the poll resolves where the context is lost (nothing waits on a lost context's commands) | quick: a fake WebGL2 context lost while a fence polls: the promise settles |
| U95 | the merged paged culler's reads (`compactRecords`, `tellWants`) run on after `destroy()`, a second read submitted from a destroyed buffer | `destroy()` ends every pending read (the CULLER lane) | the lane's (Dawn or quick) |
| U94 | one frame draws without the paged stores while one is added (the labels alone), at an opacity ramp's start; a seek there draws none such | diagnose first (the CULLER lane, time-boxed); moved out with what was found if not small | the lane's |
| U19 | coarse sites (`stride` above 1) carrying elements draw the right site's colour | re-check: `ParticleSites.coarsen` samples the elements with the sites; a coarse quantized read colours by its types; a texel a site by group | none new if it holds (already covered by the target's site-colour tests) |
| U21 | `Canvas3DFrameView.viewport` says "top-left origin": it is the camera's viewport, the renderer's (WebGL: bottom-left; WebGPU: top-left) | the doc says it is `camera.viewport` as the renderer sets it, its origin the backend's | none (a doc) |

## Lanes

- **ORCH** (the orchestrator, this branch): U92, U112, U114, U105, U19, U21.
- **CULLER** (a lane agent, `lane/batch1-culler`): U95, U94; merged by the orchestrator.

## Public API

None changed. `PickPass.pickRatio` keeps its type; it reads the sized ratio (a getter's value, not its shape). The
trackball's options and the input's types are unchanged; the rotate and pan speeds keep their feel at a fixed ratio.

## Done when

Each item done with its test shown failing without its fix, or reported as already there, or moved out with its
reason; the specs true (`_spec/controls.md` for the trackball's unit); the repository's checks green on the touched
packages.

## Out of scope

The trackball's zoom by a drag (`_zoomStart`/`_zoomEnd`, read as shares of the viewport: a ratio change moves both
alike); the pick's spiral padding (in CSS px times the ratio, read once per `update`).

Re-planned 2026-12-18: U94 moved out (its cause not pinned in the lane's time box; the leads in `state.md`).
