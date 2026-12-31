---
title: Driving the canvas from a host
description: 'Draw a Mol* canvas from your own loop, follow its frames, place HTML over it, and hide what the molecule covers.'
---

A page that draws next to Mol\*, such as HTML labels, annotations or its own WebGL or WebGPU content, needs to know when
a frame is drawn, with which camera, and what the molecule covers. `Canvas3D` gives that through a few calls and two
events. For drawing into Mol\*'s frames, see [Composition with a host renderer](/docs/v6/graphics/composition/).

<!-- prettier-ignore-start -->
:::caution[Work in progress]
v6 is in development: the APIs on this page may change between pre-releases.
:::
<!-- prettier-ignore-end -->

## Driving the loop

By default the plugin's animation loop ticks the canvas every display frame, and the canvas draws when something
changed. A host with a loop of its own, for example one that draws other content in the same frame, ticks and draws the
canvas itself:

```ts
import { now } from '@molstar/core/util/now';

let scheduled = false;
function schedule() {
  if (scheduled) return;
  scheduled = true;
  requestAnimationFrame(onAnimationFrame);
}
function onAnimationFrame() {
  scheduled = false;
  canvas3d.tick(now(), { manualDraw: true }); // input, camera, animations, the scene: no draw
  canvas3d.renderView(); // the frame, where one is due, and the interaction's picks
  // ... the host's own drawing
  if (!canvas3d.isIdle) schedule(); // a tick more after the last frame: it finds nothing to do, the canvas idle
}
canvas3d.wake.subscribe(schedule); // asleep while idle, woken by what gives the next tick work
schedule();
```

- `renderView()` draws a frame where one is due and returns whether it drew. `renderView({ force: true })` draws in any
  case. With illumination it never leaves a frame out because the GPU is behind, as the canvas's own loop does (`tick`'s
  `mayWait`): send no more than the GPU ends, or what a user does shows late. Inside a host's frame scope
  (`GraphicsContext.beginFrame`) it records into that scope.
- `wantsFrames` says whether the canvas needs further ticks without a change from outside, as of now: a frame to draw
  (the camera moving, an animation, a hover), an image still accumulating (temporal multi-sampling, illumination) or
  work a tick completes.
- `isIdle` is true after a tick that found nothing to do, also under `manualDraw`. `wake` fires once after an idle tick
  when something gives the next tick work: input, a draw requested, a scene, camera or props change. A loop stops asking
  for frames once idle and starts again on `wake`. Stopping on `wantsFrames` false instead would stop on the tick before
  the last frame was drawn, which is not idle: `wake` would never fire.
- `accumulation` is the progress of an image drawn over frames, `{ done, total }`, or undefined where none accumulates.

Code that changes the scene or the camera by other means than this API calls `requestDraw()`.

## Several views in one frame

Canvases on one context (`Canvas3D.create` on a shared `Canvas3DContext`) are views of their own: each has its camera,
props, effects and output, and accumulates apart. A host draws them in one frame scope, each into a texture of its own
(`setOutput` with `graphics.wrapTarget`):

```ts
const t = now();
graphics.beginFrame();
try {
  for (const view of views) {
    view.tick(t, { manualDraw: true });
    view.renderView({ force: true });
  }
} finally {
  graphics.endFrame(); // also after an error: a scope left open makes the next beginFrame throw
}
```

## A frame composed of the parts

`renderView({ plan })` draws a frame the host composes of the draw pass's parts in place of the default one. The parts,
in the default's order:

```ts
const plan: ViewPlan = (b, view, props, draw) => {
  const spec = draw.planFrame(view, props); // what follows the scene: the chain, the overlay, marking, the output
  const target = draw.planScene(b, view, spec, props); // the scene, composed (SSAO, outlines, ...), its products
  draw.planHelpers(b, view, spec, target); // the helpers, the overlay where no image effect draws
  const image = draw.planOutput(b, view, spec, props); // the effects, the finished image
  draw.planAfterChain(b, view, image); // the host's 'afterChain' layer over it
  draw.presentMarking(b, view, spec, props, image); // the highlight, into the output
};
canvas3d.renderView({ force: true, plan });
```

Such a frame is drawn whole: multi-sampling and illumination, which accumulate over the default frame, are not drawn by
it. The plan is called once per eye in stereo.

## Frame events

`frameStarted` fires before a frame records its passes, `frameDrawn` after. Both pass a `Canvas3DFrame`:

| Field        | What                                                                                                                                                                           |
| ------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `kind`       | `'scene'`: the scene drawn; `'marking'`: the highlight drawn again over the last scene frame (a hover); `'output'`: the output effects drawn again over it (a live background) |
| `frameId`    | the scene frame's number; a marking or output redraw has the number of the frame it is over                                                                                    |
| `time`       | the time of the tick                                                                                                                                                           |
| `views`      | one view, or the two eyes' in stereo: `viewport`, `view`, `projection`, `projectionView`, `near`, `far`, `orthographic`                                                        |
| `pixelRatio` | drawing buffer pixels per CSS pixel                                                                                                                                            |
| `output`     | `'drawing-buffer'`, or the target frames are drawn into (`Canvas3D.setOutput`)                                                                                                 |
| `products`   | in `frameDrawn` only: what the frame drew (its colour, depths, SSAO), with encodings and generations                                                                           |

The views' cameras are the frame's without the samples' jitter: content placed with them stays still while an image
accumulates. The viewport is in drawing buffer pixels with a top-left origin.

The frame object is filled anew for every frame and is valid in the callback only: copy what you keep. `frameDrawn`
fires once the frame is recorded, not once the GPU has finished it (`GraphicsContext.waitForGpuCommandsComplete` waits
for that).

## Placing HTML over the canvas

Project the anchor with the frame's own view, then divide by the pixel ratio for CSS pixels:

```ts
import { cameraProject } from '@molstar/graphics/canvas3d/camera/util';

const win = Vec4();
canvas3d.frameDrawn.subscribe((frame) => {
  if (frame.kind !== 'scene') return;
  const view = frame.views[0];
  cameraProject(win, anchor, view.viewport, view.projectionView);
  label.style.transform = `translate(${win[0] / frame.pixelRatio}px, ${win[1] / frame.pixelRatio}px)`;
  label.style.display = win[3] > 0 ? '' : 'none'; // behind the camera
});
```

## Hiding what the molecule covers

`queryDepth(points)` gives the depth drawn at each point (CSS pixels of the canvas, top-left origin): the distance along
the view direction in the world's units, or undefined where nothing pickable is drawn. An anchor deeper than the surface
where it projects is behind the molecule:

```ts
const anchorDepth = -Vec3.transformMat4(Vec3(), anchor, view.view)[2];
const [surface] = await canvas3d.queryDepth([point]);
const hidden = surface !== undefined && anchorDepth > surface + slack; // slack: the atom's own radius, a few Å
```

`queryIds(points)` gives what is drawn there (a `PickingId`). Both come from one pick pass, drawn and read for all the
points asked in a tick, at the pick resolution (`pickScale`). They are asynchronous: keep one query in flight and ask
again for the newest frame when it returns. Only what Mol\* draws and is pickable answers; a host's own content is the
host's to resolve.

## Fixed clip planes

Mol\* fits the near and far planes to the scene every update, so depths from different frames do not compare raw.
`camera.setFixedClip({ near, far })` fixes them (world units, `near < far`) for a host that compares depths across
frames or draws with the same planes; `setFixedClip(undefined)` fits them again. The frame's views report the planes
drawn with.

## Example

[`examples/canvas-host`](https://github.com/molstar/molstar/tree/master/examples/canvas-host) shows labels on every
tenth residue of 1CBS, kept on their atoms by `frameDrawn` and dimmed where the molecule covers them (`index.html`,
`src/labels.ts`).
