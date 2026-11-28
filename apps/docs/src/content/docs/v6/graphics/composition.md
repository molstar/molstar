---
title: Composition with a host renderer
description: 'Draw your own WebGL or WebGPU content into Mol* frames at named layer points, draw Mol* frames into your targets, and read their products, through an interface of platform types only.'
---

A host renderer that knows WebGL or WebGPU, and nothing of Mol\*, can draw into Mol\*'s frames and take Mol\*'s frames
into its own targets. `createCanvas3DComposition` gives the interface for that; every type in it is the platform's (a
`WebGLRenderingContext`, a `GPUDevice`, textures, framebuffers, matrices). For content over the canvas rather than in
it, see [Driving the canvas from a host](/docs/v6/graphics/host-sync/).

<!-- prettier-ignore-start -->
:::caution[Work in progress]
The packages are not published yet, so the import paths are the workspace's.
:::
<!-- prettier-ignore-end -->

## Sharing a context

Composition works on one context (WebGL) or one device (WebGPU), so that depth compares per pixel and both draw in the
same frame. Either the host draws on Mol\*'s, through `composition.raw`:

```ts
import { createCanvas3DComposition } from '@molstar/graphics/canvas3d/composition';

const composition = createCanvas3DComposition(plugin.canvas3d!);
const raw = composition.raw; // { backend: 'webgl', gl } or { backend: 'webgpu', device }
```

or Mol\* draws on the host's: a context made from the host's `WebGLRenderingContext` (`createContext` of
`@molstar/graphics/gl/contexts/webgl`) or `GPUDevice` (`createWebGPUContext` of `@molstar/graphics/gl/contexts/webgpu`),
and a canvas context over it (`Canvas3DContext.fromGraphics`, or `fromGraphicsWithoutCanvas` where the frames go to the
host's targets only). A context and a canvas made this way draw the optional passes and effects they are given, none
otherwise: pass `DefaultPasses` (`@molstar/graphics/canvas3d/passes/default-passes`) as the context's `passes` and
`DefaultCanvasEffects` (`@molstar/graphics/canvas3d/effects/default`) as the canvas's `effects` for what the plugin
draws by default.

A host on another context or device takes the last frame as an `ImageBitmap` (`composition.transfer()`; call it in the
task the frame was drawn in, for example in `frameDrawn`). It has no depth; `Canvas3D.queryDepth` answers points. Of a
target of the host's it reads the texture back: on WebGPU the texture needs `COPY_SRC` usage too (an error without).

## Layer points

`composition.setLayer(point, callback)` calls `callback` at `point` of every frame, while the frame records:

| Point           | Draws into                                                                 | The host's content then                                                                             |
| --------------- | -------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------- |
| `'afterOpaque'` | the scene's colour and opaque depth, depth written                         | is part of the scene: Mol\*'s transparency over it, then SSAO, outlines and the effects; per sample |
| `'afterScene'`  | the image after depth of field, with the helpers' overlay; depth read-only | is depth-tested against Mol\*, never blurred, antialiased as the overlay                            |
| `'afterChain'`  | the finished image before the highlight; depth read-only                   | is depth-tested against Mol\*, kept across hover redraws, the highlight over it; once a frame       |
| `'afterFrame'`  | the output after the highlight, no depth                                   | is over the finished frame; called again after every hover redraw                                   |

`'afterOpaque'` is the point for content that belongs to the scene: in every transparency mode the host's opaque content
occludes by the opaque depth and is seen through Mol\*'s transparent objects. It is not fogged: Mol\*'s fog is in its
objects' shaders (the SSAO and outlines over the host's content fade with the fog's distance, as over Mol\*'s). Under
illumination it draws into the transparent layer with the traced depth read-only, composited over the trace (no shadows
or global illumination on it). Images (`Canvas3D.getImagePass`, screenshots, video) draw the layers too, `'afterFrame'`
aside.

Under multi-sampling the scene's points are called once a sample, with that sample's jittered camera; in stereo once an
eye. On WebGPU all of them record on one encoder, so a host that writes uniforms with `queue.writeBuffer` needs a buffer
a call: a write lands before the frame's commands, and one buffer would hold the last call's values for all.

## What a callback gets

`draw.target` is the target in a documented state, `draw.camera` the camera drawn with, `draw.product(key)` the frame's
products so far.

On **WebGL** (`WebGLHostDrawTarget`): `framebuffer` bound (`null`: the drawing buffer); no program and no vertex array
bound; viewport and scissor at `viewport` (in GL's convention, bottom-left origin), the scissor test off; blending, the
depth and stencil tests and culling off; the colour mask all on; the depth mask on only where `depth` is `'read-write'`.
The host may change the state Mol\* sets: Mol\* forgets its cached state after the callback. State Mol\* never sets but
depends on, Mol\* puts back at GL's defaults before its next pass, read or upload: rasterizer discard, polygon offset,
alpha-to-coverage and sample coverage off, dither on, the depth range 0 to 1, the pixel store, the pixel buffer bindings
and sampler objects. The host ends its transform feedback. The unpack pixel store is as Mol\*'s last upload left it
(`UNPACK_ALIGNMENT` 1, no flip): set what your uploads need. Between frames, a host that uses the shared context calls
`composition.invalidateState()` before Mol\* draws again.

On **WebGPU** (`WebGPUHostDrawTarget`): the frame's `encoder` with no pass of Mol\*'s open; the colour and depth views
with their formats; the `viewport` (top-left origin). The host records passes of its own on the encoder, loading what is
there, and ends them; where `depth` is `'read-only'` its pass marks the depth attachment read-only. No state is shared
but the encoder: pipelines hold the render state, a pass its own. So the host ends every pass it begins and pops every
debug group it pushes (else Mol\*'s next pass or the encoder's finish fails), never finishes or submits the encoder, and
keeps in mind that its own submits and queue writes run before the whole encoder, Mol\*'s commands recorded before them
included.

**Depth** is reversed: near at 1, far and cleared at 0, so the test is `GREATER` (`'greater'`). `draw.camera` carries
`view`, `projection` and `projectionView` as column-major `Float32Array`s, already in the context's clip depth
(`clipDepth`: `'zero-to-one'` on WebGPU and on WebGL with `EXT_clip_control`, else `'minus-one-to-one'`): drawn with
them, the host's depth compares with Mol\*'s as written. It also has `near`, `far`, `viewport` and `orthographic`.

## Mol\*'s frames into the host's targets

`composition.setOutput(target)` draws the frames into a target of the host's instead of the drawing buffer:
`{ color, depth? }`, a `GPUTexture` of the device with `RENDER_ATTACHMENT` usage (WebGPU) or a texture of the context
with its `width` and `height` (WebGL), or on WebGL `{ framebuffer, width, height }`, a complete framebuffer;
`stencil: true` where its depth has stencil. The target is of the drawing buffer's size
(`canvas3d.graphics.getDrawingBufferSize()`): on a resize, the host sets a target of the new size.
`setOutput(undefined)` goes back to the drawing buffer. The target is Mol\*'s to draw into until set again, or until the
context changes (`contextChanged`: a restore after a loss, another backend): the frames then go to the drawing buffer,
and the host sets its target of the new context again.

`composition.product(key)` gives the last frame's products as the platform's textures: `'color'` (the image before the
highlight), `'depth'` (the opaque depth), `'transparentDepth'`, `'ssao'`, `'ssaoTransparent'`. Each has its `kind`,
`encoding`, `frameId` and `generation`; it is valid for its frame, and its storage while its generation holds
(`Canvas3D.productsChanged` says when the textures change). A colour product is premultiplied, in sRGB values
(`premultiplied-rgba8`, `-rgba16f`, `-rgba32f`) or, before the output step in the linear colour space, in linear light
(`premultiplied-linear-rgba16f`, `-rgba32f`).

`composition.dispose()` removes the layers and sets the output back to the drawing buffer.

## Example

[`examples/canvas-host`](https://github.com/molstar/molstar/tree/master/examples/canvas-host) draws a plane under 1CBS
with a host of its own on either backend, at `'afterOpaque'`: the plane and the molecule hide each other, and Mol\*'s
SSAO shades the plane under the molecule (`composition.html`, `src/composition.ts`, `src/plane-host.ts`).
