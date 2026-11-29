---
title: Writing a screen effect
description: 'Add a full-screen effect to the canvas from outside Mol*: its descriptor, its programs for WebGL and WebGPU, depth and the frames before, light above white, its value in the canvas props, and how a canvas or a plugin lists it.'
---

A screen effect is a full-screen pass over the image a canvas draws: depth of field, tone mapping, antialiasing and
sharpening are the built-in ones. An effect written outside Mol\* is listed the same way and draws on both backends,
given a program for each. The worked example is chromatic aberration, in `@molstar/screen-effects-extension`
(`packages/extensions/screen-effects`), which also has camera motion blur, colour grading (exposure, contrast,
saturation and gamma), a depth tint, a vignette, pixelation, dither and grain, and a colour vision simulation, each with
a registry entry of its own and all listed by `ScreenEffects`. Dither and grain removes the banding of smooth gradients,
such as a wide glow, fog or a vignette on a dark background: it averages away the small steps of the 8-bit image while
keeping edges, then adds a dither of about one level so the result is not stepped again; film grain is an option on top.
Pixelation shows the image in square blocks, optionally with few colour levels for a retro palette.

Tone mapping (the `toneMapping` setting, off by default) is the canvas's output step. While bloom or the glow light
draws, or tone mapping is on, the canvas keeps light brighter than white (an emitter, a glow) in half-float images up to
this step; the step maps it to the screen's range. On, it puts the light through a film-like curve (AgX, ACES or Khronos
PBR Neutral): at exposure 0 the image keeps its brightness and takes the operator's contrast and colour, above it the
bright parts roll off toward white, and `white` sets how much light is shown as white (1 keeps a white background white;
higher rolls off brighter emitters instead of clipping them). Off, it clamps at white, as an 8-bit image would. The step
runs wherever the image keeps that light or is in linear light, also with post-processing off or in an effect list that
leaves tone mapping out: there it clamps, and encodes linear light to sRGB. Depth of field and motion blur run before
it, on the light; the colour looks, antialiasing, sharpening and grain after it, on display values (above white on a
canvas in the extended display range: [Light above white](#light-above-white)). The depth tint is a depth cue beside
fog: the scene desaturated and shifted toward a colour with distance, from a start to an end given as fractions of the
scene's depth; it reads the opaque depth, so a transparent object takes the tint of what is behind it, and the
background is left as it is. The colour vision simulation is for checking a figure's colours: protan, deutan and tritan
by severity (from the anomalous trichromacies to the missing cones, Machado et al. 2009) and achromatopsia, with presets
by prevalence, deuteranomaly the most common. It runs last of all, on what the canvas shows, and an image or video
exported while it is on shows it too.

<!-- prettier-ignore-start -->
:::caution[Work in progress]
The packages are not published yet, so the import paths are the workspace's.
:::
<!-- prettier-ignore-end -->

## The descriptor

An effect is a `ScreenEffect` (`@molstar/graphics/canvas3d/effects/effect`): a plain object describing it, and a
`create` making its instance per canvas context.

```ts
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';

export const ChromaticAberrationEffect: ScreenEffect<ChromaticAberrationProps> = {
  id: 'chromaticAberration', // its key in the canvas props' `postprocessing`
  param: ChromaticAberrationParam, // the definition of its value there
  stage: 'look',
  classes: ['fringe'], // what it is, for the order within its group
  order: 10,
  phase: 'output',
  reads: [], // the frame products it reads besides its input: 'depth', 'transparentDepth', ...
  programs: [ChromaticAberrationShaderCode],
  isEnabled: (props) => props.name === 'on' && props.params.strength > 0,
  create(ctx) {
    /* the instance, below */
  },
};
```

- **`stage`** is its group in the output chain, chosen by what it does, as in the usual post-processing chains. On the
  composed image, before the helpers' overlay (which they do not touch): `optics` (camera optics: depth of field, motion
  blur), `color` (exposure, tone, grading), `look` (the lens and film look: chromatic aberration, vignette, distortion).
  Then `antialias` (one of FXAA and SMAA) and `final` (sharpening, pixelation, grain, dither, the colour vision
  simulation), over the helpers too unless an effect is `belowHelpers`.
- **`classes`, `after`, `before`** order it within its group by what the other effects are, not by their ids: `classes`
  says what it is, `after` and `before` which classes it runs after or before. Motion blur is `motion`, after `focus`
  (depth of field), as in the usual chains. A class no listed effect has constrains nothing, so an effect can refer to
  classes of effects it may never meet. The standard classes (`EffectClass`): `focus`, `motion`, `glow`, `tone`,
  `grade`, `fringe`, `distortion`, `vignette`, `grain`, `antialias`, `sharpen`; others are allowed. Where the
  constraints of listed effects contradict, those of the effect listed last are dropped, with a warning
  (`EffectList.droppedConstraints`).
- **`order`** sorts what the constraints leave open, ties broken by `id`: depth of field is `optics` at 0, motion blur
  at 5. The user can change it: the canvas props' `postprocessing.priority` (by effect id; the settings' "Effect Order")
  takes its place, but never moves an effect out of its group or across a constraint.
  `canvas.effects.screenFor(priority)` gives the resulting order.
- **`phase`**: `sample` runs on each accumulation sample (multi-sampling's samples, illumination's iterations), `output`
  once on the accumulated image. A new effect usually wants `output`.
- **`belowHelpers`**: the helpers (the gizmos, the corner axes, the scale line) are drawn over the effect's result
  instead of being changed by it, as for the effects of the image's groups. For an effect of a later group that should
  leave them alone: pixelation keeps its place after antialiasing and sharpening (which would blur or sharpen its
  blocks) and sets it. While helpers show, every effect up to it then runs per sample, so they stay antialiased.
- **`underlay`**: the effect draws beneath the scene, as a background. While it draws, the scene is composed with a
  transparent background (premultiplied), which the effect composites over what it draws:
  `scene + color * (1 - scene.a)`. Underlays run first in the chain, whatever their group (in the first group's chains,
  before the output step), so every other effect (depth of field, motion blur, grading) sees the scene over them. The
  canvas's own background (the gradients, image or skybox of the settings) belongs to the scene and covers an underlay
  where it is opaque. The helpers (gizmos, axes) are drawn with the scene, over the underlay, and an underlay keeps its
  `phase` where they show (the other effects of the image's groups then run per sample): an `output` underlay is drawn
  once on the accumulated image, so with depth of field per sample it stays sharp.
- **`readsPointer(props)`**: the effect reads the pointer (`io.view.pointer`: the position in device pixels of the
  drawing buffer from the top-left, the buttons held, where the last press began; outside the canvas, where it left, a
  release without a move clearing the buttons); while it draws, a move of the pointer over the canvas draws the view
  again: only the `output` effects where all those reading it are `output` (as `requestOutputFrame`).
- **`param`** is a `ParamDefinition`, usually a `PD.MappedStatic` with `on` and `off` cases. A canvas turns an effect it
  does not list off and keeps its value until it is listed. The SSAO, shadow, outline, bloom and glow light effects fold
  into the compose program; that stage is internal and closed to outside effects.

## Its programs

Each backend needs the effect's program, named by its `ShaderCode`; where a backend has none, the effect is unsupported
there and turned off. Register them through `@molstar/graphics/gl/extend/webgl` and `.../webgpu`, which also give the
chunks of a full-screen pass: the quad's vertex shader and a read within the view's rectangle (`uBounds`), so that views
sharing a target (stereo's eyes) do not bleed into each other.

```ts
// chromatic-aberration.wgsl-programs.ts
import { quad_vert_wgsl, registerWgslProgram, texture_read_bounded_wgsl } from '@molstar/graphics/gl/extend/webgpu';

registerWgslProgram('chromatic-aberration', {
  source: /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let uv = in.position.xy * uObject.uTexSizeInv;
    let center = 0.5 * (uObject.uBounds.xy + uObject.uBounds.zw);
    let offset = (uv - center) * uObject.uStrength;
    let color = read_tColor(uv);
    return vec4<f32>(read_tColor(uv - offset).r, color.g, read_tColor(uv + offset).b, color.a);
}`,
  variants: ['compute'],
});
```

The GLSL program is the same with `quad_vert` and `bounded_uv_glsl` (`registerGlslProgram(name, vert, frag)`). The
uniforms, textures and the vertex input are declared from the schema of the renderable (below), not in the source. Name
the modules `*.glsl-programs.ts` and `*.wgsl-programs.ts` and import both from the effect's module: a build of one
backend replaces the other's with an empty stub (`scripts/esbuild/backend-sets.mjs`).

### Programs written at runtime

A program whose source only exists at runtime (a user's shader) is not registered by a module: take it with
`acquireRuntimeProgram(prefix, { glsl, wgsl })` from `@molstar/graphics/gl/runtime-program`, which imports neither
backend. It is a full-screen program: the source is the fragment stage alone, the backend adds its quad vertex stage
(`glsl`: a `main` writing `gl_FragColor`, `gl_FragCoord` from the bottom-left; `wgsl`:
`@fragment fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32>`, `in.position` from the top-left). A backend
without its language's source does not support it. The program is named by a hash of its sources, so the same sources
share one program; `release()` ends a use, and the last one removes it (WebGPU drops its modules and pipelines; WebGL
keeps what it linked, reused where the same sources come back).

It never blocks a frame and never throws. Ask `graphics.getProgramStatus(program.shaderCode)` before drawing: `unused`
(no render item has made it; WebGPU makes it on the first draw or `resources.linkPrograms`), `compiling`, `ready`, or
`error` with its errors, their `line` and `column` in the source you gave (the declarations and the vertex stage before
it are counted out, the lines of comments and conditionals kept), or why it could not be made (a directive the
preprocessor does not know). A failed program draws nothing. The compile is pending work, so the canvas draws again when
it settles and an image export waits for it.

## Its instance

`create(ctx)` gets the graphics context, the chain's size and a placeholder input texture, and returns the instance. Its
`plan(b, io, props)` is called when the canvas prepares a frame (`b.drawing` false: what it would draw is recorded, so
its programs compile ahead) and in each frame drawn. It draws `io.input` into `io.output` within `io.viewport`.

```ts
create(ctx) {
  const values = {
    ...QuadValues,
    tColor: ValueCell.create(ctx.input),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uStrength: ValueCell.create(0.01),
  };
  const item = ctx.graphics.createComputeRenderItem('triangles', ChromaticAberrationShaderCode, Schema, values);
  const renderable = createComputeRenderable(item, values);
  return {
    plan(b, io, props) {
      if (props.name !== 'on') return;
      if (values.tColor.ref.value !== io.input) {
        ValueCell.update(values.tColor, io.input);
        renderable.update();
      }
      if (b.drawing) {
        ValueCell.updateIfChanged(values.uStrength, props.params.strength / 100);
        updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
      }
      b.fullscreen(renderable, io.output, io.viewport, { label: 'chromatic-aberration' });
    },
    setSize(width, height) {
      ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
    },
    getByteCount: () => 0,
    dispose: () => renderable.dispose(),
  };
},
```

The schema is `QuadSchema` (`@molstar/graphics/gl/compute/util`) with the effect's own textures and uniforms; `uBounds`
is declared `{ ...UniformSpec('v4'), windowRect: 'bounds' }`. An effect needing targets of its own takes them from
`ctx.targets`; one reading depth declares it in `reads` and finds it in `io.products`.

An enabled effect always writes its output: the chain decided before `plan` that it draws. Where it has nothing to do
for a frame, it draws its input unchanged.

## Light above white

The values an effect reads are not always within 0 to 1 (see [Colour and light](/docs/v6/graphics/color-and-light/)):

- **Before the output step** (depth of field, motion blur: the `optics` stage), the image can hold light above white
  while bloom, the glow light or tone mapping is on. With the linear colour space, `io.linear` is true and the values
  are linear light, not sRGB.
- **After the output step** (the colour looks, antialiasing, sharpening, grain), the values are display values. On a
  canvas in the extended display range (an HDR screen), `io.extended` is true and they still go above 1: the canvas
  shows that light brighter than white. An exported image or video never has `io.extended`.
- **Per sample in the linear colour space**: with multi-sampling the output step runs once, on the samples' average, so
  an effect that runs per sample (antialiasing, by default) sees linear light (`io.linear` true) even though it comes
  after the output step in the chain's order: its edges are smoothed as light mixes. Check `io.linear` rather than the
  stage.

So don't clamp a result to 1 when `io.extended` is set: clamp only below 0, or up to 65504 (half-float's largest, the
target's), so one clamp serves both ranges. Pass the flag as a uniform:

```ts
uExtended: UniformSpec('b'),                                   // in the schema
ValueCell.updateIfChanged(values.uExtended, !!io.extended);   // in `plan`
```

```glsl
gl_FragColor = vec4(clamp(c, 0.0, uExtended ? 65504.0 : 1.0) * color.a, color.a);
```

A weight made for values from 0 to 1 needs a bound too: grain, strongest in the mid-tones by `l * (1 - l)`, would turn
negative above white, so it takes `min(l, 1.0)`.

## Depth and the frames before

Camera motion blur, another of the extension's effects (`MotionBlurEffect`), reads the scene's depth and the last frame
of its view.

- **`io.view`** is the view's frames: `time` (ms of the canvas's clock), `viewProjection` (this frame's, unjittered),
  `previous` (the last frame drawn: its view-projection, unjittered, and its time), `pointer` (see `readsPointer`;
  relate it to the view's rectangle, `io.viewport`, for stereo's eyes) and `requestFrame()`, which has the canvas draw
  another frame though nothing changed (the image settles unblurred when the camera stops), restarting an accumulation.
  `requestOutputFrame()` asks for the `output` effects alone (an effect changing on its own, a live background): drawn
  over the kept average once multi-sampling or illumination have converged (meanwhile their accumulation goes on, not
  restarted), a whole frame where there is none (multi-sampling off). It wakes an idle canvas, so a timer may call it;
  such a frame is a `'output'` frame (`Canvas3D.frameDrawn`). Tell a move of the camera by `viewProjection` against
  `previous`, not by `io.camera`: under multi-sampling that is a sample's, jittered, and every sample would look like a
  move. `io.view` is undefined for an image pass's images, `previous` before the first frame and in stereo and XR.
- **Depth** is the `depth` product (`io.products.get('depth')?.texture`), bound as
  `TextureSpec('texture', 'rgba', 'ubyte', 'nearest')`: a depth texture, or depth packed into `rgba` on WebGL without
  depth textures. GLSL reads it with `readSceneDepth(t, uv)` of `scene_depth_glsl` (`gl/extend/webgl`), WGSL with
  `read_<name>(uv).r` (`texture_read_wgsl`). Depth is reversed: near 1, far 0.
- **Clip space** differs by backend (depth in [-1, 1] or [0, 1]); declare matrices with a `depthRange` tag
  (`{ ...UniformSpec('m4'), depthRange: 'projection' }` for a view-projection, `'inverse'` for its inverse) and the
  backend adapts them, so that `uInverse * vec4(ndc, clipZ, 1)` is the world position: `clipZ` is
  `sceneDepthToClipZ(depth)` in GLSL and the depth itself in WGSL. Window y is up in GLSL, down in WGSL: flip it when
  mapping the uv to `ndc` there.

## Listing it

A canvas draws the effects it lists. Give them when it is made, or add them later:

```ts
import { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { ChromaticAberrationEffect } from '@molstar/screen-effects-extension';

const canvas = Canvas3D.create(context, {}, {}, { effects: [...DefaultCanvasEffects, ChromaticAberrationEffect] });
// or: canvas.effects.add(ChromaticAberrationEffect)
```

A plugin lists the effects of its registry entries: the extension's entry is `ScreenEffects` (every effect of it) or
`ChromaticAberration` alone, in the spec's `registry` or added at runtime with `plugin.register(entry)`, which returns
its undo.

A bundle listing the built-in effects one by one can leave out what it does not draw. Antialiasing is one effect of two
modes: `createAntialiasingEffect([FxaaMode])` (`@molstar/graphics/canvas3d/effects/antialiasing-effect` and
`.../fxaa-mode`) draws FXAA only and bundles no SMAA code; a value asking for a mode not listed draws the listed one
with its defaults. `AntialiasingEffect`, in the default lists, has both.

## Its value

The effect's value is in the canvas props' `postprocessing`, under its `id`. `Canvas3DProps` has no field for an effect
that is not built in, so set and read it with the typed helpers of `@molstar/graphics/canvas3d/canvas3d`:

```ts
import { effectProps, getEffectValue } from '@molstar/graphics/canvas3d/canvas3d';

canvas.setProps(effectProps(ChromaticAberrationEffect, { name: 'on', params: { strength: 2 } }));
getEffectValue(canvas.props, ChromaticAberrationEffect); // { name: 'on', params: { strength: 2 } }
```

Without a value the effect does not draw. Props normalized or merged with the static `Canvas3DParams` lose the values of
effects not built in: use the params of the effects listed, `getCanvas3DParams(canvas.effects)`, as the plugin's
settings panel and snapshots do (`normalizeCanvas3DProps`).
