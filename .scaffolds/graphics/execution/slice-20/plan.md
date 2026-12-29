# Plan: slice-20 (draft, before Gate 0)

Work id `slice-20`. **Light from an environment**: the ambient light comes from an image or a room around the scene,
by direction, instead of the same from everywhere, and glossy and metal surfaces mirror it; with illumination and
without. Asked by the author: "Plan general env map support, not just for illumination".

Before it: `slice-17` to `slice-19`, closed. It should start once these and `slice-16` (glass, shadows) are merged: both
works change the lit shaders. After it: reflections by rays (`slice-18`'s stages 3 and 4), which need this first.

## The answer in short

| | Recommended | Why |
|---|---|---|
| What it replaces | the ambient light alone; the lamps stay | without a lamp, matte surfaces lose their shape |
| What it is worth | metal and gloss look like it; matte surfaces change little | the pictures |
| Its first source | rooms built in, gray, no file: `studio`, then `sky` | colors stay the data's, works offline and headless |
| Images | after that: the skybox shown, a file | their tint changes the data's colors |
| In illumination | the light of bounces by their normal; nothing else | within 3 levels of exact, no more noise |
| Default | off, images the same to the bit | what an environment suits is a choice |

The shaders have most of it: the ambient light of a metal already goes through the split sum with multiple scattering
(`applyLight`), fed with one constant for both of its inputs.

## What the prototype showed

Outside the repository, WebGPU alone: a term for the environment in `applyLight` and in the trace, three environments
filtered on the CPU: `studio` (a gray room with five softboxes), `sky` (blue over brown) and the nebula, the skybox of
the backgrounds extension. The mean of each is 1, so that the ambient color and intensity keep their meaning. 1cbs.

### The look

- **Metal** gains the most: today it is flat and dark with a dot of the lamp in it, in the studio it reads as metal.
- **Gloss** (not metal): a faint image of the room, more at grazing angles. Today it has the lamp's highlight alone.
- **Matte**, the default material: a soft gradient. 10 to 16 levels of 255 for atoms and a cartoon in the studio,
  6 to 8 under the sky (root mean square).
- **The studio without a lamp** (ambient at 0.9): the best metal of all, and matte surfaces without shape.
- **Colored light changes data**: with the nebula as light the hues of a cartoon move by 14 degrees on average, 84% of
  the colored pixels by more than 10: yellow strands turn orange. Studio 0.8 degrees, sky 3.3, none over 10.
- **Fixed to the camera or to the scene**, a metal surface turning: fixed to the camera the light stays as the lamps
  do; fixed to the scene it turns with the molecule, as a skybox behind it does.

### The time

A frame while turning, 1920 × 1080, no illumination, in ms:

| | None | Diffuse light | And the mirrored image |
|---|---|---|---|
| Integrated GPU of 2 compute units, spacefill | 17.3 | 19.4 | 20.3 |
| The same, surface | 16.2 | 18.2 | 19.0 |
| The same, cartoon | 3.0 | 3.3 | 3.4 |
| RTX 4070 Ti, spacefill | 0.29 | 0.33 | 0.35 |

The cube had 256 texels a side there. WebGL was not timed.

### The parts

- **Diffuse light as nine numbers a color** (spherical harmonics, a uniform): off the exact light by 2.3% of its mean
  (root mean square, 5.5% at most) for the studio and the nebula, 0.2% for the sky. No texture, so it works everywhere.
- **The mirrored image as a cube texture of half floats**, its levels filtered by roughness: 128 texels a side with six
  levels is 1 MB. As a flat atlas of eight-sided maps it looks the same (0.7 levels) and takes 0.7 to 2 ms more a frame
  on the integrated GPU.
- **Filtering on the CPU**: 155 ms for the studio at 128 texels a side, plain code; 0.9 s for the nebula, decoding its
  JPEGs included.
- **In illumination**, against each first ray bringing the light of its direction (exact), in linear light, root mean
  square, levels of 255:

| | Bounces under a constant, as today | By their normal | More noise of one ray, if exact |
|---|---|---|---|
| Studio: atoms, cartoon, surface | 3.1, 1.5, 3.1 | 2.9, 1.3, 2.8 | 16.6 to 18.5, 13.4 to 21.1, 18.3 to 21.5 |
| Sky | 1.5, 0.8, 1.3 | 1.4, 0.7, 1.0 | 16.2 to 16.8, 12.8 to 14.3, 17.6 to 18.6 |
| Nebula | 1.5, 3.0, 2.1 | 1.4, 2.9, 1.8 | 16.3 to 17.2, 13.2 to 16.2, 17.5 to 19.2 |

So the exact way is not worth its noise, and rays need no change: they say how open a surface is, as now.

## The design

- **A param of the renderer**, `renderer.environment`, beside the lamps and the ambient light, not of the background:
  a light without a backdrop is the common case, and backgrounds are off with post-processing. Off, or a source with
  `fixedTo` (camera, scene), `rotation`, `saturation` and `reflections` (on, or the diffuse light alone).
- **The ambient color and intensity scale it**; its own mean is 1. Off is a constant 1, today's formula.
- **A module of its own** (`canvas3d/environment.ts`): the sources, the filter (plain code, one for both backends, in
  slices so that the page does not hang), the texture. The renderer is handed the nine numbers and the texture.
- **A cube texture made from data**, half floats with levels: new in both backends' resources (today's is made from
  image files, 8 bits). WebGPU's shape is the neutral one. WebGL1 without half-float filtering or reads by level:
  the diffuse light alone, reported as other limits are (`supported-props`).
- **A define** (`dEnvironment`: off, diffuse, reflected) among those of the context, as `dLinearColor`: off compiles
  today's programs; a switch recompiles once.
- **Color spaces**: filtered in linear light, then encoded for `display`, the mean 1 in the space it is shaded in.
- **By kind**: meshes, surfaces, spheres, cylinders and tubes take both parts; volumes the diffuse light alone (by the
  list of its textures one may use 15 of the 16 WebGL promises, and each step would read one more); cel shading the
  diffuse light; what ignores light, none of it.
- **Occlusion** dims it as it dims the ambient light now.
- **Glass** (`slice-16`): its rim reflects twice the ambient light, and can read the environment instead.

## Done when

- With it off: images, programs, bytes and frame times as before, on both backends.
- A matte and a metal sphere under each source are within a bound of light integrated by brute force, by a test on each
  backend; the bound set by the figures with and without the fix, as the scaffold's rules ask.
- The same in a view of part of the canvas, in tiles, in both eyes and under an orthographic camera.
- With illumination, no more noise than without an environment, and bounces lit by their normal.
- Metal in the studio convinces the author, by pictures and by a turning clip.

## Stages

1. **Rooms** (core). LIGHT: the param, the module, `studio` and `sky`, the nine numbers, the define, both `applyLight`s,
   the trace's bounces. Then MIRROR: the filter, the cube texture on both backends, gloss and metal. **Gate 1** on
   pictures and a clip: the rooms' look, their brightness, what is on by itself.
2. **Images**: the skybox that is shown, as light; a file of a whole panorama (equirectangular), with Radiance `.hdr`
   read in `@molstar/io` for light brighter than white. Saturation 0 at first. An 8-bit image has no bright lamps in
   it, so its reflections are dull.
3. **Where people find it**: the canvas settings of the viewer and Struct\*, a look or two that use it, the docs page on
   color and light, the change log, a visual case for each source and material.
4. **Later, each a work of its own**: rays for what a metal mirrors under illumination (`slice-18`'s stages 3 and 4);
   glass that reads it.

## Stage 3's looks

Decided by the author: none. Struct\* and the classic viewer keep their quick styles; the rooms and the material are
in the settings. Two were drafted as quick styles of Struct\* (`structure.apply-style`) and drawn outside the
repository:

- **Glossy** (metalness 0, roughness 0.2, ambient 0.7) and **Metallic** (1, 0.45, 0.9), in the studio with one lamp of
  0.3. One color of 1cbs's surface spreads in brightness from 0.31 to 0.73 and from 0.25 to 0.87 (5th to 95th
  percentile), 0.25 to 0.59 as it is by default. A turning frame on the integrated GPU: cartoon 6.1 ms by default, 6.6
  with either; spacefill 17.8, 21.2 metallic.
- **Most of the work would be leaving one**: today's styles compare only whether an effect is on, so `default` says it
  is applied already and leaves the metal and the room.

## Measurements

| What | Now | Budget | Stage |
|---|---|---|---|
| Turning frame, integrated GPU, spacefill and cartoon, on | 17.3, 3.0 ms | 20.5, 3.5 ms | 1 |
| The same, off | 17.3, 3.0 ms | the same | 1 |
| Memory, on | none | 1.1 MB | 1 |
| Making a room ready | none | 200 ms, no task over 16 ms | 1 |

Frames are timed on WebGL too, before its first commit.

## Questions for Gate 0

Answered by the author with "Commit, then build the rooms": the rooms, now, on this branch (1 and 5); the recommended
answers for the rest, for want of an objection.

1. **How far?** Stages 1 to 3, or the rooms alone (stages 1 and 3). **Recommended**: the rooms first, images decided at
   Gate 1: they are the part that tints data and loads files.
2. **Fixed to what?** **Recommended**: rooms to the camera, as the lamps are, so that a molecule looks the same from
   every side; a skybox used as light to the scene, or the backdrop and its reflection part ways. `fixedTo` for both.
3. **Do glossy surfaces that are not metal mirror it?** **Recommended**: yes; it is how gloss looks, and it brightens
   them by up to 4 levels on average. The constant ambient light, off, stays without.
4. **On in any look?** **Recommended**: off by default everywhere; one new look, "metal in a studio".
5. **When?** **Recommended**: after this branch and `slice-16` are merged; both rewrite the files stage 1 changes.

## Risks, and out of scope

- Under illumination a metal's mirrored image is dimmed by how open the surface is to all sides, not by what stands in
  the mirrored direction: right on average, wrong in detail, until the rays of stage 4.
- Mirrored softboxes put sharp bright shapes on a surface colored by data: with metal, colors are harder to read.
  That is metal's nature; matte stays the default material.
- Small spheres and thin tubes mirror a whole room in a few pixels and may flicker while turning: looked at in Gate 1's
  clip. WebGL widens the roughness by the normal's change, WebGPU does not: they have to agree here.
- The shaders are written twice; the prototype was WGSL.
- Out of scope: lamps found in an image, light that changes over time, an environment that is itself traced, shadows
  cast by it without illumination, compressed texture files (KTX2), OpenEXR.
