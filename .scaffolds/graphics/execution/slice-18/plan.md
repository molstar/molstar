# Plan: slice-18

Work id `slice-18` (`slice-14` to `slice-16` are taken by work not on `master` yet). **The tracer lights the first
surface too**: today a normal render shades every pixel, and illumination dims that shading by the share of rays that
leave the scene. Asked by the author: "today, the base lighting comes from a normal render, what would it take to do it
in the tracer too? plan". Written before Gate 0, on prototypes outside the repository, WebGPU alone. Stage 1 is built
since: its figures are in [findings.md](findings.md).

Before it: `slice-17`, on whose trace this builds; the dark line that it left where atoms meet is fixed first, since
shadow rays march the same way. After it: nothing, unless an environment to light with is wanted (stages 3 and 4).

## The answer in short

Two things are in "the lighting", and they differ much in worth:

| | Today | In the tracer | Takes | Worth |
|---|---|---|---|---|
| How much light arrives | one share, of the ambient light, for all of the shading | the ambient light by the rays that leave, each lamp by a shadow ray of its own | a number a pixel, for which the input has room; about ten files; no memory | large: half the error |
| What the surface does with it | the normal render: color, gloss, metal, cel steps, marks | the same formulas on a material a pixel | metalness, roughness and flags a pixel, 20 files or more | none by itself: the same image |

So: build the first, and move the second only for what cannot be had without it, reflections.

## What the prototypes showed

**Against exact light**, paths cast at the spheres of a grey spacefill, in 0–255 levels (root mean square; the mean
error in brackets):

| | The whole molecule | Close up |
|---|---|---|
| Today | 37.3 (−25.7) | 8.2 (+2.7) |
| Today, `shadowEnable` | 37.3 (−28.7) | 5.2 (+0.9) |
| Each light by its own rays | 18.6 (−11.9) | 4.8 (+0.3) |
| The same where rays hit, too | 15.9 (−8.4) | 4.3 (−0.9) |

- Today's image is too dark: what covers the sky over a surface dims the lamp's light too, though the lamp may be in
  plain view. `shadowEnable` puts the lamp's shadow on top of that.
- **Shadow rays need the measured thickness** (`shadowThickness` 0) and a start on the surface. At today's 0.5 Å the
  lamp shines through atoms close up (14.0), and with today's start, up to 1 Å off, more so (19.7).
- **Noise**, denoised, today and with each light by its own rays: turning (a ray a pixel) spacefill 5.5 and 6.1,
  surface 5.1 and 6.0, cartoon 3.3 and 5.9; at rest 1.5 and 1.5, 1.2 and 1.3, 1.0 and 1.2. Not denoised, a ray leaves
  a third less on spacefill and surface (30 and 18, 34 and 21), so the denoise blurs the shadows' edges while turning.
- **Time** of the trace at 1920 × 1080, one lamp, an RTX 4070 Ti: turning 0.52 to 0.68 ms (spacefill), 0.25 to 0.32
  (cartoon); 4 rays at rest 4.2 to 5.3 and 1.6 to 2.2. As `shadowEnable` today. Where rays hit, too: 0.95 and 0.42
  turning, 7.2 and 2.8 at rest.
- **The shading can be worked out again** from the input's normal and color with metalness and roughness: 0.4 levels
  off, the rounding of 8 bits, for matte, plastic and metal, on spheres and meshes; at most 6 in a polished highlight.
- **Reflection rays alone make metal look worse.** The ambient light is the same from everywhere, so a polished atom
  has nothing to mirror but its dark neighbors. They need an environment, an image to light with.

## Done when

- A lamp lights what it sees and leaves in shadow what it does not, whatever covers the sky there: on both backends, by
  tests against exact light.
- With the param off, and for objects drawn unlit, images are as before, to the bit.
- No target and no texture more.

## The designs

None: the rule goes into section 4 of `packages/graphics/_spec/effects.md`, with the change.

## Stages and lanes

### Stage 1: each light by its own rays

- **LIGHTS** (normal): the lit shaders write the ambient light's part of the shading into the alpha of the shaded input
  (the light chunk and the output of each backend), always 1 today and read by bloom alone, which takes it as 1 then;
  the trace adds that part for a ray that leaves, the rest by the lamps' shadow rays. These start on the surface, take
  the measured thickness, and are not sent where the shading is all ambient (objects drawn unlit).
- Small: several lamps, timed with three; past a frame's budget a ray picks one, by its part of the light.
- Small: emission left out of the shaded input, so that it counts once (`slice-17`, question 2), if the author says so.
- Gate 1, pictures turning, at rest and exported: the look, the default, whether the shadows' edges need a channel of
  their own in the denoise (another target).

### Stage 2: the same where rays hit

- Small: lamps by shadow rays there too. Only if Gate 1's pictures ask for it: it costs more than stage 1 (0.27 ms
  while turning, against 0.16) and takes off a seventh of the error left.

### Stage 3: the material in the tracer (not recommended alone)

- **MATERIAL** (core): metalness, roughness and flags (unlit, cel, mark) in the shaded input's place, the shading in
  the compose, which then also mixes the marks' colors in; WebGL's roughness from the normal's change goes into the one
  written. No memory more. Images as before but for the rounding.

### Stage 4: an environment and reflections (after stage 3)

- **ENVIRONMENT** (core), a design first: an image to light with, its params, its rays for the ambient light.
- **REFLECTIONS** (core): rays by gloss, their light an average of its own (16 bytes a pixel) with a denoise that
  follows what is mirrored (0.2 ms and more).

## Research

None.

## Measurements

As `slice-17` read its own: the same example structure, view, rays and GPU timer; light against exact paths.

| What | Before | Budget | Built | Stage |
|---|---|---|---|---|
| Error against exact light, whole and close | 37.3, 8.2 | 20, 6 | 17.1, 4.9 | 1 |
| Trace, turning, spacefill and cartoon | 0.52, 0.25 ms | 0.70, 0.34 ms | 0.89, 0.39 ms | 1 |
| Target bytes a pixel (`webgpu-pass-target-bytes`) | as they are | the same | the same | 1 |

The budget of time came from the prototype, whose march had neither the contact's rule nor the facet's.

## Gate 0

Answered by the author with "Your pick", the recommended answers; question 3 by the pictures, with "Switch on".

1. **How far.** **Recommended**: stage 1, then the pictures. Or all four, for reflections under an environment.
2. **The param.** `shadowEnable` turns this on, in place of what it does today, or a param of its own. **Recommended**:
   `shadowEnable`: its shadows on light already dimmed are the lesser version of the same.
3. **On by default.** The image gets brighter, with the lamps' shadows in it. **Recommended**: on, if Gate 1's pictures
   convince; saved states keep theirs.
4. **`shadowThickness`** 0, as measured, in place of 0.5 Å. **Recommended**: yes.

## Risks, and out of scope

- Lamps turn with the camera, so their shadows move over a molecule as it turns, more visibly than occlusion does.
- A shadow ray meets only what the image holds: what is outside of it or hidden casts nothing.
- One number holds all lamps' part: with several, a highlight takes the shadow of all by their diffuse light.
- `slice-16`'s shadows, drawn without illumination, are a short local cue; turning illumination on changes them.
- The shaders are written twice, GLSL and WGSL; the prototypes were WGSL.
- Out of scope: light on transparent objects and from volumes, which stay with the normal render.
