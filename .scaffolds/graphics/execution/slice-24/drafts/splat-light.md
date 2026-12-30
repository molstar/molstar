# Splat light: Gaussian splats that add light, for volumes fitted as a sum of Gaussians

## Intent

A volume fitted as `V(x) = b + Σ a_i exp(-½ (x-μ_i)ᵀ S_i⁻¹ (x-μ_i))` is drawn as what it is: each pixel the sum of `V`
along its ray, through a window and a color. Today's splats (a scene from photographs: each covers what is behind it)
stay as they are, and stay the default.

## Precedents

- `GaussianSplats` (`geo/geometry/gaussian-splats/`): taken, the geometry, its layouts, the quad of a splat's projected
  Gaussian; not taken, the order, the cover, the test at the center, the cutoff at 1/255.
- `WboitPass`: taken, an optional pass with a float target of its own, resolved onto the scene.
- `VolumePass`, `clipObjectInterval`: taken, the opaque depth read in the shader, a ray's interval in a clip object.
- Microscopy viewers: taken, a window (from, to) and a color a channel, the channels added.

## Decision

- **A param of the geometry, `light`** (`off` by default; `on`: `channels`, up to four of a `window` and a `color`).
  Why: what a user moves is of the volume, as a direct volume's transfer function is; nothing new on the canvas.
- **The data's part is the geometry's** (`GaussianSplats.create`'s `light`): `density`, four floats a splat (the
  amplitudes `a`, one a channel, signed, in the data's unit; without them the stored opacity in the first), and `scale`,
  the light a window's 1 stands for, a channel each. Why a scale: a sum along rays has no natural maximum; estimated by default, so a
  volume opens visible, and set by a host that wants its own unit or the same one for several objects.
- **A splat's light in a pixel** is its line integral, from the rows `u, v, z` of `J W R S` (`J` the projection at the
  center in pixels, depth its third row): the peak `a √(2π) |det| / √(det C')` over the ray's cosine, `C'` the projected
  covariance with the 0.3 px² dilation. So the dilation keeps the total light, and nothing inverts a nearly flat
  covariance: every determinant is a sum of squares. Exact in an orthographic view; in perspective as the projection
  is, an error that grows with a splat's size over its distance.
- **A pass of its own, `SplatLightPass`** (kind `splatLight` of the optional passes): objects of the same windows,
  colors and scale are summed together, each sum in one float target (32-bit where it blends, else 16), a component a
  channel, with no order made, uploaded or read; then a quad windows the four sums, colors them and adds them to the
  image. After the other transparency and the covering splats, in every transparency mode and in illumination.
- **Color after the window, light in display values**, decoded in linear light: one channel looks the same in both.
- **What is in front of a depth `t` is `Φ((t - t*)/s)` of a splat's light**: at the opaque depth, the near and far
  planes, and where the ray enters and leaves a clip object. Several clip objects: exact for planes and one of any
  shape; holes that overlap are taken off twice.
- **Picked is the group giving the most light on the ray, at its brightest point**, only where nothing solid is picked.
  Its rank is its depth, under any surface's. Why: the pick pass writes the depth it tests; a solid thing is what a
  click on it means.

## Defaults

With `light` on and nothing set: the first channel green, then magenta, cyan and yellow, each window 0 to 1 of the
estimated scale. An empty volume draws nothing. Light on a white background is not seen, as light is not.

## Rejected alternatives

- Blending into the image: 8 bits lose a splat below 1/255, and the window would act on each splat, not on the sum.
- Channels, windows and colors on the canvas: one setting for every volume in the scene.
- The exact ray integral a fragment: the dilation is not of the splat's own frame, and its inverse is not stable for
  needles; kept as what the tests compare with.

## Consequences

- The post-processing and illumination compose passes skip a transparent texel of alpha 0; light adds with alpha 0, so
  they test the whole texel.
- A scene with light is not drawn straight into the drawing buffer.
- A window's move draws the frame, the splats with it. Keeping the sums would need to know that the camera, the opaque
  depth, the sample's jitter and every value are the same; not done, its cost measured.
- WebGL1 draws none and says so; so does a context without the pass or without a float target that blends.

Left out: the constant `b` (its integral has no end: the window's `from`), fog on light, light dimmed by transparent
surfaces in front of it, markers' colors in light (marked groups are outlined), view-dependent color.

## Tensions

- A pick through light onto a surface behind it is the surface's: what is brightest there is not picked. Carried.

## In the specs

| Decision | Where |
|---|---|
| all of it | `packages/graphics/_spec/geometry.md` › a section of its own, Splats that add light |
