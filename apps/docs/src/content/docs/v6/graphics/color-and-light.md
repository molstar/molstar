---
title: Colour and light
description: 'How the canvas keeps light brighter than white, maps it to the screen with tone mapping or shows it on an HDR screen, and can shade in linear light: the settings, what they change and what they cost.'
---

## Light modes

The canvas settings' **Light** (first under Lighting) picks one of three ways colour and light reach the screen:

| Mode                  | What it is for                                                                                                                                                                    |
| --------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Classic** (default) | The image as Mol\* always drew it.                                                                                                                                                |
| **Natural**           | Lighting and blending in linear light, bright light rolled off by tone mapping (neutral): emitters keep their hue, transparent surfaces blend like glass, edges no longer darken. |
| **HDR**               | As Natural, and on an HDR screen the light above white (emitters, bloom, the glow light) shown brighter than white. On a standard screen it looks as Natural.                     |

The modes set three settings, which can also be set one by one (the colour space and tone mapping under Advanced; the
display range, the canvas context's, with the resolution: Performance in Prism, Advanced in the classic viewer); the
mode then shows **Custom**:

| Setting                                      | Classic  | Natural  | HDR       | What it does                                                                                             |
| -------------------------------------------- | -------- | -------- | --------- | -------------------------------------------------------------------------------------------------------- |
| Colour space (`renderer.colorSpace`)         | display  | linear   | linear    | `linear` shades, blends and fogs in linear light, then converts back to the screen's sRGB.               |
| Tone mapping (`postprocessing.toneMapping`)  | off      | neutral  | neutral   | Maps light above white to the screen with a curve (neutral, Reinhard, AgX, ACES) instead of clipping it. |
| Display range (the context's `displayRange`) | standard | standard | automatic | `auto` shows light above white brighter than white where the screen is HDR and the browser can show it.  |

Light above white is kept automatically wherever something makes it (see below). The Light setting's description says
whether HDR is on, and why not where it is not ("this screen is not HDR", "needs WebGPU"); from code,
`canvasContext.displayRange` and `hdrScreen` tell.

## Light above white

An emissive object adds its emission on top of its lit colour, and bloom and the glow light add more light around it.
That light can be brighter than white. While bloom or the glow light draws, or tone mapping is on, the canvas keeps it
in half-float images instead of clipping it at the first 8-bit image, and only the output step brings it to the screen's
range. Without tone mapping the output step clips at white, as before, so the image does not change; with it, bright
emitters roll off toward white with their colour kept instead of turning flat.

Half-float images take twice the memory of 8-bit ones: about 42 MB more at 2560 × 1440, and 5 to 10 % more frame time in
the frames that need them. A scene with nothing emissive and no tone mapping is unaffected.

## Tone mapping

Tone mapping is the canvas's output step. On, it puts the light through a curve:

- **Neutral** (the default): hues kept, the brights rolled off toward white. Mid-tones shift a little: saturated bright
  colours lose up to about 50 of 255 levels, dark ones get darker.
- **Reinhard** (extended, on luminance; Reinhard et al. 2002): for data colours. With `white` at 1 every colour comes
  out exactly as given, the same as tone mapping off. With a higher `white` it compresses the light by its luminance,
  keeping hues: most colours change by a few levels (up to about 17 of 255 at `white` 4), but bright saturated yellows
  and emitters whose red or green passes white are clipped toward yellow.
- **AgX** (soft, the brights toward white; it shifts saturated blues and yellows) and **ACES** (contrasty and
  saturated): film looks.

- **Exposure** is in stops: 0 keeps middle grey where it was, so the image keeps its brightness and takes the curve's
  contrast and colour.
- **White** is how much light is shown as white. At 1 a white background stays white and light above it is rolled off to
  white. Higher values keep gradation in very bright light (a strong bloom on black) at the cost of contrast in the
  brights; the mid-tones stay where they are.

Depth of field and motion blur run before the output step, on the light. Colour grading, the vignette, antialiasing,
sharpening and grain run after it, on screen values. One exception: in the linear colour space with multi-sampling, the
output step runs once on the average of the samples, and the antialiasing of each sample runs before it, on linear
light.

## Linear colour space

Colours are given as sRGB values: what the screen shows, not amounts of light. Shading with them as they are (the
`display` colour space) mixes colours in a way that does not match light: edges between light and dark surfaces darken,
transparent surfaces blend too dark, and gradients across a lit sphere look harder than real light would.

With `linear`, every colour is converted to linear light where the shaders read it (themes, overpaint, palettes, images,
the background, highlight and selection colours), lighting, fog, occlusion and blending happen in linear light, and the
output step converts the result back to sRGB. Switching recompiles the shaders once.

The light settings mean the same in both spaces. The ambient and light intensities are converted so that the unlit and
the fully lit sides of an object look as they do in `display`; only how light mixes changes. What you see:

- transparent surfaces blend more like real glass;
- emissive objects keep their hue (an orange emitter stays orange, where display clips it to yellow);
- multi-sampled edges are averaged in linear light, so a light object's edge against a dark one, or a dark one's against
  white, no longer darkens;
- illumination is brighter and less noisy;
- bloom looks as in `display` on a dark background (it is blurred in screen values and added as light); on a light
  background its halo is a paler haze.

Linear needs half-float images, so it costs the same memory as light above white; on a device without them the canvas
stays in `display`.

The corner axes and other helpers are drawn after the output step, in screen values, so they look the same in both
spaces. While they show, multi-sampling averages its samples as screen values (in linear light otherwise).

## Display range

On a standard screen white is the brightest the canvas can show. An HDR screen (most recent phones and laptops, HDR
monitors) can show more, and where the canvas uses it, emitters, bloom and the glow light are shown as light, brighter
than a white background, instead of being clipped or tone mapped to white. Tone mapping's curve is skipped there (its
exposure still applies); images and videos you export stay in the standard range, with tone mapping as set, whatever the
canvas shows (for an HDR image, see [HDR images](#hdr-images)).

- **Automatic** (`auto`, the HDR mode's): extended where the screen shows HDR now and the browser supports it, standard
  otherwise. It follows the screen: moving the window to another monitor or switching HDR on or off changes it, and on a
  standard screen the tone mapping curve applies as usual.
- **Extended** (forced): extended wherever the browser supports it, even on a standard screen, where the light above
  white is then clipped by the screen instead of tone mapped: for testing.
- **Standard**: never above white.

It needs WebGPU and a browser that shows a canvas above white (extended canvas tone mapping). Where that is missing on
an HDR screen, or when extended is forced, the viewer logs it. The effects after the output step (colour grading, dither
and grain, the colour vision simulation) keep that light too; an effect of your own needs to as well (see
[Writing a screen effect](/docs/v6/graphics/effects/#light-above-white)). It costs the same memory as light above white
plus a half-float canvas. On a screen that is not in HDR mode the image looks as in `standard`.

## HDR images

The image export's format **JPEG HDR (gain map)** saves an image that keeps the light above white for HDR screens. It is
an ordinary JPEG of the standard image, which every viewer shows, with a gain map appended that tells an HDR-capable
viewer how much brighter each pixel is (the gain-map JPEG, also called Ultra HDR). Photos on iPhone and Android and
Chrome on an HDR screen show the light above white; other viewers show the standard image. In the **HDR** light mode it
is the export's format until you pick another (PNG in the other modes).

- The standard image is the usual export, with tone mapping as set. The HDR one is the same frame in the extended range:
  the light as the canvas shows it on an HDR screen.
- **HDR headroom** is the most light above white the image keeps, as a multiple of white (4, two stops, by default).
  Brighter light is clipped to it.
- An image with nothing brighter than white is saved as a plain JPEG, and the viewer says so.
- With multi-sampling, the edges of an emitter are brighter in the HDR image than in the standard one: the standard
  image averages its samples clipped at white, the HDR one averages their light.

It needs half-float images (light above white); without them the export is a plain JPEG. Rendering the image twice takes
about twice as long as a standard export.

## From code

```ts
// a light mode: the canvas's colour space and tone mapping, the context's display range
plugin.setLightMode('hdr');
console.log(plugin.lightMode); // 'hdr'

// or the settings one by one: the canvas's...
canvas.setProps((p) => ({
  renderer: { ...p.renderer, colorSpace: 'linear' },
  postprocessing: {
    ...p.postprocessing,
    toneMapping: { name: 'on', params: { operator: 'neutral', exposure: 0, white: 1 } },
  },
}));
// ...and the canvas context's (its drawing buffer's, shared by its canvases)
canvasContext.setProps({ displayRange: 'auto' });

// the range in effect, and whether the screen is HDR
console.log(canvasContext.displayRange, canvasContext.hdrScreen); // 'extended' true

// without a plugin: `getLightMode` and `lightModeProps` of `@molstar/graphics/canvas3d/light-mode`
```
