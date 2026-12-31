---
title: Colour and light
description: 'Light brighter than white, tone mapping, HDR screens and linear shading on the canvas: the settings, what they change and what they cost.'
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

## Environment light

The ambient light is the same from every direction by default: it lifts the shadows, but gives a surface no shape, and
polished metal has nothing to mirror. With **Environment Light** (`renderer.environment`, off by default) the ambient
light comes from a room around the scene instead. Each surface gets the light of the side it faces, and metal and glossy
surfaces mirror the room, the sharper the lower their roughness.

- **Studio**: a gray room with soft lamps. It keeps the colours of your data; the best choice for metal.
- **Sky**: blue above, brown below. It tints colours slightly.
- **Background**: the skybox or panorama shown behind the scene (**Background** in the postprocessing settings) lights
  it as well, and turns with it.
- **Image**: a picture of all directions (an equirectangular panorama, twice as wide as high), by address or from a
  file. Radiance files (`.hdr`) store how bright a lamp or the sun really is, so metal gets clear highlights from them.
  JPEG and PNG end at white, which looks duller. This lights the scene without showing the picture; to see it as well,
  choose **Panorama** as the background and **Background** here. Shown, it ends at white, also on an HDR screen.

The room replaces only the ambient light. Its strength is the ambient light's (`ambientIntensity`, `ambientColor`), so a
scene stays about as bright as without it (rough metal gets a little brighter), and the lights stay as they are. More
ambient and less direct light shows more of the room.

- **Fixed to**: the camera (the default), as the lights are, so a molecule looks the same lit from every side; or the
  scene, where the light turns with the molecule. An image is fixed to the scene unless you change it.
- **Rotation** turns the room, in degrees; **Saturation** takes its colour away (0 is gray light). Images start at 0:
  coloured light changes the colours that stand for your data.
- **Reflections**: off, surfaces only get the room's light by the side they face.

Matte surfaces, the default material, change little; metal (metalness 1, roughness 0.2 to 0.4) changes most. With
illumination on, light that bounces between surfaces comes from the room too. What a metal surface mirrors is the room
alone, not the atoms beside it. A few WebGL1 devices cannot mirror the room: they get its light by the side a surface
faces, and the console says so.

An image loads while you go on working, up to about a second for a large one. Until then the light is even, and a
panorama is not yet shown behind the scene. Exported images wait for both. It may have up to 16384 pixels a side.
Without a browser (`@molstar/engine-headless`) only `.hdr` files can be read.

```ts
canvas.setProps((p) => ({
  renderer: {
    ...p.renderer,
    environment: {
      name: 'studio',
      params: { fixedTo: 'camera', rotation: { x: 0, y: 0, z: 0 }, saturation: 1, reflections: true },
    },
  },
}));
```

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
an HDR screen, or when extended is forced, the viewer logs it. The effects after the output step (colour grading, the
colour vision simulation) keep that light too; an effect of your own needs to as well (see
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

## Gaussian splats that add light

Gaussian splats cover what is behind them by default. With their `light` parameter on they add their light instead, for
a volume fitted as a sum of Gaussians (a tomogram, a fluorescence image): a pixel is the volume's sum along its ray, and
nothing is sorted. There are up to four channels, each with a color and a window: the light shown black, and the light
shown as the whole color, where 1 is about the most the volume gives.

```ts
import { Color } from '@molstar/core/util/color';
import { GaussianSplats } from '@molstar/graphics/geo/geometry/gaussian-splats/gaussian-splats';

// `density`: four floats a splat, its amplitude in each channel, in the volume's own unit
const splats = GaussianSplats.create(positionGroup, splatData, count, undefined, undefined, { density });

const light = {
  name: 'on' as const,
  params: { channels: [{ window: [0, 0.6] as [number, number], color: Color(0x00ff00) }] },
};
```

Surfaces, clip objects and the near and far planes cut a splat's light where they cross it, and a click picks the
brightest group on the ray. It needs WebGL2 or WebGPU, and the canvas pass `splatLight`: the default passes and Struct\*
have it, a canvas composed by hand lists `SplatLightPass` (in Struct\*, `LazySplatLight`). The
[UI Storybook](https://molstar.org/ui-storybook/) shows both ways side by side, under **Graphics › Gaussian splats**.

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
