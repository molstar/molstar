## Graphics: illumination

- [5.x] Surfaces no longer occlude themselves: a lone sphere was up to a third too dark at its rim, a structure darker
  than what surrounds it makes it, and a coarse mesh showed dark facets
- [5.x] Reflected light takes on the color of the surface it falls on: a black surface beside a red one no longer glows
  red, and the reflecting surface's color no longer counts twice
- [5.x] Reflected light is no longer up to half too dark: rays went on from beneath the surface they met (1cbs in gray,
  the difference from exactly computed light in 0–255 levels: as spacefill 14.6 → 9.0, as a surface 16.8 → 10.2)
- [5.x] An emissive object that nothing covers is as bright with illumination on as with it off: its emission was added
  twice (on WebGL a third time with `ignoreLight`), so it is dimmer than before (a lone sphere with `emissive` 0.25, its
  red in 0–255: 208 → 168, as without illumination)
- [5.x] What an emissive object throws on others follows the exposure
- [5.x] A view that fills part of the canvas (`viewport`) is lit as on a canvas of its own size, no longer darker (1cbs
  as spacefill in half a canvas, the difference in 0–255 levels: 12.4 → 0.1)
- [5.x] Less noise from the same rays: iterations count by the rays they traced, and a multi-sample goes into the image
  once all its rays are traced (1cbs, the error in 0–255 levels: a still view as spacefill 2.2 → 1.4, a screenshot as
  cartoon 3.1 → 0.4)
- [5.x] Images render faster: each multi-sample is denoised and composed once, not in every iteration (a screenshot of
  1cbs as cartoon, 1920×1080, 1024 iterations: 2.4 → 0.7 s)
- [5.x] Outlines and bloom are drawn once for a view's iterations, not in each (1cbs as spacefill with both, 1920×1080,
  RTX 4070 Ti, WebGPU, an iteration at rest: 1.7 → 1.5 ms)
- [5.x] Images are traced at full quality from the first iteration on, as a canvas at rest: by default 512 rays a pixel,
  not 110 (the error in 0–255 levels: 1cbs as spacefill 1.2 → 0.7, as cartoon 0.6 → 0.4). They take longer (1cbs as
  spacefill, 1920×1080, RTX 4070 Ti, WebGPU: 0.1 → 0.6 s); a lower `rendersPerFrame` or `maxIterations` is faster. The
  screenshots of the Mol\* Viewer set their rays themselves, as many as before
- [5.x] Tracing takes less than half the time on WebGL, where Direct3D compiles the shaders (1cbs as spacefill,
  1920×1080, RTX 4070 Ti, Chrome, an iteration at rest: 12.7 → 5.4 ms)
- [5.x] The quality no longer drops after a wait (a drag, a screenshot, a hidden tab, a busy page), which counted as a
  slow frame
- Less light shines through thin things, such as a cartoon's ribbons: rays are looked at where they may hit something,
  not at even steps (1cbs in gray as cartoon, the light that arrives, too bright by 12 → 3 of 255 levels, while turning
  15 → 9), in no more time (1cbs as spacefill, 1920×1080, RTX 4070 Ti, WebGPU, an iteration at rest: 6.8 → 4.4 ms).
  `steps` is how often a ray is looked at
- Rays leave a surface in evenly spread directions, not random ones: less noise from as many rays (1cbs, a still view
  before denoising, the error in 0–255 levels: as spacefill 3.9 → 2.2, as a surface 4.7 → 3.2, as cartoon 2.0 → 1.7)
- The denoiser averages the light on a surface, not the colors of the image: no specks while turning, sharp edges and
  contours at rest (six scenes, the mean error in 0–255 levels: turning 10.8 → 5.8, at rest 3.1 → 1.2), in less time
  (1920×1080, RTX 4070 Ti: 0.76 → 0.19 ms on WebGPU, 1.55 → 0.19 ms on WebGL)
- The lights cast shadows by default (`shadowEnable`), each by its own rays: a shadow takes its own light alone, however
  strong all are together, and a light shines on what it reaches however little ambient light arrives there (1cbs as a
  gray spacefill, the difference from exactly computed light in 0–255 levels: 37 → 17, close up 8.2 → 4.9). Tracing
  takes about a quarter longer (1cbs as spacefill, turning, 1920×1080, RTX 4070 Ti, WebGPU: 0.65 → 0.81 ms). Objects
  with `ignoreLight` take no such shadows
- `shadowThickness` is estimated from the image by default (`0`), not 0.5 Å, which lights shone through
- [Breaking] `denoiseTolerance`, how much the light may differ between the pixels that the denoiser averages (`[0, 2]`:
  the upper end after one ray a pixel, less with every ray), replaces `denoiseThreshold`, which was of colors

### Migration

`denoiseThreshold` of the illumination props is now `denoiseTolerance`, of light in place of colors, so its values do
not carry over: remove it where it is set, and set `denoiseTolerance` only where the default is not right. One in a
saved state is ignored.

## Graphics: environment light

- The ambient light can come from a room around the scene (`renderer.environment`): `studio`, a gray room with soft
  lamps, or `sky`. Surfaces get the light of the side they face, and metal and glossy ones mirror the room, where metal
  had nothing to mirror but the lights. With `fixedTo` (camera or scene), `rotation`, `saturation` and `reflections`;
  off by default. On WebGPU and WebGL, with illumination and without
- Images light a scene too: `skybox`, what the background shows all around, turned with it, or `image`, a panorama by
  address or file (JPEG, PNG, WebP; Radiance `.hdr` with lamps brighter than white). In gray by default, so that the
  colors of the data stay
- The background can be a panorama (`postprocessing.background`, `panorama`): a picture of all directions by address or
  file, turned and blurred as a skybox is, shown on WebGPU and WebGL, and in headless images from `.hdr` files

## Graphics: the frame

- [5.x] Ambient occlusion and outlines are right in a view that fills part of the canvas (`viewport`, stereo's eyes),
  with no lines where there is no edge (1cbs as spacefill in half a canvas, the difference from a canvas of that size in
  0–255 levels: outlines 16.8 → 0, occlusion 4.5 → 0)
- [5.x] The outline of what is highlighted or selected reaches the sides of a view that fills part of the canvas, no
  longer ending a pixel or two before them

## IO

- Radiance files (`.hdr`) are read (`@molstar/io/reader/hdr/parser`): an image whose lamps are brighter than white

## Struct\*

- The canvas's Lighting has the environment light: the rooms, the background, or an image by address or file. The
  address of an image that lights the scene is read with the rights of whoever named it, as a background's is
- The background can be a panorama
- An image picked as a file is read where another was chosen before it
- Image export with illumination traces as many rays as asked for, not up to 16 times as many (1cbs, 1920×1080, WebGPU:
  5.8 → 0.7 s)
