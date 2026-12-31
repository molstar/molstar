# Environment light

The ambient light from a room around the scene (`RendererProps.environment`), by direction, instead of the same from
everywhere: a room built in, the skybox or panorama shown, or an image. The rooms and the filter:
`gl/renderer/environment-light.ts`; images: `gl/renderer/environment-image.ts`, loaded by
`canvas3d/environment-images.ts`; a panorama behind the scene: `canvas3d/passes/panorama.ts`; the shaders:
`chunks/environment-light`, `chunks/apply-light-color` (GLSL), `chunks/light` (WGSL).

## 1. The ambient light, by direction

- **The room is a factor on the ambient light, of a mean of 1.** The ambient color and intensity keep their meaning, the
  lamps stay as they are. Why: a scene is about as bright with a room as without; and without a lamp a matte surface
  shows little of its shape. Not of rough metal: with a room it has the multiple scattering that metals have in the
  lamps' light, and is brighter, by 9 levels of 255 for gray at roughness 1.
- **Off by default, and then today's programs** (`dEnvironment`, a define of the scene's as `dLinearColor` is): images
  the same to the bit, no time. A room turned on or off compiles programs once; another room or another setting of it
  does not, `reflections` apart.
- **Rooms are functions of a direction** (`EnvironmentSources`), not files: they work offline and headless. `studio` is
  gray. Why: colored light moves the colors that stand for data, the sky by 2 degrees of hue on average.
- **A room is made between frames, once** (`getRoomLight`): pending work that holds no frames, as an image's light is
  (§4). Until then the light is the one before, an even one after none. Why: made at once it held a frame for 55 to 85
  ms; the longest block is now 13 to 30, the programs of a molecule included. Later uses of it take 10 ms (its color
  space, the texture).
- **Nothing in a room has a hard edge**: the lamps fade out, the sky goes over into the ground in haze. Why: metal and
  gloss show a horizon as a line across every atom, and a lamp's edge as corners and patches on a bumpy surface.
- **Fixed to the camera by default** (`fixedTo`), as the lamps are. Why: a molecule looks the same lit from every side.
  Fixed to the scene, the room turns as the skybox does; in a headset the camera is the head's (`headRotation`). Its
  `rotation` is the skybox's, in degrees.
- **Turned or fixed otherwise, a room is not made again** (`setEnvironmentRotation`, `setEnvironmentLight`), nor is the
  light of a skybox or an image: its transform alone changes. Why: made again it takes 10 ms a step on WebGPU, and a
  control for the rotation sends one a frame.
- **Filtered in linear light, then encoded for the color space shaded in**, the mean brought back to 1. Why: a mean of
  encoded light is darker than the light's.

## 2. What a surface gets of it

- **By its normal: nine numbers a color** (`uEnvironmentLight`, spherical harmonics with the cosine in them). No
  texture, so on every backend and for every kind of geometry that is lit. Off the light gathered from all directions by
  0.015 of its mean for the studio, 0.003 for the sky (root mean square).
- **What it mirrors: a cube texture**, half floats of 128 texels a side, its levels filtered by roughness (GGX) down to
  roughness 1 at `EnvironmentRoughLevel`: 1 MB. Metal and gloss both mirror it, in the split sum with multiple
  scattering that metals have without a room. Why: a faint image of the room is how gloss looks. Off (`reflections`),
  and where a surface mirrors nothing, the light by its normal stands in.
- **The levels are read by the shader's own choice, never by derivatives, and the more a normal changes over a pixel,
  the rougher it mirrors** (`normalChange`, `NormalChangeRoughness`): of spheres and cylinders by their radius and the
  size of a pixel, of meshes by the change of the vertices' normals. Why: a small ball mirrors the whole room in a few
  pixels, which flickers as it turns; a sphere's normal has no derivatives at its outline. Both backends by one formula.
- **A cap of a solid interior is flat**: its normal does not change, whatever the surface behind it does
  (`flat_normal_change_wgsl`, `isCap`). Why: else that surface shows on it as rings.
- **Direct volumes and cel shading take the light by the normal alone; what ignores light takes none.** Why: a volume
  reads as many textures as WebGL promises already, and one read more in each step. What a WGSL shader calls is declared
  by the same condition (`mirrors_environment`). Why: a call of what is not declared makes the module invalid, also in a
  function that nothing calls, and all it would draw is missing.
- **Where cube textures of floats are not filtered or not read by level** (some WebGL1 contexts, `hasCubeLevelsTexture`)
  the light by the normal is left, said once in the console.

## 3. With illumination

- **A surface that bounced light leaves gets the light of the room by its normal** (`getAmbientLight` of the trace), as
  the surfaces drawn do; what a bounce mirrors, and the direction in which a ray leaves the scene, count not. Why: the
  light of each ray's own direction is exact but noisier, at a ray a pixel 26 levels of 255 for 15 (a cartoon in the
  studio, the worst case), and the error is 2 levels at most in linear light, 7 in display values.
- **How open a surface is dims what it mirrors**, as it dims the rest of its ambient light, to all sides alike. What
  stands in the direction that it mirrors is not seen in it: that takes rays of its own.

## 4. Images

- **An image replaces the room's function, nothing else**: filtered on the CPU into the same nine numbers and levels, so
  no shader knows of images and both backends have them. A panorama (equirectangular: its middle at -z, +x to the right)
  or the six faces of the skybox shown, as the background's cube texture has them. `skybox` is what the background shows
  all around, a skybox or a panorama.
- **A panorama is shown as a skybox made of it** (`createPanoramaFaces`), in the directions its light comes from: a cube
  of bytes with about its pixels in the middle of a face, 2048 texels a side at most (134 MB; 54 of 4096 × 2048 pixels).
  Why: drawn, turned, blurred and tiled by the skybox's program, and no seam or pinched pole. What is brighter than
  white shows white, on an HDR screen too: it is of bytes. Made between frames as its light is, there in 0.6 to 1.2 s
  for 4096 × 2048; the background's color shows until then. WebGL1 blurs it only where a face's size is a power of two.
- **The skybox's light turns with the skybox**: fixed to the scene, by the background's rotation, and in a headset with
  the head alone, as the skybox is drawn there (`BackgroundPass`). Its blur, saturation, lightness and opacity are how
  it is shown, not its light.
- **Gray by default** (`saturation` 0), where a room has its colors. Why: an image's colors are any; the nebula's turn
  yellow strands orange.
- **Averaged in linear light, before anything is sampled**: a panorama to 1024 × 512, a face to 128 a side, by the area
  of each pixel, so that a lamp of one pixel is as bright as it was.
- **What is brighter than 8 times the mean is taken out before a level is sampled and added back exactly**
  (`takeLamps`), every such texel; of more than 2048 those side by side are one. Why: a sun is half of an image's light
  in one texel, which a sampled lobe finds or misses: off by 0.8 to 13 times the peak without. A lamp of 3 to 28 degrees
  with half of the light is off by a third of the mean at most; by 2.6 to 4.8 times the mean, seen as blotches, where
  only its brightest texels are taken out. No texel of the rooms is that bright.
- **Radiance files (`.hdr`) have light brighter than white**; what a browser decodes ends at white, its sun no brighter
  than a white wall. Node decodes no image: a headless plugin is lit by `.hdr` files alone.
- **Until an image is loaded the light is even**, or that of the image before it, with the programs of the image: none
  compile when it arrives. One that cannot be read is said once in the console and leaves the light even.
- **Loading is pending work of the context** (`resources.pending`) that holds no frames (`holdsFrames`): an exported
  image waits for it, a change of the scene does not. Why: held, a slow server let the canvas draw once a second.
- **Reading an `.hdr`, averaging and filtering are in slices of 8 ms** between frames, the longest 20 ms; what a browser
  decodes is one block. Another image, or none, ends it. Of 8 megapixels: 0.3 s as JPEG, 0.6 s as `.hdr`. At most 16384
  pixels a side (`MaxImageSize`), of either kind.
- **An image is decoded on a WebGL context of its own** (`@molstar/io`, `common/image.ts`), made again once it is lost.
  Why: a browser ends the oldest of a page's contexts where there are many.
- **The files read are held while they light the scene**, through the asset manager as the background's are. Why: an
  exported session has them in it. Who may read an address is the manager's to say.

## 5. Tests

- The filter against the rooms gathered from 40,000 directions and against lamps of 3 to 20 degrees
  (`environment-light.test.ts`), and against a sun of half of all light, exact by its lobe
  (`environment-image.test.ts`).
- On each backend a ball lit by nothing but a room, against the room itself: matte, metal and rough metal, in both color
  spaces, a room turned, one fixed to the scene, the same light as a file and as a skybox; and the color of what atoms
  reflect onto each other outdoors; what ignores light keeps its colors, and a cap is that of a flat surface
  (`webgl-room-light`, `webgpu-room-light`).
- In a browser a mirror ball before the skybox, and before the panorama, that lights it: at its edge it has the colors
  beside it. On each backend a panorama's colors by the direction seen.
- What is loaded, held and let go (`environment-images.test.ts`, `panorama.test.ts`); that a room's first light holds no
  frame (`renderer.test.ts`).
