# Findings: slice-20

## Figures

Against the light of the rooms themselves, levels of 255, both backends alike; in brackets a light the same from
everywhere:

| A ball lit by a room alone | Matte (ambient 0.5) | Metal (ambient 0.1) |
|---|---|---|
| Studio | 1.3 (13.3) | 0.5 (11.0) |
| Sky | 0.4 (7.4) | 0.3 (4.9) |
| Studio, linear light | 1.0 (12.4) | 0.6 (12.0) |

An image, 0.7 (15.2) matte and 0.3 (4.7) metal, as a panorama's file and as a skybox alike.

What atoms reflect onto each other under the sky is bluer than red by 11 levels; off by 0.1 on WebGL, 0.3 on WebGPU.

A turning frame, 1920 × 1080, 1cbs, no illumination, in ms, against the plan's budget:

| | Off | By the normal | And mirrored | Budget |
|---|---|---|---|---|
| Integrated GPU, WebGPU, spacefill | 16.4 | 19.0 | 21.2 | 20.5: **missed by 0.7** |
| The same, cartoon | 2.9 | 3.2 | 3.6 | 3.5: missed by 0.1 |
| RTX 4070 Ti, WebGPU, spacefill | 0.29 | 0.32 | 0.35 | |
| RTX 4070 Ti, WebGL1, spacefill | 0.26 | 0.28 | 0.31 | |

An image costs a frame what a room does: the shaders are the same. Loading one of 4096 × 2048 in Chrome takes 0.3 s as
JPEG and 0.6 s as `.hdr`, the nebula's six faces 0.5 s, the longest task under 50 ms but for a few (59 at most).
The plan's budget was 200 ms for the filter: it takes 127 ms.

0.6 of the 21.2 is the normal's change over a pixel, which the prototype had not. With illumination on, 0.02 more or
less. Off is as fast as before.

## Departures from the plan

- Making a room takes 55 ms (`studio`) or 37 (`sky`) in one task, once: under the plan's 200, over its 16 a task.
- The filter is in `gl/renderer/environment-light.ts`, not `canvas3d/environment.ts`: the renderer makes the texture.
- Reflections of an unsupported context are said in the console, not by `supported-props`.
- What a mirrored image is widened by where a normal changes over a pixel is new on WebGPU, and one formula on both:
  small metal atoms change by 10 levels of 255 in a small turn, 12 without it, 7 in a picture of 25 samples.
- The brightest texels of an image are taken out before sampling (`takeLamps`): the plan's filter was off by up to 13
  times the peak for a sun of half of all light, 0.02 now.

## The rooms, looked at again

At Gate 1 the author saw them alone (no lamps, the ambient light at 1) and asked for the rooms to be adjusted before
images. The sky's horizon went from 6 to 74 degrees wide: it stood as a line across every metal atom and as patches on
a surface. The studio's lamps fade at their edges, the large one is wider and a third less bright: its reflection was a
hard square, cyan and pink where it ended a channel on a surface. How bright the rooms are and what matte surfaces get
of them hardly changed (0.59 to 1.38 of the mean on the side seen, 0.57 to 1.39 before). The plan's figures are those
of the first rooms.

## The independent review

Two agents that wrote none of it, one on the light, one on images, loading and who may read an address. Each finding
was run again before it counted; a test of each fix fails on the sources before it, but of the longest block of an
`.hdr`, which is measured.

| Found | Before | Now |
|---|---|---|
| WebGPU: what ignores light is not drawn once a room is mirrored | missing | as without a room |
| A lamp of 6 to 28 degrees in an image leaves blotches, off by times the mean | 4.8 at most | 0.3 |
| The surface behind shows as rings on the cap of a solid interior | 7 and 8 levels | 0 |
| In a headset the skybox's light comes from elsewhere than the skybox shows | wrong | right |
| Each step of a room's rotation makes its light again, ms | 9.5 | 0.1 |
| An app's background is refused where an opened file has its address as light | refused | read |
| A person's rights stay with a light that a session names again | the person's | the file's |
| After its context is lost, no image is decoded for the rest of the page | none | read |
| An `.hdr` of 8192 × 4096: the longest block, ms; no limit on its size | 137 | 20; 16384 a side |
| While a light loads for 5 s and the scene changes: frames drawn, longest gap | 33, 1022 ms | 256, 111 ms |
| An `.hdr` header line without `=` throws, one with a space before it is not checked | throws | an error, checked |

- The fix proposed for the app's background would have read a file's light as the app while the app's is written: the
  write says which addresses it names (`CanvasOwner.as`).
- The spec's "as bright with a room as without" does not hold for rough metal, 9 levels brighter: said there now. The
  tests had no rough metal; one has, off by 0.4, and by 3.5 where the roughness is ignored.
- Left, older than this slice: a story loaded in Struct\* with no canvas attached sets the light to the default
  (`packages/struct/TODO.md`).

## A room's first light, a panorama shown

Longest block when a room is first turned on, ms, in Node, in alternating runs; without a molecule on WebGPU and
WebGL1, with one (1CBS as spacefill) on WebGPU:

| | Before | Now |
|---|---|---|
| `studio` | 74 to 77 | 13 to 20 |
| `sky` | 57 to 64 | 13 to 20 |
| Setting it, of that | all | 3 |
| `studio`, with a molecule | 83 to 86 | 28 to 30 |
| Setting it, of that: its programs are made | 82 to 86 | 18 |
| Shown again | 9 to 10 | 9 to 10 |

- An image exported right after a room or a panorama is asked for equals a later one on both backends.
- A panorama of 4096 × 2048 shown: there in 0.6 s in Node; in Chrome in 0.8 s as JPEG, 1.2 s as `.hdr`, its longest
  block 22 to 55 ms. 54 MB of texture on WebGPU, 41 on WebGL1.
- Its colors by the direction seen are off by 0.4 of 255 on each backend, by 43 where it is not turned with the view;
  WebGPU and WebGL1 differ by 0.001 on average, 15 at most (an edge).
- Drawn in Chrome on WebGPU, WebGL2 and WebGL1, and in Struct\*: a file picked, kept in a session, there again in a new
  page.
- Not a program of its own by the direction (`equirectangular`): blur, tiles and both eyes' views would be written
  again, and its poles and seam need a level of their own.

## Found on the way

A WebGL program was compiled from the defines as they were when it was first linked, not as when it was made and filed
(`gl/webgl/program.ts`): a room turned off again left atoms black under illumination. Fixed, with a test
(`program-cache.test.ts`). Any define of the scene could do it, the color space too; not in 5.x, which compiles at once.

With tone mapping, bloom or an extended display, illumination ended an emitter at white: since `slice-19` the emission
is in the shaded input alone, which was 8-bit there. `webgpu-hdr-chain` failed on it, and `slice-19` had not run it. The
shading is now stored as the composed image is, in half floats where that is (8 MB more at 1920 × 1080).

The scene's globals are made by one function (`getSceneGlobals`), a renderable's cells of them by another
(`createGlobalDefineValues`), where every place and every geometry spelled them out.

Struct\*'s table of canvas props did not have `environment`: three of its tests failed since stage 1, which had run the
graphics and headless tests alone.

A file picked in Struct\*'s look lost its content once an image was chosen before it, as its form always has it: the
look's patch copied the file item by item (`patchLook`). A background's image had it too, older than this slice.
