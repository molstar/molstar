## Graphics: tiled images

- A tiled image (larger than the render target) draws as the whole frame does: attenuated point and line sizes, the
  shadows' fade at the frame's edges, the gradient background's dither, the LOD fade, occlusion's kernel rotation and
  the direct volumes' ray jitter follow the frame, not the tile.
- Tiles keep the frame's grids of the passes at a reduced resolution (occlusion, direct volumes, the clip ghost,
  bloom): their edges inside the frame fall on those grids.
- The reduced resolutions round down to a power of two: occlusion's `resolutionScale` (also at pixel ratio 1.5:
  0.5, was 2/3), `volumeResolutionScale` and the clip ghost's `resolution` (0.75 → 0.5), so tiling never changes the
  look.
- Occlusion below the full resolution samples the depth at a pixel's center, no longer between pixels.
- Bloom and depth of field render in tiled images (no longer turned off or refused); bloom's levels and reach are the
  frame's. Only an effect reaching past what a tile can overlap (and reading no context) is turned off.
- Each effect states how far it reads past a pixel (`reach` on `ScreenEffect` and `ComposeProducer`, `chainReach`):
  the tiles' overlap is the compose effects' largest reach plus the output chain's, screen effects of extensions
  included.
- The output step's dither (tone mapping) is the frame's in a tiled image, no longer the tile's.
- Occlusion reaching past what a tile can overlap renders in tiled images (no longer turned off): the whole frame is
  rendered once at a power-of-two fraction (`FrameContext`), and a sample past its tile reads that render's depths.
  An effect states what of its reach stays in the tile (`contextReach` on `ComposeProducer`).
- Occlusion reads a depth pyramid for its far samples: past 32 texels a sample's level by its distance (multi-scale:
  its half and quarter levels continued to coarser ones; single-scale: was the full depth at any distance), in a tiled
  image the far levels from the frame's context.
- Bloom at a large reach renders tiled images without seams: past what a tile overlaps, a first pass over the tiles
  gathers the frame's coarser levels, the tiles then render again reading them.
- Shadows reaching past what a tile can overlap render tiled images without seams: a ray past its tile reads the
  frame's context's depth.
- Images (whole or tiled) can render past the frame's edges (`ImageParams.guardBand`, off by default; Struct\*:
  `config.export.image.guardBand`), so that occlusion, shadows, outlines, bloom, depth of field and antialiasing shade
  the edges by what lies just outside the view: `auto` as far as the effects reach, at most an eighth of the frame's
  longer side; occlusion and shadows reaching farther read the frame's context's depth there. Struct\*'s image panel
  sets it per image (Guard band; `ImageRequest.guardBand`).
- Illumination renders in tiled images (no longer turned off or refused; Struct\*: no longer `untileable`): its noise
  is the frame's, its rays past a tile read the frame's context (its depth, colour, normals and thickness), and an
  image traces at the quality its iteration sets, never adapted to the frame time (`targetFps`; the screenshot's
  `targetIterationTimeMs` is removed), so that every tile traces the same samples.
- Struct\*: `config.export.tile.untileable` and the `struct.export.untileable` refusal are removed: every effect tiles,
  and one reaching past what a tile can overlap without reading the frame's context (depth of field at its widest on a
  small target) is turned off for that render with one warning, as before.
- Tiled images take fewer tiles: an effect that reads the frame's context (occlusion, shadows, illumination's rays)
  reads it past an eighth of the render target (`ImageTiles.overlapBudget`, was three eighths), so the tiles overlap
  less (e.g. occlusion close in at 16384² on targets of 4096: 25 tiles, was 144); what reads none keeps its reach up to
  three eighths, and bloom gathers its levels only past that, keeping an eighth's in the tile.
- Larger images in the viewers, so that tiled rendering is reachable: the classic viewer's custom screenshot size goes
  up to 16384 px a side (was half the device's render target), and Struct\*'s up to 32767 px a side within
  `config.export.image.maxPixels`, now 16384² (was 8192²). Past the device's largest render target the image renders
  in tiles; the size fields say so, and Struct\*'s summary shows the tile count.
- The outlines' width, depth of field's blur and occlusion's blur are sizes in heights of the image, like bloom's
  reach: an image of any size (a preview, the canvas, a tiled export) draws the same look, where they were pixels.
  Outlines `scale` is `width` and `threshold` is `depthGap` (the least depth step outlined, so that a larger image
  outlines no smaller gaps), depth of field's `blurSize` and `blurSpread` are `blurReach`, occlusion's
  `blurKernelSize` is `blurReach`; saved values of the old params are dropped and the defaults (the old look at 1080
  pixels) taken. On the canvas an outline gets thinner as the window gets shorter, at least a pixel wide; resizing
  recompiles no shader.
- The edges of what is highlighted or selected have a width in heights of the image too (marking `edgeScale` is
  `edgeWidth`, default the old 2 pixels at 1080): a larger image draws them as wide a share of it.
- Lines and points sized in pixels (without size attenuation) take the share of an image they take on the canvas: an
  export twice the canvas's height draws them twice as many pixels wide (was as many: half as thick in the image), as
  the axes and the scale line; the levels of detail by size on screen follow.
- [Breaking] Lines and points take a size unit: `lineSizeAttenuation` and `pointSizeAttenuation` are `lineSizeUnit`
  and `pointSizeUnit`, pixels (the default) or Å. A size in Å is a length in the scene, projected as everything else
  (the same share of the image on any display, in orthographic projection too), where the attenuated size was neither
  Å nor pixels. Saved attenuation flags are dropped; the measurements' line widths and particle fibers' size have
  defaults that keep their look.
- Occlusion's radius is a length in Å (`radius`, an exponent of 2, is `distance`, default 32 Å; multi-scale `baseRadius`
  is `baseDistance`, default 4 Å), on a logarithmic slider; saved sessions' and MVS files' values are converted on load.
  Depth of field's `PPM` is named `focusRange` (the depth of the sharp region, in Å; old values kept). A number param
  can ask for a logarithmic slider (`PD.Numeric`'s `scale: 'log'`), which the classic UI's, @molstar/ui's params form
  and command menu sliders follow.
