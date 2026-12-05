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
