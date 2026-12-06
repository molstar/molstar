# Pixel sizes: the representations

Status: audit done, steps open.

The rule (graphics spec, effects.md §1) is that a look is set in quantities of what is shown, never in pixels. The
canvas's params follow it (physical-params.md). This plan covers the geometries' sizes on screen: lines, points and
text.

## Audit

| What                                                                  | Unit now                                                                     | Verdict                    |
| --------------------------------------------------------------------- | ---------------------------------------------------------------------------- | -------------------------- |
| text `sizeFactor` (and the size theme), offsets, tether, border       | Å (`uModelScale` × size)                                                     | keep                       |
| text `backgroundMargin`, `tetherBaseWidth`                            | shares of the text's height                                                  | keep                       |
| lines, points without size attenuation (`sizeFactor` × size)          | CSS pixels (× `uPixelRatio`), the same in an image of any size               | step 1                     |
| lines, points with size attenuation (`lineSizeAttenuation`, `pointSizeAttenuation`) | `size × uPixelRatio × (uFrameRect.w / 2) / −z × 5`: neither Å nor pixels | step 2                     |
| `lodPixelSize`, `sphereRasterRadius`                                  | CSS pixels (thresholds of quality, not of the look)                          | keep; follow step 1        |
| `pointDepthOffset`                                                    | CSS pixels toward the camera (a gizmo's hit disk)                            | keep: UI                   |

Findings:

- **Images**: `ImagePass` scales the screen layer (`ScreenHelper.pixelScale`) and multi-scale occlusion
  (`screenScale`), but not `uPixelRatio`: the passes set `graphics.pixelRatio` (draw.ts, illumination.ts, marking.ts,
  tracing.ts). So an export at twice the canvas's height draws pixel-sized lines and points at half their share of the
  image, and picks levels of detail and raster spheres for half the size they have in it.
- **Attenuation**: the device pixel ratio multiplies a size that already follows the frame's height in device pixels.
  The same view on a 2× display draws them twice the share of the image. The field of view is not in the formula (the
  constant 5 stands in for it). In orthographic projection, `−z` still changes the size with the distance, where nothing
  else does.

## Steps

1. **Pixel sizes in images as on the canvas**: during an image's scene draws, the pixel ratio is
   `graphics.pixelRatio × pixelScale`, so that lines and points take the share of the image they take on the canvas,
   as the screen layer does. The LOD and raster thresholds follow from it. The overlay pass already divides by
   `pixelScale` (overlay.ts): check that it keeps its sizes. Visual case: lines and points in an image at twice the
   canvas's height, compared with the canvas's image scaled up.
2. **Attenuated sizes in Å**: the width is `size × ppu(depth)` (pixels per Å at the vertex's depth, from the
   projection: `P[1][1] × frameHeight / 2 / −z`, or without `−z` when orthographic), with no device pixel ratio and no
   constant. The meaning changes, so the decisions to make are a name and a default that keeps the old look at 1080
   pixels and 45°. The callers that turn attenuation on (structure line, distance/angle/dihedral loci, particles
   fibers and orientation, streamlines, Anvil, Kinemage) are checked for their sizes.
