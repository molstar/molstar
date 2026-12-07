# Pixel sizes: the representations

Status: done.

The rule (graphics spec, effects.md §1) is that a look is set in quantities of what is shown, never in pixels. The
canvas's params follow it (physical-params.md). This plan covers the geometries' sizes on screen: lines, points and
text.

## Audit

| What                                                                  | Unit now                                                                     | Verdict                    |
| --------------------------------------------------------------------- | ---------------------------------------------------------------------------- | -------------------------- |
| text `sizeFactor` (and the size theme), offsets, tether, border       | Å (`uModelScale` × size)                                                     | keep                       |
| text `backgroundMargin`, `tetherBaseWidth`                            | shares of the text's height                                                  | keep                       |
| lines, points without size attenuation (`sizeFactor` × size)          | CSS pixels (× `uPixelRatio`), the same in an image of any size               | done: step 1               |
| lines, points with size attenuation (`lineSizeAttenuation`, `pointSizeAttenuation`) | `size × uPixelRatio × (uFrameRect.w / 2) / −z × 5`: neither Å nor pixels | done: step 2               |
| `lodPixelSize`, `sphereRasterRadius`                                  | CSS pixels (thresholds of quality, not of the look)                          | keep; follow step 1 (done) |
| `pointDepthOffset`                                                    | CSS pixels toward the camera (a gizmo's hit disk)                            | keep: UI                   |

Findings:

- **Images** (step 1 fixes it): `ImagePass` scaled the screen layer (`ScreenHelper.pixelScale`) and multi-scale occlusion
  (`screenScale`), but not `uPixelRatio`: the passes set `graphics.pixelRatio` (draw.ts, illumination.ts, marking.ts,
  tracing.ts). So an export at twice the canvas's height drew pixel-sized lines and points at half their share of the
  image, and picked levels of detail and raster spheres for half the size they have in it.
- **Attenuation** (step 2 fixes it): the device pixel ratio multiplies a size that already follows the frame's height in device pixels.
  The same view on a 2× display draws them twice the share of the image. The field of view is not in the formula (the
  constant 5 stands in for it). In orthographic projection, `−z` still changes the size with the distance, where nothing
  else does.

## Steps

1. **Pixel sizes in images as on the canvas** (done): during an image's scene draws, the pixel ratio is
   `graphics.pixelRatio × pixelScale`, so that lines and points take the share of the image they take on the canvas,
   as the screen layer does: the passes set `ScreenHelper.pixelRatio`, and the overlay pass's screen layer no longer
   scales on its own. The LOD and raster thresholds follow from it. Visual cases: `geometry/pixel-sizes/image-scale-*`
   (a point and a line, their pixels counted at 1× and 2×).
2. **Attenuated sizes in Å** (done): `lineSizeAttenuation` and `pointSizeAttenuation` are `lineSizeUnit` and
   `pointSizeUnit` (`'pixel'` or `'angstrom'`). In Å the width is `size × P[1][1] × viewportHeight / 2 / −z` (no `−z`
   when orthographic): no device pixel ratio, no constant; a tile's projection and viewport give the frame's. Saved
   booleans are dropped (no exact conversion: the old size depended on the display). The attenuated defaults keep
   their look at 45° and a pixel ratio of 1 (× 2.07): the measurements' `linesSize` (distance 0.15, angle and dihedral
   0.08), particle fibers' `sizeFactor` 1. Visual cases: `geometry/pixel-sizes/angstrom-*` (perspective and
   orthographic, the pixels an Å spans counted).
