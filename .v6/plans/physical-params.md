# Physical params: the rest of the canvas

Status: done. Effects done: bloom `reach`, outline `width` and `depthGap`, depth of field's and occlusion's
`blurReach`, marking `edgeWidth`, occlusion `distance` and `baseDistance`, depth of field `focusRange` (graphics spec,
effects.md §1).

The rule (effects.md §1): a look is set in quantities of what is shown (Å of the scene, heights of the image, light
ratios), never in the algorithm's terms (taps, levels, exponents of a curve) or pixels; quality settings change only how
faithfully it is drawn. A changed meaning gets a new name, old values dropped, the default the old look at 1080 pixels.
A kernel that follows the image's height is a uniform with a constant loop bound, never a define.

## Audit

The canvas's params (`Canvas3DParams`: post-processing, marking, illumination, helpers) and the screen effects.

| Param                                                                                     | Unit now                                       | Verdict                                                                |
| ----------------------------------------------------------------------------------------- | ---------------------------------------------- | ---------------------------------------------------------------------- |
| marking `edgeScale`                                                                       | CSS pixels (× pixel ratio, `MarkingPass`)      | done: `edgeWidth`                                                   |
| occlusion `radius`                                                                        | exponent: 2^x Å                                | done: `distance`                                                       |
| occlusion multi-scale `baseRadius`                                                        | exponent: 2^x Å                                | done: `baseDistance`                                                   |
| depth of field `PPM`                                                                      | Å (the in-focus range), an opaque name         | done: `focusRange`                                                     |
| camera helper `scale`, `labelScale`; scale line `maxWidth`, `lineWidth`, `labelSize`      | CSS pixels                                     | keep: UI, scaled in images (step 4)                                    |
| occlusion multi-scale `spacing`                                                           | octaves (a ratio of radii)                     | keep: a ratio                                                          |
| occlusion multi-scale `reach`                                                             | viewport heights                               | keep                                                                   |
| occlusion `bias`, `blurDepthBias`; shadows `maxDistance`, `tolerance`; DOF `inFocus`      | strength; Å                                    | keep                                                                   |
| tracing `rayDistance`, `thickness`, `minThickness`, `shadowThickness`; glow `radius`      | Å                                              | keep                                                                   |
| tracing `shadowSoftness`                                                                  | the light's spread (a direction jitter)        | keep: an angle's measure, not pixels                                   |
| samples, steps, iterations (SSAO, shadows, tracing, illumination, multi-sample, FXAA, SMAA) | counts                                         | keep: quality                                                          |
| SSAO `resolutionScale`, clip ghost `resolution`, `pixelScale`                             | a resolution                                   | keep: quality                                                          |
| FXAA, SMAA thresholds, CAS `sharpness`, denoise threshold                                 | contrast, ratios                               | keep                                                                   |
| screen effects (chromatic aberration, colour grading, colour vision, motion blur, pixelate, vignette) | already physical                    | keep                                                                   |
| `preferAtomPixelPadding` (interaction)                                                    | CSS pixels about the pointer                   | keep: input, not the look                                              |

Not in this plan: the representations' sizes in pixels (lines and points without size attenuation, text), the
geometry's params, not the canvas's; a later audit.

## Steps

1. **Marking edges in heights of the image** (done). `edgeScale` (CSS pixels, half the edge's width, 1–3) is
   `edgeWidth` (default 0.0019: the old 2 pixels at 1080), the overlay's mask reads half of it apart
   (`getMarkingEdgeOffset`, by the frame's height, at least a pixel; a uniform already), the image pass's marking reach
   by it.
2. **Occlusion radii in Å** (done). `radius` (2^x Å) is `distance` (default 32, 1 to 2^20 Å) and multi-scale
   `baseRadius` is `baseDistance` (default 4, 1/16 to 2^20 Å), on log sliders: `PD.Numeric`'s `scale: 'log'`
   (`PD.getNumericSlider`, the track in the value's logarithm, values to 3 significant digits), followed by the classic
   slider, @molstar/ui's params form and its command menu's range (Struct\* edits through the params form). Saved
   values map exactly (2^x): converted once on load (`migrateSsaoParams`, by sessions' `normalizeCanvas3DProps` and MVS's
   `modifyCanvasProps`).
3. **DOF's focus range named for what it is** (done). `PPM` is `focusRange` (Å, the depth of the sharp region,
   values unchanged; the uniform `uFocusRange`), the old value mapped on load (`migrateDofParams`).
4. **Helpers: UI elements** (decided). The camera helper and the scale line stay in CSS pixels: a fixed size on screen,
   as any UI. An image draws them at the share of it they take on the canvas, so an export looks like the canvas, larger:
   its screen layer's CSS pixel is the image's height over the canvas's (`ScreenHelper.pixelScale`, set by `ImagePass`;
   already so, the visual case `overlay` "an image twice the canvas"). Their params keep their names and values.
5. **Docs and records** (done, with each step). effects.md §1 lists each; `breaking-v6-changes.md`, a changelog entry per step; presets (Struct\*
   styles, the classic quick styles, headless screenshot, mesoscale, examples) moved to the new names at the old look.

## Decisions

- Quality params stay the implementation's (effects.md §1): counts, resolutions, iterations.
- The outline's `depthGap` is a share of the image's height at the gap's depth (its height in Å there): the smallest gap
  outlined is the same at any image size, where `threshold` (CSS pixels' widths) outlined smaller gaps in a larger
  image. A slope on a smooth surface is compared per pixel against the same gap, so a larger image flags fewer slopes
  than the canvas: to judge by eye on a 4K export.
