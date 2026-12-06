# Physical params: the rest of the canvas

Status: planned. Effects done: bloom `reach`, outline `width` and `depthGap`, depth of field's and occlusion's
`blurReach` (graphics spec, effects.md §1).

The rule (effects.md §1): a look is set in quantities of what is shown (Å of the scene, heights of the image, light
ratios), never in the algorithm's terms (taps, levels, exponents of a curve) or pixels; quality settings change only how
faithfully it is drawn. A changed meaning gets a new name, old values dropped, the default the old look at 1080 pixels.
A kernel that follows the image's height is a uniform with a constant loop bound, never a define.

## Audit

The canvas's params (`Canvas3DParams`: post-processing, marking, illumination, helpers) and the screen effects.

| Param                                                                                     | Unit now                                       | Verdict                                                                |
| ----------------------------------------------------------------------------------------- | ---------------------------------------------- | ---------------------------------------------------------------------- |
| marking `edgeScale`                                                                       | CSS pixels (× pixel ratio, `MarkingPass`)      | **change**: the image's, step 1                                        |
| occlusion `radius`                                                                        | exponent: 2^x Å                                | **change**: Å, step 2                                                  |
| occlusion multi-scale `baseRadius`                                                        | exponent: 2^x Å                                | **change**: Å, step 2                                                  |
| depth of field `PPM`                                                                      | Å (the in-focus range), an opaque name         | **rename**: step 3                                                     |
| camera helper `scale`, `labelScale`; scale line `maxWidth`, `lineWidth`, `labelSize`      | CSS pixels                                     | **decide**: step 4                                                     |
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

1. **Marking edges in heights of the image.** `edgeScale` (CSS pixels, 1–3) becomes `edgeWidth` (default 0.001: a pixel
   at 1080, at least a pixel), by the frame's height as the outline's (`getOutlineRadius`); its loop on a uniform if the
   width is a loop's bound. Reach of the marking pass in `chainReach`'s `base` updated. Tests: the 1080 default, a
   tiled marking case.
2. **Occlusion radii in Å.** `radius` (2^x Å, default 5: 32 Å, 0–20) and multi-scale `baseRadius` (2^x Å, default 2:
   4 Å) become lengths in Å under new names (default 32 and 4; the range today's, 1 to 2^20 Å, a logarithmic slider if
   the params form offers one). The passes take Å already (`Math.pow(2, radius)`): only the params, the reaches
   (`sampleReach`, `getMultiScaleReach`) and the presets change.
3. **DOF's focus range named for what it is.** `PPM` becomes `focusRange` (Å, unchanged values: a rename, old values
   dropped as for any new name, or mapped once in the canvas's props migration if one exists by then).
4. **Helpers: decide.** The camera helper and the scale line are drawn in CSS pixels: a fixed size on screen on the
   canvas, a smaller share of a larger image. Either keep (an overlay keyed to the screen, as a UI element) or size them
   in heights in images only. To ask the maintainers: an image 2160 pixels high draws them at half the share of the
   image they take on a canvas 1080 pixels high.
5. **Docs and records.** effects.md §1 lists each; `breaking-v6-changes.md`, a changelog entry per step; presets (Struct\*
   styles, the classic quick styles, headless screenshot, mesoscale, examples) moved to the new names at the old look.

## Decisions

- Quality params stay the implementation's (effects.md §1): counts, resolutions, iterations.
- The outline's `depthGap` is a share of the image's height at the gap's depth (its height in Å there): the smallest gap
  outlined is the same at any image size, where `threshold` (CSS pixels' widths) outlined smaller gaps in a larger
  image. A slope on a smooth surface is compared per pixel against the same gap, so a larger image flags fewer slopes
  than the canvas: to judge by eye on a 4K export.
