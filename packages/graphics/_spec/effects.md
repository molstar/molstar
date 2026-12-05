# Effects

The canvas's post-processing (SSAO, shadows, outlines, bloom, the glow light, DOF, antialiasing, tone mapping) and the
screen effects outside graphics (`ScreenEffect`, `canvas3d/effects/`), as their params give them.

## 1. Params are physical, not the implementation's

An effect's look is set in quantities of what is shown, never in terms of the algorithm that draws it:

- **the scene's**: lengths in Å (the glow light's `radius`, SSAO's radius, DOF's focus);
- **the image's**: sizes as fractions of its height (bloom's `reach`: how far the glow reaches, in heights of the image;
  the screen effects' pixelate `blockSize`), not in pixels; a shape of the frame by its shorter side (the vignette's
  `radius`: round, reaching the edges in a portrait view too);
- **light and colour**: intensities, colours, ratios (strength, threshold, knee; chromatic aberration's `strength`, a
  magnification about the view's center).

Not: level counts, kernel taps, mip levels, a curve that maps onto them, or pixels. The implementation maps the quantity
to its internals (bloom: `x = log2(reach · height)` levels of its dual-filter chain, `passes/bloom.ts`) and clamps where
it cannot reach it (a large image's bloom: the chain's depth).

Quality settings (sample counts, iterations, the resolution an effect is computed at) may be the implementation's, but
change only how faithfully the look is drawn, never its size or strength.

Why: the values outlive the code. Sessions, MVS files, presets and apps' settings store them; a quantity of what is
shown keeps its meaning when the algorithm changes (another blur, another backend), and gives the same look at any image
size (a preview, the canvas, a 4K export), where pixels and level counts scale with the resolution.

When a param's meaning changes, it gets a new name: a saved value of the old meaning is then dropped on load (an unknown
key, `PD.normalizeParams`) and the default taken, never read as something else (bloom's `radius`, which mixed five fixed
levels' weights, became `reach`).
