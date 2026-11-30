# Graphics: open items

## Effect params not yet physical (effects.md §1)

Each would get a new name, its old values dropped on load, a default of today's look at 1080p.

- **DOF** `blurSize` (taps, a kernel size in pixels) and `blurSpread`: the blur in heights of the image.
- **Outlines** `scale` (pixels): the outline's width in heights of the image.
- **SSAO** `blurKernelSize` (taps): the blur in heights of the image, or a quality setting that changes no size.
- **Screen effects** (the extension): pixelate's block `size` and dither's grain in pixels; chromatic aberration's and
  the vignette's offsets, already fractions of the view, to check.
