## Graphics

- [Breaking] Multi-scale SSAO's levels are a lattice of radii, `2^(baseRadius + k * spacing)` for any whole k, instead
  of a list (`levels` with a radius and a bias each): a pixel runs the radii whose size on screen lies between 16 CSS
  pixels (at least 8 SSAO texels: smaller levels measure noise) and `reach` viewport heights (default 3, replacing
  `nearThreshold` and `farThreshold`), faded in and out over an octave at both ends. The occlusion no longer disappears
  when the camera is further away than the largest level allowed, and no longer jumps (in time while zooming, as a seam
  across receding surfaces) where a level started or stopped. The defaults (`baseRadius` 2, `spacing` 3) hold the old
  default radii; a saved `levels` list and saved thresholds are dropped. The levels no longer depend on
  `resolutionScale` or the pixel ratio (down to 0.5 SSAO texels per CSS pixel, the default at a pixel ratio of 1), and
  reach as far relative to any viewport. An image counts the canvas's CSS pixels (by its height over the canvas's, as
  the axes and scale line do), so an export looks as the canvas whatever its size and the exporting device's pixel
  ratio. A tiled image counts multi-scale occlusion's reach as unbounded (its levels
  reach frame heights on screen): it takes the widest overlap, and Struct\*'s export turns it off for a tiled image
- Multi-scale SSAO's blur follows the levels' size on screen: its taps reach 10 CSS pixels (not 0.8 Å), its depth bias
  grows on sloped surfaces, so far away the occlusion is smooth rather than grainy; its samples pick the half and
  quarter depth copies by their offset in SSAO texels (32, 64), not by a fraction of the screen (no rings where the copy
  changes; closer to full-depth sampling on SSAO targets up to about 640 texels, a little coarser on larger ones). On a
  60-copy spacefill assembly at 2560x1440 (RTX 4070 Ti) the multi-scale SSAO pass costs as before (WebGPU 0.16 ms,
  WebGL2 0.18-0.19 ms), its blur about 0.02 ms more
- Fix an image (`ImagePass`) with multi-sampling in mode `temporal` (the default) drawing none of its samples: a
  blank or stale image; an image renders `temporal` as `on`
