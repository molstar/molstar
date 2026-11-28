## Graphics

- [Breaking] Multi-scale SSAO's levels are a lattice of radii, `2^(baseRadius + k * spacing)` for any whole k, instead
  of a list (`levels` with a radius and a bias each): a pixel runs the radii whose size on screen lies between
  `nearThreshold` and `farThreshold`, faded in and out over an octave at both ends. The occlusion no longer disappears
  when the camera is further away than the largest level allowed, and no longer jumps (in time while zooming, as a seam
  across receding surfaces) where a level started or stopped. The defaults (`baseRadius` 2, `spacing` 3) hold the old
  default radii; a saved `levels` list is dropped. The thresholds count CSS pixels (they counted SSAO texels): the
  levels no longer depend on `resolutionScale`, the canvas size or the pixel ratio
- Multi-scale SSAO's blur follows the levels' size on screen: its taps reach `nearThreshold` CSS pixels (not 0.8 Å), its
  depth bias grows on sloped surfaces, so far away the occlusion is smooth rather than grainy; its samples pick the half
  and quarter depth copies by their offset in SSAO texels (32, 64), not by a fraction of the screen (closer to
  full-depth sampling, no rings where the copy changes). On a 60-copy spacefill assembly at 2560x1440 (RTX 4070 Ti,
  WebGPU) multi-scale SSAO costs about 0.03 ms more (0.20 → 0.23 ms), the frame 1.70 → 1.73 ms
