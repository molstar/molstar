## Graphics: gaussian splats

- Gaussian splats can add their light instead of covering each other (`GaussianSplats.Params.light`), for a volume
  fitted as a sum of Gaussians: a pixel is the volume's sum along its ray, with no sorting. Up to four channels, each
  with a window (from, to) and a color; the amplitudes a density of any scale (`GaussianSplats.create`'s `light`).
  Surfaces, clip objects and the near and far planes cut a splat's light where they cross it, and the brightest group on
  a ray is picked
- Needs the optional canvas pass `splatLight` (`SplatLightPass`, one of `DefaultPasses`), and WebGL2 or WebGPU
- Struct\*: the canvas part `splatLight` (`SplatLightPart`, `LazySplatLight`), in the default composition
