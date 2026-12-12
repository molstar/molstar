## Graphics

- A slot list drawn by the particle page store follows its representation's transform: drawn, culled, bounded and
  picked where it is placed.
- Fix sphere radii ignoring an object's transform scale (WebGL and WebGPU impostors, the sphere raster): a scale
  preview drew them unscaled.
