# Mol\* graphics: the specification

`@molstar/graphics` (`packages/graphics/`): the canvas, its passes and effects, and the GL layer under them (WebGL and
WebGPU). This spec is for working on the code without reading all of it: the decisions, each a rule and its reason. Code
comments cite sections (`effects.md §1`). The code is the truth for how. Open items: [../TODO.md](../TODO.md).

| File                                       | What it covers                                                                                                                               |
| ------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------- |
| [canvas.md](canvas.md)                     | the canvas's frames: what forces one, what one draws; its images                                                                             |
| [controls.md](controls.md)                 | the trackball: the input it reads, zoom about the target or the pointer                                                                      |
| [effects.md](effects.md)                   | the effects: what their params are, images in tiles; occlusion, illumination                                                                 |
| [environment.md](environment.md)           | the ambient light from a room or image around the scene: by normal, mirrored, traced                                                         |
| [geometry.md](geometry.md)                 | the geometries: builders, what is opaque; volume slices, textures; tube and mesh cartoons; cylinders; smoothed colors; splats that add light |
| [interaction.md](interaction.md)           | the canvas's interaction events: picks on hover and click, optional                                                                          |
| [levels-of-detail.md](levels-of-detail.md) | levels of detail: nothing dropped by a change, the options, read back                                                                        |
| [marking.md](marking.md)                   | markers and their aggregates: what a mark reads                                                                                              |
| [particle-store.md](particle-store.md)     | the particle page store: pages, members, resets, marking, state                                                                              |
| [sphere-raster.md](sphere-raster.md)       | the sphere raster: the objects it draws, its kernels and their release                                                                       |
| [text.md](text.md)                         | text: its sizes in world units or on screen, its bounds                                                                                      |
| [webgpu.md](webgpu.md)                     | the WebGPU backend: when data is written, what a recording holds, the canvas kept                                                            |
