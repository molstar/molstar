## Graphics: illumination

- Illumination is much faster close to the spheres of large models on WebGPU: the sphere raster draws what is traced and
  its thickness too (0.52 M particles as spacefill, 2560×1440, RTX 4070 Ti, turning, a frame at 0.3, 0.1 and 0.03 of the
  whole view's distance: 45, 79 and 74 → 19, 33 and 30 ms). `sphereRaster` holds for all that it draws
- Hovering and selecting no longer draw the scene again with illumination, on WebGPU and WebGL (the same model close up,
  a frame: 41 → 0.05 ms for it). Marks behind transparent objects look as without illumination
- Large models of particles that are merged and culled on the GPU take far less time for the thickness of what is
  traced: what is hidden from behind is not drawn (WebGPU; a yeast cell of 31.5 M particles, turning, a frame: 76 → 42
  ms, four of it 690 → 75 ms)
- Particle models with a density grid are lit by it (WebGPU): a ray that passes behind what is in front is stopped by
  how crowded it is there, where all behind it counted as solid. The back of a crowded model is no longer black, and no
  thickness is drawn (the yeast cell as spacefill, turning, a frame at 0.3 of the whole view's distance: 77 → 35 ms).
  Surfaces are taken as thick as `frontThickness` (32 Å), less for a material of lower `density`. `thicknessMode`
  `fixed` or `hiZ.occluderGrid` off is as before
- The quality is set by the time that the GPU takes, not by that from frame to frame, and a view at rest is taken over
  at once: the next iteration waits for the GPU, and while the view turns at most two frames are unfinished (the model
  above close up, the first move shown: 109 to 422 → 85 to 88 ms; an integrated GPU, how late a move is while turning:
  672 to 785 → about 280 ms). A view at rest collects somewhat fewer rays in as many iterations. With `targetFps` 0
  nothing waits. WebGL1 cannot tell when the GPU is done, so nothing waits there
- Where even one ray a pixel takes longer than a frame at `targetFps`, a view that changes traces one pixel in four and
  fills in the others along their surfaces; at rest and in images every pixel is traced (an integrated GPU, 1920×1080,
  1cbs, turning, a frame: spacefill 111 → 60 ms on WebGPU and 94 → 59 on WebGL, cartoon 42 → 25 and 38 → 27)
- `Canvas3D.tick` takes `mayWait`, for a loop that ticks synchronously and asks again: no frame is drawn while the GPU
  is behind

## Graphics: culling

- `hiZ.occluderGrid` turns off what is hidden by the density grid of particles (WebGPU), on by default as before

## Graphics: particles

- The `density` of particle targets is 0.5 by default, not 0.2, and a cartoon and balls & sticks have a fifth of it, as
  in a structure: models without a density grid get a little darker with illumination. A state saved with `density` 0.2
  and a cartoon or balls & sticks draws them with 0.04, so with more light shining through
